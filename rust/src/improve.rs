//! Making a finished mesh better by moving points, only where it is bad.

use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering, Ordering::Relaxed};
use std::sync::OnceLock;
use std::time::{Duration, Instant};
use crate::build::*;
use crate::fill::assemble::{Parts, PATCH};
use crate::fill::par;
use crate::mesh::*;
use crate::vec3::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

mod part;
mod rings;
pub mod small;
pub mod whole;

#[derive(Clone, Copy, Debug)]
pub struct Limits {
    /// Degrees between the line joining two cells and their common face's normal.
    pub non_orthogonality: f64,
    /// As checkMesh measures it.
    pub skewness: f64,
    /// Smallest pyramid from a cell's centre to a face, as a part of the cell's volume.
    pub pyramid: f64,
    /// Smallest cosine between a face's normal and the line to it from a cell's centre, as flow solvers rate cells: one is
    /// the best, below zero the face looks into the cell.
    pub quality: f64,
    /// Largest volume of a cell over that of its neighbour.
    pub growth: f64,
    /// Least area of a face over that of its surface: one is flat, nothing is one that winds up and down round nothing.
    pub flatness: f64,
    /// What the quality and the growth count for, next to those that checkMesh looks at.
    pub weight: f64,
}

impl Limits {
    /// Where a body leaves no room for both, the angle is not given up for the quality.
    pub const LITTLE: f64 = 0.02;
    /// Nothing is over these.
    pub const NONE: Limits = Limits { non_orthogonality: 180.0, skewness: f64::MAX, pyramid: 1e-300, quality: -1.0, growth: f64::MAX, flatness: 0.0, weight: Limits::LITTLE };
}

/// When the repairs are to stop wherever they are, in milliseconds since the first call; none at first. A point only ever
/// moves to a better place, so what there is by then is no worse than before.
static END: AtomicU64 = AtomicU64::new(u64::MAX);

fn clock() -> u64 {
    static START: OnceLock<Instant> = OnceLock::new();
    START.get_or_init(Instant::now).elapsed().as_millis() as u64
}

/// Give the repairs from here on so long and no longer.
pub fn stop_after(time: Option<Duration>) {
    END.store(time.map_or(u64::MAX, |t| clock() + t.as_millis() as u64), Ordering::Relaxed);
}

pub fn late() -> bool {
    let end = END.load(Ordering::Relaxed);
    end < u64::MAX && clock() >= end
}

/// How far a face with this centre and area is over the limits, between two cells' centres and volumes.
fn fault<I: Iterator<Item = V3>>(
    limits: &Limits,
    (c, a): (V3, V3),
    own: (V3, f64),
    other: Option<(V3, f64)>,
    corners: impl Fn() -> I,
) -> f64 {
    let size = norm(a).max(1e-300);
    let n = mul(a, 1.0 / size);
    let from = sub(c, own.0);
    let mut sum = 0.0;
    let mut over = |value: f64, limit: f64| sum += (value / limit - 1.0).max(0.0).powi(2);
    let mut pyramid = |volume: f64, sign: f64, to: V3| {
        let part = sign * dot(a, to) / 3.0 / volume.abs().max(1e-300);
        // One at the limit, rising as the pyramid shrinks and turns inside out
        over(2.0 - part / limits.pyramid, 1.0);
    };
    pyramid(own.1, 1.0, from);
    let quality = |sign: f64, to: V3| {
        let q = sign * dot(n, to) / norm(to).max(1e-300);
        if q < limits.quality { ((limits.quality - q) / limits.quality.abs().max(0.01)).min(2.0).powi(2) } else { 0.0 }
    };
    let mut poor = quality(1.0, from);
    let d = if let Some(nb) = other {
        pyramid(nb.1, -1.0, sub(c, nb.0));
        poor += quality(-1.0, sub(c, nb.0));
        let (v, w) = (own.1.abs(), nb.1.abs());
        let growth = v.max(w) / v.min(w).max(1e-300);
        if growth > limits.growth {
            poor += (growth / limits.growth).ln().min(5.0).powi(2);
        }
        let d = sub(nb.0, own.0);
        let angle = (dot(d, n) / norm(d).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees();
        // One where the angle reaches 90 degrees: a face close to it is worse than several just over the limit
        let limit = limits.non_orthogonality;
        over(1.0 + (angle - limit) / (90.0 - limit).max(5.0), 1.0);
        d
    } else {
        mul(n, dot(n, from))
    };
    if limits.flatness > 0.0 {
        let part = size / surface(&corners).max(1e-300);
        // Some way below the limit before it counts as much as an angle does
        over(limits.flatness / part.max(0.05), 1.0);
    }
    let off = sub(from, mul(d, dot(a, from) / (dot(a, d) + 1e-300)));
    let mut reach = if other.is_some() { 0.2 } else { 0.4 } * norm(d) + 1e-300;
    let far = norm(off);
    if far > limits.skewness * reach {
        let to = unit(off);
        for p in corners() {
            reach = reach.max(dot(to, sub(p, c)).abs());
        }
        over(far / reach, limits.skewness);
    }
    sum + limits.weight * poor
}

/// The area of the triangles from a face's middle to its sides, whichever way they look.
pub fn surface<I: Iterator<Item = V3>>(corners: impl Fn() -> I) -> f64 {
    let hub = mean(corners());
    let mut all = corners();
    let Some(first) = all.next() else { return 0.0 };
    let (mut last, mut sum) = (sub(first, hub), 0.0);
    let end = last;
    for p in all {
        let next = sub(p, hub);
        sum += norm(cross(last, next));
        last = next;
    }
    0.5 * (sum + norm(cross(last, end)))
}

/// Net area of a face, given as its length, over that of its surface: one where it is flat. One without any area is not
/// for this to judge.
pub fn flatness<I: Iterator<Item = V3>>(net: f64, corners: impl Fn() -> I) -> f64 {
    let all = surface(corners);
    if all > 0.0 { (net / all).min(1.0) } else { 1.0 }
}

/// How far a cell is on its way to being flat: its outside to its volume, a cube being one. checkMesh stops at 1000.
fn flat(area: f64, volume: f64) -> f64 {
    let ratio = area / (6.0 * volume.abs().max(1e-300).powf(2.0 / 3.0));
    (ratio / 100.0 - 1.0).max(0.0).powi(2)
}

/// A cell's middle and volume from its faces, as checkMesh finds them.
fn middle_of(faces: impl Iterator<Item = (V3, V3)> + Clone) -> (V3, f64) {
    let middle = mean(faces.clone().map(|x| x.0));
    let (mut v, mut m) = (0.0, [0.0; 3]);
    for (c, a) in faces {
        let p = dot(a, sub(c, middle)) / 3.0;
        v += p;
        m = add(m, mul(add(mul(c, 0.75), mul(middle, 0.25)), p));
    }
    (if v.abs() > 1e-300 { mul(m, 1.0 / v) } else { middle }, v)
}

/// The cells round every point, one list after the other.
#[derive(Default)]
struct Around {
    start: Vec<usize>,
    list: Vec<u32>,
}

impl Around {
    fn new(mesh: &Mesh, cells: &[Vec<(u32, bool)>]) -> Around {
        let points: Vec<(Vec<u32>, Vec<usize>)> = par::ranges(cells.len(), 1024, |r| {
            let (mut all, mut many, mut own) = (vec![], vec![], vec![]);
            for cell in &cells[r] {
                own.clear();
                own.extend(cell.iter().flat_map(|(f, _)| &mesh.faces[*f as usize]));
                own.sort_unstable();
                own.dedup();
                all.extend(&own);
                many.push(own.len());
            }
            (all, many)
        });
        let mut start = vec![0; mesh.points.len() + 1];
        for p in points.iter().flat_map(|x| &x.0) {
            start[*p as usize + 1] += 1;
        }
        for p in 0..mesh.points.len() {
            start[p + 1] += start[p];
        }
        let mut next = start.clone();
        let mut list = vec![0; start[mesh.points.len()]];
        let mut c = 0;
        for (all, many) in points {
            let mut all = all.into_iter();
            for n in many {
                for p in all.by_ref().take(n) {
                    list[next[p as usize]] = c;
                    next[p as usize] += 1;
                }
                c += 1;
            }
        }
        Around { start, list }
    }

    fn of(&self, p: u32) -> &[u32] {
        &self.list[self.start[p as usize]..self.start[p as usize + 1]]
    }
}

struct Work<'a> {
    mesh: &'a Mesh,
    points: Vec<V3>,
    cells: Vec<Vec<(u32, bool)>>,
    around: Around,
    centre: Vec<V3>,
    volume: Vec<f64>,
    limits: Limits,
    /// From this face on they are where a piece was cut out: only one side is known.
    cut: usize,
    /// What makes the whole better, when that is asked for and not only the faults.
    whole: Option<whole::Goal>,
}

impl<'a> Work<'a> {
    /// Enough to look at faces; `cells` and `around` are for later.
    fn new(mesh: &'a Mesh, g: &Geometry, limits: Limits) -> Work<'a> {
        Work {
            mesh,
            points: mesh.points.clone(),
            cells: vec![],
            around: Around::default(),
            centre: g.cell_centre.clone(),
            volume: g.cell_volume.clone(),
            limits,
            // A piece of a piece has two such patches, both at the end
            cut: mesh.patches.iter().find(|p| part::is_cut(p)).map_or(usize::MAX, |p| p.start),
            whole: None,
        }
    }

    fn cell(&self, c: u32) -> (V3, f64) {
        let faces: Vec<(V3, V3)> = self.cells[c as usize]
            .iter()
            .map(|(f, out)| {
                let (m, a) = face_geometry(&self.points, &self.mesh.faces[*f as usize]);
                (m, if *out { a } else { mul(a, -1.0) })
            })
            .collect();
        middle_of(faces.iter().copied())
    }

    /// All faces that are over the limits.
    fn bad(&self) -> Vec<u32> {
        let over = |r: std::ops::Range<usize>| r.filter(|f| self.fault(*f) > 0.0).map(|f| f as u32).collect::<Vec<u32>>();
        par::ranges(self.mesh.faces.len(), 1024, over).concat()
    }

    /// How far a face is over the limits. Zero is good.
    fn fault(&self, f: usize) -> f64 {
        if f >= self.cut {
            return 0.0;
        }
        let side = |c: u32| (self.centre[c as usize], self.volume[c as usize]);
        let own = side(self.mesh.owner[f]);
        let other = self.mesh.neighbour.get(f).map(|c| side(*c));
        let points = &self.mesh.faces[f];
        fault(&self.limits, face_geometry(&self.points, points), own, other, || points.iter().map(|p| self.points[*p as usize]))
    }

    fn faces_near(&self, p: u32) -> Vec<u32> {
        let mut faces: Vec<u32> =
            self.around.of(p).iter().flat_map(|c| self.cells[*c as usize].iter().map(|f| f.0)).collect();
        faces.sort_unstable();
        faces.dedup();
        faces
    }

    fn refresh(&mut self, p: u32) {
        for i in 0..self.around.of(p).len() {
            let c = self.around.of(p)[i];
            (self.centre[c as usize], self.volume[c as usize]) = self.cell(c);
        }
    }

    /// Pyramids at these faces that are inside out, and cells there without a volume.
    fn folded(&self, faces: &[u32]) -> usize {
        let mut n = 0;
        for f in faces {
            let f = *f as usize;
            let (c, a) = face_geometry(&self.points, &self.mesh.faces[f]);
            let sides = [Some((self.mesh.owner[f], 1.0)), self.mesh.neighbour.get(f).map(|c| (*c, -1.0))];
            for (cell, sign) in sides.into_iter().flatten() {
                n += usize::from(sign * dot(a, sub(c, self.centre[cell as usize])) <= 0.0) + usize::from(self.volume[cell as usize] <= 0.0);
            }
        }
        n
    }

    /// Folds count before all else: a cell turned right over can look better by its angles than one that is nearly flat.
    fn cost(&self, faces: &[u32]) -> (usize, f64) {
        (self.folded(faces), faces.iter().map(|f| self.fault(*f as usize)).sum())
    }

    /// The cost of two neighbours with the cells round them, as they are and as one cell, and how many faces that one has.
    fn together(&mut self, c: u32, n: u32) -> (Cost, Cost, usize) {
        let w = self;
        let mine: BTreeSet<u32> = w.cells[c as usize].iter().map(|x| x.0).collect();
        let theirs: BTreeSet<u32> = w.cells[n as usize].iter().map(|x| x.0).collect();
        let all: Vec<u32> = mine.union(&theirs).copied().collect();
        let before = w.cost(&all);
        let kept = [w.centre[c as usize], w.centre[n as usize]];
        let sizes = [w.volume[c as usize], w.volume[n as usize]];
        let whole = std::mem::take(&mut w.cells[c as usize]);
        w.cells[c as usize] =
            whole.iter().chain(&w.cells[n as usize]).filter(|x| !(mine.contains(&x.0) && theirs.contains(&x.0))).copied().collect();
        let (centre, volume) = w.cell(c);
        w.cells[c as usize] = whole;
        (w.centre[c as usize], w.centre[n as usize]) = (centre, centre);
        (w.volume[c as usize], w.volume[n as usize]) = (volume, volume);
        let left: Vec<u32> = mine.symmetric_difference(&theirs).copied().collect();
        let after = w.cost(&left);
        [w.centre[c as usize], w.centre[n as usize]] = kept;
        [w.volume[c as usize], w.volume[n as usize]] = sizes;
        (before, after, left.len())
    }
}

type Cost = (usize, f64);

/// Faces a joined cell should have at most. One that takes in neighbour after neighbour gets so jagged that nothing can
/// mend it any more.
const MOST: usize = 30;

/// Everything that changes when one point moves, so that a move can be weighed without touching the mesh.
struct Near<'a> {
    work: &'a Work<'a>,
    point: u32,
    /// Face, its cells here or their centre and volume, whether the point is on it, centre and area.
    faces: Vec<(u32, [Side; 2], bool)>,
    shape: Vec<(V3, V3)>,
    cells: Vec<Vec<(u32, bool)>>,
    middle: Vec<(V3, f64)>,
}

#[derive(Clone, Copy)]
enum Side {
    Here(u32),
    There(V3, f64),
    None,
}

impl<'a> Near<'a> {
    fn new(work: &'a Work<'a>, point: u32) -> Near<'a> {
        let own = work.around.of(point);
        let list = work.faces_near(point);
        let side = |c: Option<&u32>| match c {
            None => Side::None,
            Some(c) => own
                .iter()
                .position(|o| o == c)
                .map_or(Side::There(work.centre[*c as usize], work.volume[*c as usize]), |i| Side::Here(i as u32)),
        };
        let faces: Vec<(u32, [Side; 2], bool)> = list
            .iter()
            .map(|f| {
                let i = *f as usize;
                let sides = [side(work.mesh.owner.get(i)), side(work.mesh.neighbour.get(i))];
                (*f, sides, work.mesh.faces[i].contains(&point))
            })
            .collect();
        let shape = list.iter().map(|f| face_geometry(&work.points, &work.mesh.faces[*f as usize])).collect();
        let place = |f: u32| list.binary_search(&f).unwrap() as u32;
        let cells: Vec<Vec<(u32, bool)>> =
            own.iter().map(|c| work.cells[*c as usize].iter().map(|(f, out)| (place(*f), *out)).collect()).collect();
        let middle = vec![([0.0; 3], 0.0); cells.len()];
        Near { work, point, faces, shape, cells, middle }
    }

    /// The cost with the point at `q`, given up as soon as it is more than `enough`. Folds count before all else: a
    /// cell turned right over can look better by its angles than one that is nearly flat.
    fn cost(&mut self, q: V3, enough: Cost) -> Cost {
        let at = |p: u32| if p == self.point { q } else { self.work.points[p as usize] };
        for ((f, _, on), shape) in self.faces.iter().zip(&mut self.shape) {
            if *on {
                *shape = shape_of(self.work.mesh.faces[*f as usize].iter().map(|p| at(*p)));
            }
        }
        for (cell, middle) in self.cells.iter().zip(&mut self.middle) {
            *middle = middle_of(cell.iter().map(|(f, out)| {
                let (c, a) = self.shape[*f as usize];
                (c, if *out { a } else { mul(a, -1.0) })
            }));
        }
        let (mut folds, mut sum) = (0, 0.0);
        for (cell, middle) in self.cells.iter().zip(&self.middle) {
            sum += flat(cell.iter().map(|(f, _)| norm(self.shape[*f as usize].1)).sum(), middle.1);
        }
        for ((f, sides, on), shape) in self.faces.iter().zip(&self.shape) {
            let [own, other] = sides.map(|s| match s {
                Side::Here(i) => Some(self.middle[i as usize]),
                Side::There(c, v) => Some((c, v)),
                Side::None => None,
            });
            for (side, sign) in [(own, 1.0), (other, -1.0)] {
                if let Some((c, v)) = side {
                    folds += usize::from(sign * dot(shape.1, sub(shape.0, c)) <= 0.0) + usize::from(v <= 0.0);
                }
            }
            let corners = || self.work.mesh.faces[*f as usize].iter().map(|p| at(*p));
            sum += fault(&self.work.limits, *shape, own.unwrap(), other, corners);
            if let Some(goal) = &self.work.whole {
                sum += goal.of(*shape, own.unwrap(), other, *on, corners);
            }
            if folds > enough.0 || (folds == enough.0 && sum > enough.1) {
                break;
            }
        }
        (folds, sum)
    }

    /// Parts of faces that look away from their cell's middle, with the point at `q`: none in a cell that is seen
    /// whole from there. A point that leaves the body through a flat wall makes some, though the faces as a whole
    /// still look right and the volume is the same. `cost` has to have been asked for the same place before.
    fn turned(&self, q: V3) -> usize {
        let at = |p: u32| if p == self.point { q } else { self.work.points[p as usize] };
        let mut n = 0;
        for (cell, middle) in self.cells.iter().zip(&self.middle) {
            for (f, out) in cell {
                let face = &self.work.mesh.faces[self.faces[*f as usize].0 as usize];
                let hub = mean(face.iter().map(|p| at(*p)));
                let to = sub(hub, middle.0);
                for i in 0..face.len() {
                    let (a, b) = (at(face[i]), at(face[(i + 1) % face.len()]));
                    let area = cross(sub(b, a), sub(hub, a));
                    let seen = dot(area, to) * if *out { 1.0 } else { -1.0 };
                    n += usize::from(seen < -1e-9 * norm(area) * norm(to));
                }
            }
        }
        n
    }

    /// How narrow the narrowest face at the point is, by its area and its way round, with the point at `q`: 0.06 for a
    /// square, nothing for one that is flattened to a line. `cost` has to have been asked for the same place before.
    fn narrowest(&self, q: V3) -> f64 {
        let at = |p: u32| if p == self.point { q } else { self.work.points[p as usize] };
        let own = self.faces.iter().zip(&self.shape).filter(|(f, _)| f.2);
        own.map(|((f, _, _), shape)| {
            let k = &self.work.mesh.faces[*f as usize];
            let round: f64 = (0..k.len()).map(|i| dist(at(k[i]), at(k[(i + 1) % k.len()]))).sum();
            norm(shape.1) / (round * round).max(1e-300)
        })
        .fold(f64::MAX, f64::min)
    }

    /// How far the faces on the boundary at the point have turned from how they were, at the place `cost` was
    /// last asked for: the least cosine, 1 when there are none.
    fn upright(&self) -> f64 {
        let mesh = self.work.mesh;
        let own = self.faces.iter().zip(&self.shape).filter(|(f, _)| f.2 && f.0 as usize >= mesh.n_internal());
        own.map(|((f, _, _), shape)| dot(unit(shape.1), unit(face_geometry(&mesh.points, &mesh.faces[*f as usize]).1)))
            .fold(1.0, f64::min)
    }

    /// A better place for the point, looked for in steps that get smaller.
    fn settle(&mut self, hold: &Hold, pass: usize, wide: bool) -> Option<V3> {
        let start = self.work.points[self.point as usize];
        let (folds, sum) = self.cost(start, (usize::MAX, f64::MAX));
        if sum <= 0.0 && folds == 0 {
            return None;
        }
        // Faces that are turned over and parts of faces that are, in one number: it may only go down
        let mut cost = (folds + self.turned(start), sum);
        let others: BTreeSet<u32> =
            self.faces.iter().flat_map(|f| &self.work.mesh.faces[f.0 as usize]).copied().filter(|q| *q != self.point).collect();
        let others: Vec<V3> = others.iter().map(|q| self.work.points[*q as usize]).collect();
        let nearest = |p: V3| others.iter().map(|q| dist(*q, p)).fold(f64::MAX, f64::min);
        let reach = nearest(start);
        // No nearer to another point than this, or faces and cells shrink to nothing, which no angle shows
        let least = reach.min(0.02 * others.iter().map(|q| dist(*q, start)).sum::<f64>() / others.len() as f64);
        // Nor may a face become a line: on a wall all its corners could slide onto the same edge
        let narrow = self.narrowest(start).min(1e-5);
        // Nor may one on the boundary turn over, which could save two inside
        self.cost(start, (usize::MAX, f64::MAX));
        let upright = self.upright().min(0.3);
        let mut step = 0.3 * reach / (1.0 + pass as f64 * 0.3);
        // For the few worst every way and small steps
        let all = self.work.limits.weight > Limits::LITTLE;
        let last = if wide { 0.05 } else if all { 1e-3 } else { 0.01 } * reach;
        let mut here = start;
        // The way that last led to a better place comes first, and is enough if it does so again. Then those along the
        // axes, and the first few others only where none of these helps: all of them take long and find little more
        let mut along: Option<V3> = None;
        // A step has to be worth it, or a point creeps along a flat stretch of the cost for ever
        for _ in 0..60 {
            if step <= last || (cost.0 == 0 && cost.1 <= 0.0) {
                break;
            }
            let mut best = (cost, here);
            let mut next = along;
            let first = usize::from(along.is_some());
            for (i, d) in along.into_iter().chain(WAYS[..if all { WAYS.len() } else { 14 }].iter().copied()).enumerate() {
                if !all && best.1 != here && (i == first || i >= first + 6) {
                    break;
                }
                let mut q = add(here, mul(d, step));
                if let Hold::Slides(wall) = hold {
                    q = wall.to(q);
                }
                let less = |c: Cost, than: Cost| c.0 < than.0 || (c.0 == than.0 && c.1 < than.1 * (1.0 - 1e-3));
                let c = self.cost(q, best.0);
                // The parts take longer to count, so only where they decide
                if less(c, best.0) && nearest(q) >= least && self.narrowest(q) >= narrow && self.upright() >= upright {
                    let c = (c.0 + self.turned(q), c.1);
                    if less(c, best.0) {
                        best = (c, q);
                        next = Some(d);
                    }
                }
            }
            if best.1 != here {
                (cost, here) = best;
                along = next;
            } else {
                step *= 0.5;
            }
        }
        (here != start).then_some(here)
    }
}

/// With more bad faces than this the points of the faces alone go first, in wide steps. It is much quicker, and a little
/// less sure to settle the last few.
const MANY: usize = 1000;

/// Fewer than this get all the passes there are, also after cells were joined.
const FEW: usize = 200;
/// Under this orthogonal quality by its own centres a solver patches a cell up or refuses it.
const REFUSED: f64 = 0.02;

/// Where a point on the boundary may go.
enum Hold {
    Free,
    /// Along the wall it is on.
    Slides(Wall),
    Fixed,
}

/// The wall round one of its points.
struct Wall {
    /// The corners of its triangles, each with the wall's normal there.
    triangles: Vec<[(V3, V3); 3]>,
    from: V3,
    /// How far the point may go. On a curved wall not far, or the faces it leaves behind grow and cut off more of the curve.
    most: f64,
}

impl Wall {
    /// The nearest place on the wall to `p`, with the triangles bent between their corners. Halfway between where the planes
    /// at the corners have it and where the flat triangle has it (Boubekeur and Alexa's Phong tessellation, 2008): exact to
    /// the second order, so a point that slides along a ball stays on the ball.
    fn to(&self, p: V3) -> V3 {
        let far = dist(p, self.from);
        let p = if far > self.most { add(self.from, mul(sub(p, self.from), self.most / far)) } else { p };
        let flat = self.triangles.iter().map(|t| (t, nearest_on(&t.map(|c| c.0), p)));
        let Some((t, q)) = flat.min_by(|a, b| dist(a.1, p).total_cmp(&dist(b.1, p))) else { return p };
        let [a, b, c] = t.map(|x| x.0);
        let n = cross(sub(b, a), sub(c, a));
        let all = dot(n, n);
        if all <= 0.0 {
            return q;
        }
        let share = [(b, c), (c, a), (a, b)].map(|(x, y)| dot(cross(sub(x, q), sub(y, q)), n) / all);
        let lift = (0..3).fold([0.0; 3], |s, k| add(s, mul(t[k].1, share[k] * dot(sub(t[k].0, q), t[k].1))));
        // Flat walls stay flat to the last digit
        if norm(lift) < 1e-9 * all.sqrt().sqrt() { q } else { add(q, mul(lift, 0.5)) }
    }
}

pub fn nearest_on(triangle: &[V3; 3], p: V3) -> V3 {
    // Ericson, Real-Time Collision Detection (2005), section 5.1.5
    let [a, b, c] = *triangle;
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
    let (d1, d2) = (dot(ab, ap), dot(ac, ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = sub(p, b);
    let (d3, d4) = (dot(ab, bp), dot(ac, bp));
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return add(a, mul(ab, d1 / (d1 - d3)));
    }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return add(a, mul(ac, d2 / (d2 - d6)));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0 {
        return add(b, mul(sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6))));
    }
    let k = 1.0 / (va + vb + vc);
    add(a, add(mul(ab, vb * k), mul(ac, vc * k)))
}

/// The faces on the boundary round each of its points.
struct Rim {
    on: HashMap<u32, Vec<u32>>,
}

impl Rim {
    fn new(mesh: &Mesh) -> Rim {
        let mut on: HashMap<u32, Vec<u32>> = HashMap::new();
        for f in mesh.n_internal()..mesh.faces.len() {
            for p in &mesh.faces[f] {
                on.entry(*p).or_default().push(f as u32);
            }
        }
        Rim { on }
    }

    fn hold(&self, mesh: &Mesh, g: &Geometry, p: u32, held: &impl Fn(&Patch) -> bool) -> Hold {
        let on = &self.on;
        let Some(faces) = on.get(&p) else { return Hold::Free };
        let patch = mesh.patch_of(faces[0] as usize);
        let n = unit(g.face_area[faces[0] as usize]);
        let smooth = faces
            .iter()
            .all(|f| mesh.patch_of(*f as usize) == patch && dot(unit(g.face_area[*f as usize]), n) > 0.9);
        if held(&mesh.patches[patch]) || mesh.patches[patch].coupled() || !smooth {
            return Hold::Fixed;
        }
        let mut ring: BTreeSet<u32> = faces.iter().copied().collect();
        for f in faces {
            for q in &mesh.faces[*f as usize] {
                ring.extend(on[q].iter().filter(|f| mesh.patch_of(**f as usize) == patch));
            }
        }
        let mut triangles = vec![];
        for f in ring {
            let own = unit(g.face_area[f as usize]);
            let f = &mesh.faces[f as usize];
            // The normal at a corner is that of the faces there which go on smoothly from this one
            let at = |i: usize| {
                let p = f[i % f.len()];
                let round = on[&p].iter().filter(|f| mesh.patch_of(**f as usize) == patch).map(|f| g.face_area[*f as usize]);
                let normal = round.filter(|a| dot(unit(*a), own) > 0.9).fold([0.0; 3], add);
                (mesh.points[p as usize], if norm(normal) > 0.0 { unit(normal) } else { own })
            };
            if f.len() == 3 {
                triangles.push([at(0), at(1), at(2)]);
            } else {
                let m = (mean((0..f.len()).map(|i| at(i).0)), own);
                triangles.extend((0..f.len()).map(|i| [at(i), at(i + 1), m]));
            }
        }
        let from = mesh.points[p as usize];
        let curved = triangles.iter().flatten().any(|c| dot(c.1, n) < 1.0 - 1e-6);
        let own = || faces.iter().flat_map(|f| &mesh.faces[*f as usize]).filter(|q| **q != p);
        let beside = own().map(|q| dist(mesh.points[*q as usize], from)).sum::<f64>() / own().count().max(1) as f64;
        Hold::Slides(Wall { triangles, from, most: if curved { 0.4 * beside } else { f64::MAX } })
    }
}

/// In turns: points of one turn have no cell in common that either changes, so they can move at the same time.
fn in_turns(w: &Work, points: impl Iterator<Item = u32>) -> Vec<Vec<u32>> {
    let mut turns: Vec<Vec<u32>> = vec![];
    let (mut change, mut look) = (vec![0u128; w.cells.len()], vec![0u128; w.cells.len()]);
    let mut wide: Vec<u32> = vec![];
    for p in points {
        let own = w.around.of(p);
        wide.clear();
        wide.extend(own);
        for c in own {
            for (f, _) in &w.cells[*c as usize] {
                wide.push(w.mesh.owner[*f as usize]);
                wide.extend(w.mesh.neighbour.get(*f as usize));
            }
        }
        let used = wide.iter().fold(0, |s, c| s | change[*c as usize]) | own.iter().fold(0, |s, c| s | look[*c as usize]);
        // More turns than there are bits do not happen in practice; a point left out has the next pass
        let turn = used.trailing_ones() as usize;
        if turn > 127 {
            continue;
        }
        if turns.len() <= turn {
            turns.resize(turn + 1, vec![]);
        }
        turns[turn].push(p);
        for c in own {
            change[*c as usize] |= 1 << turn;
        }
        for c in &wide {
            look[*c as usize] |= 1 << turn;
        }
    }
    turns
}

pub struct Outcome {
    pub mesh: Mesh,
    pub bad_before: usize,
    pub bad_after: usize,
    pub moved: usize,
    /// Cells that went into a neighbour or were divided.
    pub changed: usize,
    /// Faces still turned over.
    pub folded: usize,
    /// Of a `repair` that left faces `checkMesh` counts as errors: the cells at such faces before any were joined.
    pub stuck: Vec<u32>,
}

/// Move points near faces that are over the limits until they are not, or until nothing helps. Points on the boundary
/// slide along it; those on edges, corners and between patches stay where they are, and so do those on a patch that
/// `held` says to leave.
pub fn improve(mesh: &Mesh, limits: Limits, passes: usize, held: impl Fn(&Patch) -> bool) -> Outcome {
    improve_at(mesh, limits, limits, passes, None, held)
}

/// The same for the faces of these cells alone; the counts are of the whole mesh.
pub fn improve_among(mesh: &Mesh, limits: Limits, passes: usize, cells: &HashSet<u32>, held: impl Fn(&Patch) -> bool) -> Outcome {
    let mut done = improve_at(mesh, limits, limits, passes, Some(cells), held);
    let g = done.mesh.geometry();
    let w = Work::new(&done.mesh, &g, limits);
    let bad = w.bad();
    let folded = bad.iter().filter(|f| w.folded(&[**f]) > 0).count();
    (done.bad_after, done.folded) = (bad.len(), folded);
    done
}

/// The cells round the last `many` points, and those beside them.
pub fn round_last(mesh: &Mesh, many: usize) -> HashSet<u32> {
    let new = (mesh.points.len() - many) as u32;
    let sides = |f: usize| [mesh.owner.get(f), mesh.neighbour.get(f)].into_iter().flatten().copied();
    let mut cells: HashSet<u32> = (0..mesh.faces.len()).filter(|f| mesh.faces[*f].iter().any(|p| *p >= new)).flat_map(sides).collect();
    let next: Vec<u32> = (0..mesh.n_internal()).filter(|f| sides(*f).any(|c| cells.contains(&c))).flat_map(sides).collect();
    cells.extend(next);
    cells
}

/// The same with limits of their own for the faces to look for, and only among those of some cells where they are given.
fn improve_at(mesh: &Mesh, start: Limits, limits: Limits, passes: usize, among: Option<&HashSet<u32>>, held: impl Fn(&Patch) -> bool) -> Outcome {
    let g = mesh.geometry();
    let mut w = Work::new(mesh, &g, start);
    let ours = |f: &u32| {
        among.map_or(true, |cells| {
            cells.contains(&mesh.owner[*f as usize]) || mesh.neighbour.get(*f as usize).is_some_and(|n| cells.contains(n))
        })
    };
    let mut bad = w.bad();
    bad.retain(ours);
    let bad_before = bad.len();
    if bad.is_empty() {
        return Outcome { mesh: mesh.clone(), bad_before, bad_after: 0, moved: 0, changed: 0, folded: 0, stuck: vec![] };
    }
    w.limits = limits;
    w.cells = mesh.cells();
    w.around = Around::new(mesh, &w.cells);
    let rim = Rim::new(mesh);
    let hold = |p: u32| rim.hold(mesh, &g, p, &held);

    let mut moved: HashSet<u32> = HashSet::new();
    let mut holds: HashMap<u32, Hold> = HashMap::new();
    // Points that found no better place, and the cells that have changed since the pass they did so in
    let mut settled: HashSet<u32> = HashSet::new();
    let mut fresh: HashSet<u32> = HashSet::new();
    let (mut pass, mut fewest, mut least, mut idle, mut wide) = (0, bad.len(), f64::MAX, 0, bad.len() > MANY);
    while pass < passes {
        if bad.is_empty() || late() {
            break;
        }
        // The points of both cells at each bad face, a little inside the limits so that they stay good; the first passes
        // those of the face alone in wide steps, which does most of it in a fraction of the time
        let mut points: BTreeSet<u32> = BTreeSet::new();
        for f in &bad {
            if wide {
                points.extend(&mesh.faces[*f as usize]);
                continue;
            }
            let sides = [Some(&mesh.owner[*f as usize]), mesh.neighbour.get(*f as usize)];
            for c in sides.into_iter().flatten() {
                for (f, _) in &w.cells[*c as usize] {
                    points.extend(&mesh.faces[*f as usize]);
                }
            }
        }
        for p in &points {
            holds.entry(*p).or_insert_with(|| hold(*p));
        }
        // A face the wrong way round is worse than a wall a little off its curve
        if 2 * pass >= passes {
            for f in bad.iter().filter(|f| w.folded(&[**f]) > 0) {
                let sides = [Some(&mesh.owner[*f as usize]), mesh.neighbour.get(*f as usize)];
                for (f, _) in sides.into_iter().flatten().flat_map(|c| &w.cells[*c as usize]) {
                    for p in &mesh.faces[*f as usize] {
                        if let Some(Hold::Slides(wall)) = holds.get_mut(p) {
                            if wall.most < f64::MAX {
                                settled.remove(p);
                            }
                            wall.most = f64::MAX;
                        }
                    }
                }
            }
        }
        let same = |p: &u32| settled.contains(p) && !w.around.of(*p).iter().any(|c| fresh.contains(c));
        let todo: Vec<u32> = points.into_iter().filter(|p| !matches!(holds[p], Hold::Fixed) && !same(p)).collect();
        let turns = in_turns(&w, todo.into_iter());
        fresh.clear();
        let mut any = false;
        for turn in turns {
            if late() {
                break;
            }
            let new = {
                let (w, holds) = (&w, &holds);
                par::ranges(turn.len(), 4, |r| {
                    r.map(|i| if late() { None } else { Near::new(w, turn[i]).settle(&holds[&turn[i]], pass, wide) }).collect::<Vec<_>>()
                })
            };
            for (p, q) in turn.iter().zip(new.into_iter().flatten()) {
                if let Some(q) = q {
                    w.points[*p as usize] = q;
                    w.refresh(*p);
                    moved.insert(*p);
                    settled.remove(p);
                    fresh.extend(w.around.of(*p));
                    any = true;
                } else {
                    settled.insert(*p);
                }
            }
        }
        // The middle of a cell counts for the faces between its neighbours and theirs too
        let beside = fresh.iter().flat_map(|c| &w.cells[*c as usize]).flat_map(|(f, _)| {
            [Some(mesh.owner[*f as usize]), mesh.neighbour.get(*f as usize).copied()].into_iter().flatten()
        });
        fresh = beside.collect();
        // Only faces of cells that changed can have changed
        let mut look: BTreeSet<u32> = bad.iter().copied().collect();
        for p in &moved {
            look.extend(w.faces_near(*p));
        }
        w.limits = start;
        let look: Vec<u32> = look.into_iter().filter(ours).collect();
        let faults = par::map(look.len(), |i| w.fault(look[i] as usize));
        let all: f64 = faults.iter().sum();
        bad = look.into_iter().zip(faults).filter(|x| x.1 > 0.0).map(|x| x.0).collect();
        w.limits = limits;
        if wide {
            // As long as they settle a tenth of the faces at a time
            wide = 10 * bad.len() < 9 * fewest;
            fewest = bad.len();
            if !wide {
                settled.clear();
            }
            continue;
        }
        let half = passes.div_ceil(2);
        if !any {
            if pass >= half {
                break;
            }
            (pass, idle) = (half, 0);
            continue;
        }
        // Passes that make hardly any of it better: on to those that let walls give way, or done
        // Where there were many a pass takes long, so it has to do more
        let worth = if bad_before > MANY { 0.9 } else { 0.97 };
        let better = (bad.len() as f64) < worth * fewest as f64 || all < worth * least;
        idle = if better { 0 } else { idle + 1 };
        (fewest, least) = (fewest.min(bad.len()), least.min(all));
        if idle == 3 && pass + 1 >= half {
            break;
        }
        (pass, idle) = if idle == 3 || pass + 1 == half { (half, 0) } else { (pass + 1, idle) };
    }
    let folded = bad.iter().filter(|f| w.folded(&[**f]) > 0).count();
    let mut new = mesh.clone();
    new.points = std::mem::take(&mut w.points);
    Outcome { mesh: new, bad_before, bad_after: bad.len(), moved: moved.len(), changed: 0, folded, stuck: vec![] }
}

/// For cells at these faces, the worst first, the neighbours that may go into them because the two together are better
/// than they were apart: by neighbour the cell it goes into.
fn partners(w: &mut Work, most: usize, bad: impl Iterator<Item = u32>) -> Vec<Option<u32>> {
    let mut with: Vec<Option<u32>> = vec![None; w.cells.len()];
    let mut taken = vec![false; w.cells.len()];
    for f in bad {
        let sides = [Some(w.mesh.owner[f as usize]), w.mesh.neighbour.get(f as usize).copied()];
        let mut best: Option<((usize, f64), u32, u32)> = None;
        for c in sides.into_iter().flatten().filter(|c| !taken[*c as usize]) {
            let next: BTreeSet<u32> = w.cells[c as usize]
                .iter()
                .filter_map(|(f, out)| w.mesh.neighbour.get(*f as usize).map(|n| if *out { *n } else { w.mesh.owner[*f as usize] }))
                .filter(|n| !taken[*n as usize])
                .collect();
            for n in next {
                let (before, after, faces) = w.together(c, n);
                let less = |a: (usize, f64), b: (usize, f64)| a.0 < b.0 || (a.0 == b.0 && a.1 < b.1);
                if less(after, (before.0, 0.8 * before.1)) && faces <= most && best.map_or(true, |b| less(after, b.0)) {
                    best = Some((after, c, n));
                }
            }
        }
        if let Some((_, c, n)) = best {
            with[n as usize] = Some(c);
            // What was weighed holds only while the cells round the two stay as they are
            for x in [c, n] {
                for (f, _) in &w.cells[x as usize] {
                    taken[w.mesh.owner[*f as usize] as usize] = true;
                    if let Some(o) = w.mesh.neighbour.get(*f as usize) {
                        taken[*o as usize] = true;
                    }
                }
            }
        }
    }
    with
}

/// The part of `repair` that joins and divides cells, moves the points round them, and sees to the last few. With how
/// many cells were joined or divided.
fn join_and_move(mesh: &Mesh, unfit: Limits, limits: Limits, most: usize, passes: usize, held: &impl Fn(&Patch) -> bool) -> (Mesh, usize) {
    let (mut best, mut kept) = ((usize::MAX, usize::MAX), (mesh.clone(), 0));
    let mut now = mesh.clone();
    let (mut changed, mut idle) = (0, 0);
    while idle < 2 && !late() {
        let Some((mesh, many)) = join_unfit(&now, unfit, limits, most).or_else(|| divide_folded(&now, unfit, held)) else { break };
        changed += many;
        // The last few are the hardest, and take no time
        let few = Work::new(&mesh, &mesh.geometry(), unfit).bad().len() < FEW;
        let next = improve_at(&mesh, unfit, limits, if few { passes } else { passes.min(2) }, None, held);
        now = next.mesh;
        idle += 1;
        if (next.folded, next.bad_after) < best {
            best = (next.folded, next.bad_after);
            (kept, idle) = ((now.clone(), changed), 0);
        }
    }
    if let Some(mesh) = lift(&kept.0, limits, passes, held) {
        kept.0 = mesh;
    }
    kept
}

/// As `improve`, and where moving points leaves faces that no solver should get, turned over or skewed, their cells go
/// into a neighbour, or are divided if that does not help. Faces on the boundary stay as they are. For meshes without
/// named sets of cells or faces.
pub fn repair(mesh: &Mesh, limits: Limits, passes: usize, held: impl Fn(&Patch) -> bool + Sync) -> Outcome {
    let unfit = Limits { non_orthogonality: 85.0, pyramid: 1e-300, quality: 0.67 * limits.quality, growth: 2.0 * limits.growth, flatness: 0.7 * limits.flatness, ..limits };
    // Joining settles most of what the first passes leave, and later ones take long for little
    let mut done = improve(mesh, limits, passes.min(4), &held);
    if done.bad_after == 0 {
        return done;
    }
    let stuck = |m: &Mesh| stuck(m, limits);
    let first = stuck(&done.mesh);
    // Only round the cells that need it: what is far from them need not be read again and again. Large cells are made
    // only where nothing else helped
    for most in [MOST, usize::MAX] {
        let sides = |f: u32| [done.mesh.owner.get(f as usize), done.mesh.neighbour.get(f as usize)].into_iter().flatten().copied();
        let cells: HashSet<u32> = Work::new(&done.mesh, &done.mesh.geometry(), unfit).bad().into_iter().flat_map(sides).collect();
        if cells.is_empty() || late() {
            break;
        }
        let better = part::take(&done.mesh, &cells, 3).and_then(|piece| {
            let (new, changed) = join_and_move(&piece.mesh, unfit, limits, most, passes, &|p: &Patch| part::is_cut(p) || held(p));
            piece.put_back(&done.mesh, &new).map(|m| (m, changed))
        });
        let (mesh, changed) = better.unwrap_or_else(|| join_and_move(&done.mesh, unfit, limits, most, passes, &held));
        (done.mesh, done.changed) = (mesh, done.changed + changed);
    }
    // Of many poor cells only the worst, those that a solver might refuse
    let levels = if limits.flatness <= 0.0 || limits.quality <= 0.0 { vec![] } else { vec![0.67 * limits.quality, 0.4 * limits.quality, REFUSED, 0.0] };
    // Many faces that fail a mesh check have a cause that is not theirs, and one at a time they take longer than all the rest
    let failing = Some(limits).filter(|_| stuck(&done.mesh).len() <= 2 * SOME);
    let last = levels.iter().map(|l| (*l, refusable(&done.mesh, failing, *l))).find(|x| x.1.len() <= FEW);
    if let Some((least, last)) = last.filter(|x| !x.1.is_empty()) {
        let last: HashSet<u32> = last.into_iter().collect();
        let better = match part::take(&done.mesh, &last, 6) {
            Some(piece) => mend_last(&piece.mesh, limits, failing, least, passes.min(6), &held).and_then(|m| piece.put_back(&done.mesh, &m)),
            None => mend_last(&done.mesh, limits, failing, least, passes.min(6), &held),
        };
        if let Some(mesh) = better {
            (done.mesh, done.changed) = (mesh, done.changed + 1);
        }
    }
    let g = done.mesh.geometry();
    let w = Work::new(&done.mesh, &g, limits);
    let bad = w.bad();
    (done.bad_after, done.folded) = (bad.len(), bad.iter().filter(|f| w.folded(&[**f]) > 0).count());
    if !first.is_empty() && !stuck(&done.mesh).is_empty() {
        done.stuck = first;
    }
    done
}

/// The point that sees all these planes, each a point and the unit normal out of the cell, from as far inside as can be
/// found, and how far that is.
pub fn inmost(planes: &[(V3, V3)], start: V3) -> (V3, f64) {
    let nearest = |p: V3| planes.iter().map(|(c, n)| (dot(*n, sub(*c, p)), *n)).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
    let mut step = planes.iter().map(|(c, _)| dist(*c, start)).fold(0.0, f64::max);
    let (mut p, mut best) = (start, (start, nearest(start).0));
    // Away from the nearest plane every time, better or not: in a narrow corner no single step is
    for _ in 0..4000 {
        p = sub(p, mul(nearest(p).1, step));
        let depth = nearest(p).0;
        if depth > best.1 {
            best = (p, depth);
        }
        step *= 0.996;
    }
    best
}

/// A face of a cell or of several taken as one: its number, whether it points out as it is, its corners looking out.
type Outer = (u32, bool, Vec<u32>);

/// Some cells divided into pieces that all meet in one point.
#[derive(Default)]
struct Pieces {
    /// Faces as they were, and the piece each belongs to now.
    kept: Vec<(u32, bool, usize)>,
    /// Between two pieces, pointing out of the first.
    between: Vec<([u32; 3], usize, usize)>,
    /// Parts of faces on the boundary.
    cut: Vec<(u32, [u32; 3], usize)>,
    many: usize,
}

impl Pieces {
    /// One piece for every face without the point `top`. Faces that have it are cut there if `cut` allows it; otherwise
    /// the pieces along them become one.
    fn new(faces: &[Outer], top: u32, cut: impl Fn(u32) -> bool) -> Pieces {
        let ends = |k: &[u32]| (0..k.len()).map(|i| (k[i], k[(i + 1) % k.len()])).collect::<Vec<_>>();
        let (at_top, others): (Vec<&Outer>, Vec<&Outer>) = faces.iter().partition(|x| x.2.contains(&top));
        let mut own: HashMap<(u32, u32), usize> = HashMap::new();
        for (i, x) in others.iter().enumerate() {
            own.extend(ends(&x.2).into_iter().map(|e| (e, i)));
        }
        // The pieces beyond the edges of a face at the point
        let beyond = |k: &[u32]| -> Vec<([u32; 3], usize)> {
            let far = ends(k).into_iter().filter(|(a, b)| *a != top && *b != top);
            far.filter_map(|(a, b)| own.get(&(b, a)).map(|i| ([top, a, b], *i))).collect()
        };
        let mut group: Vec<usize> = (0..others.len()).collect();
        for (_, _, k) in at_top.iter().filter(|x| x.2.len() > 3 && !cut(x.0)) {
            for pair in beyond(k).windows(2) {
                let (from, into) = (group[pair[0].1], group[pair[1].1]);
                group.iter_mut().filter(|g| **g == from).for_each(|g| *g = into);
            }
        }
        let mut names = group.clone();
        names.sort_unstable();
        names.dedup();
        let of = |i: usize| names.binary_search(&group[i]).unwrap();
        let mut out = Pieces { many: names.len(), ..Default::default() };
        for (i, (f, way, k)) in others.iter().enumerate() {
            out.kept.push((*f, *way, of(i)));
            for (a, b) in ends(k) {
                match own.get(&(b, a)) {
                    Some(o) if *o < i && of(*o) != of(i) => out.between.push(([top, b, a], of(i), of(*o))),
                    _ => {}
                }
            }
        }
        for (f, way, k) in at_top {
            let parts = beyond(k);
            if k.len() > 3 && cut(*f) {
                out.cut.extend(parts.into_iter().map(|(t, i)| (*f, t, of(i))));
            } else if let Some((_, i)) = parts.first() {
                out.kept.push((*f, *way, of(*i)));
            }
        }
        out
    }

    /// How far the middle of every piece is in front of its nearest face, to the piece's size.
    fn depth(&self, mesh: &Mesh, g: &Geometry) -> f64 {
        let turn = |a: V3, out: bool| if out { a } else { mul(a, -1.0) };
        let mut shape: Vec<Vec<(V3, V3)>> = vec![vec![]; self.many];
        for (f, out, i) in &self.kept {
            shape[*i].push((g.face_centre[*f as usize], turn(g.face_area[*f as usize], *out)));
        }
        for (_, t, i) in &self.cut {
            shape[*i].push(face_geometry(&mesh.points, t));
        }
        for (t, i, o) in &self.between {
            let (c, a) = face_geometry(&mesh.points, t);
            shape[*i].push((c, a));
            shape[*o].push((c, turn(a, false)));
        }
        shape.iter().map(|s| if s.len() < 4 { f64::MIN } else { crate::fill::dual::depth(s) }).fold(f64::MAX, f64::min)
    }
}

/// The faces round some cells taken as one, looking out.
fn outside_of(w: &Work, list: &[u32]) -> Vec<Outer> {
    let mut faces: BTreeMap<u32, Outer> = BTreeMap::new();
    for c in list {
        let cell = &w.cells[*c as usize];
        for ((f, out), corners) in cell.iter().zip(outward(w.mesh, cell)) {
            if faces.remove(f).is_none() {
                faces.insert(*f, (*f, *out, corners));
            }
        }
    }
    faces.into_values().collect()
}

/// The best place inside to divide what these faces enclose from, and how deep it is to their size.
fn inside_of(g: &Geometry, faces: &[Outer], start: V3) -> (f64, V3) {
    let mut edges: HashSet<(u32, u32)> = HashSet::new();
    // An outside that touches itself along an edge cannot be closed off piece by piece
    let once = faces.iter().flat_map(|(_, _, k)| (0..k.len()).map(|i| (k[i], k[(i + 1) % k.len()]))).all(|e| edges.insert(e));
    if !once {
        return (f64::MIN, start);
    }
    let planes: Vec<(V3, V3)> = faces
        .iter()
        .map(|(f, out, _)| (g.face_centre[*f as usize], mul(unit(g.face_area[*f as usize]), if *out { 1.0 } else { -1.0 })))
        .collect();
    let volume: f64 = faces
        .iter()
        .map(|(f, out, _)| dot(g.face_area[*f as usize], sub(g.face_centre[*f as usize], start)) * if *out { 1.0 } else { -1.0 } / 3.0)
        .sum();
    let (apex, depth) = inmost(&planes, start);
    (depth / volume.abs().cbrt(), apex)
}

/// Cells whose middle is behind one of their faces, divided into pieces that meet where all faces are seen from, and how
/// many. That is a corner of the cell on the boundary or a new point inside; if there is neither, the cell takes
/// neighbours with it. The boundary keeps its shape: only flat faces are cut there, and none that is held. None if
/// nothing was divided.
/// Cells that moving points will hardly mend: with a face that is turned over, or at a face far over the limits.
/// Cubes are not among `cells`: those are always good.
pub fn unfit(parts: &Parts, points: &[V3], cells: usize, limits: Limits) -> Vec<u32> {
    let limits = Limits { non_orthogonality: 85.0, skewness: 1.2 * limits.skewness, ..Limits::NONE };
    let shape: Vec<(V3, V3)> = par::map(parts.sides.len(), |f| face_geometry(points, parts.corners(f)));
    let mut of: Vec<Vec<(u32, bool)>> = vec![vec![]; cells];
    for (f, (a, b)) in parts.sides.iter().enumerate() {
        for (c, out) in [(a, true), (b, false)] {
            if let Some(list) = of.get_mut(*c as usize) {
                list.push((f as u32, out));
            }
        }
    }
    let sides = |c: usize| {
        of[c].iter().map(|(f, out)| {
            let (m, a) = shape[*f as usize];
            (m, if *out { a } else { mul(a, -1.0) })
        })
    };
    let middle: Vec<(V3, f64)> = par::map(cells, |c| if of[c].is_empty() { ([0.0; 3], 0.0) } else { middle_of(sides(c)) });
    let mut bad: Vec<u32> = par::ranges(cells, 256, |r| {
        r.filter(|c| !of[*c].is_empty() && (middle[*c].1 <= 0.0 || sides(*c).any(|(m, a)| dot(a, sub(m, middle[*c].0)) <= 0.0)))
            .map(|c| c as u32)
            .collect::<Vec<u32>>()
    })
    .concat();
    let turned: HashSet<u32> = bad.iter().copied().collect();
    for (f, (a, b)) in parts.sides.iter().enumerate() {
        // Next to a cell that is turned over any angle can come out
        if turned.contains(a) || turned.contains(b) || *a as usize >= cells || (*b & PATCH == 0 && *b as usize >= cells) {
            continue;
        }
        let other = (*b & PATCH == 0).then(|| middle[*b as usize]);
        if fault(&limits, shape[f], middle[*a as usize], other, || parts.corners(f).iter().map(|p| points[*p as usize])) > 0.0 {
            bad.push(*a);
            bad.extend(other.map(|_| *b));
        }
    }
    bad.sort_unstable();
    bad.dedup();
    bad
}

fn divide_folded(mesh: &Mesh, unfit: Limits, held: impl Fn(&Patch) -> bool) -> Option<(Mesh, usize)> {
    let g = mesh.geometry();
    let w = Work::new(mesh, &g, unfit);
    let mut folded: BTreeSet<u32> = BTreeSet::new();
    for f in w.bad() {
        let (c, a) = (g.face_centre[f as usize], g.face_area[f as usize]);
        let sides = [Some((mesh.owner[f as usize], 1.0)), mesh.neighbour.get(f as usize).map(|c| (*c, -1.0))];
        folded.extend(sides.into_iter().flatten().filter(|(i, s)| s * dot(a, sub(c, w.centre[*i as usize])) <= 0.0).map(|x| x.0));
    }
    if folded.is_empty() {
        return None;
    }
    divide(mesh, &g, w, folded, held)
}

/// These cells, or each with as many neighbours as it takes, divided from a point that sees all of their faces.
fn divide(mesh: &Mesh, g: &Geometry, mut w: Work, folded: BTreeSet<u32>, held: impl Fn(&Patch) -> bool) -> Option<(Mesh, usize)> {
    w.cells = mesh.cells();
    let boundary = |f: u32| f as usize >= mesh.n_internal();
    let may_cut = |f: u32| {
        let (c, a) = (g.face_centre[f as usize], g.face_area[f as usize]);
        let off = |p: &u32| dot(unit(a), sub(mesh.points[*p as usize], c)).abs();
        let patch = |f: u32| &mesh.patches[mesh.patch_of(f as usize)];
        boundary(f) && !held(patch(f)) && !patch(f).coupled() && mesh.faces[f as usize].iter().all(|p| off(p) < 1e-3 * norm(a).sqrt())
    };
    let mut points = mesh.points.clone();
    let mut parts = Parts::default();
    // By face and side the cell there now
    let mut now: HashMap<(u32, bool), u32> = HashMap::new();
    let mut gone: HashSet<u32> = HashSet::new();
    let mut used: HashSet<u32> = HashSet::new();
    let (mut count, mut many) = (mesh.n_cells() as u32, 0);
    for c in folded {
        if used.contains(&c) {
            continue;
        }
        let start = w.centre[c as usize];
        let mut list = vec![c];
        let mut faces = outside_of(&w, &list);
        let (mut depth, mut apex) = inside_of(g, &faces, start);
        let mut pieces = None;
        if depth < 0.03 {
            let on: BTreeSet<u32> = faces.iter().filter(|x| boundary(x.0)).flat_map(|x| x.2.iter().copied()).collect();
            let from = on.into_iter().map(|p| Pieces::new(&faces, p, may_cut)).filter(|p| p.many > 1);
            let best = from.map(|p| (p.depth(mesh, g), p)).max_by(|a, b| a.0.total_cmp(&b.0));
            pieces = best.filter(|b| b.0 > 0.01).map(|b| b.1);
        }
        while pieces.is_none() && depth < 0.03 && list.len() < 6 {
            let next = faces.iter().filter(|x| !boundary(x.0)).map(|(f, out, _)| if *out { mesh.neighbour[*f as usize] } else { mesh.owner[*f as usize] });
            let next: BTreeSet<u32> = next.filter(|n| !used.contains(n)).collect();
            let with = |n: u32| {
                let list = [&list[..], &[n]].concat();
                let faces = outside_of(&w, &list);
                (inside_of(g, &faces, start), faces, list)
            };
            match next.into_iter().map(with).max_by(|a, b| a.0 .0.total_cmp(&b.0 .0)) {
                Some(more) if more.0 .0 > depth => ((depth, apex), faces, list) = more,
                _ => break,
            }
        }
        if pieces.is_none() && depth <= 0.0 {
            continue;
        }
        let pieces = pieces.unwrap_or_else(|| {
            points.push(apex);
            Pieces::new(&faces, points.len() as u32 - 1, |_| false)
        });
        let number = |i: usize| if i == 0 { c } else { count + i as u32 - 1 };
        let round: HashSet<u32> = faces.iter().map(|x| x.0).collect();
        gone.extend(list.iter().flat_map(|c| w.cells[*c as usize].iter().map(|x| x.0)).filter(|f| !round.contains(f)));
        gone.extend(pieces.cut.iter().map(|x| x.0));
        now.extend(pieces.kept.iter().map(|(f, out, i)| ((*f, *out), number(*i))));
        for (t, i, o) in &pieces.between {
            parts.face(t, number(*i), number(*o));
        }
        for (f, t, i) in &pieces.cut {
            parts.face(t, number(*i), PATCH | mesh.patch_of(*f as usize) as u32);
        }
        used.extend(&list);
        count += pieces.many as u32 - 1;
        many += 1;
    }
    if many == 0 {
        return None;
    }
    for (f, own) in mesh.owner.iter().enumerate().filter(|x| !gone.contains(&(x.0 as u32))) {
        let at = |c: u32, out: bool| now.get(&(f as u32, out)).copied().unwrap_or(c);
        let other = mesh.neighbour.get(f).map_or_else(|| PATCH | mesh.patch_of(f) as u32, |n| at(*n, false));
        parts.face(&mesh.faces[f], at(*own, true), other);
    }
    Some((parts.finish(points, count as usize, mesh.patches.clone()), many))
}

/// Cells at faces over the first limits joined with a neighbour, and how many. None if there is nothing to join.
fn join_unfit(mesh: &Mesh, unfit: Limits, limits: Limits, most: usize) -> Option<(Mesh, usize)> {
    let g = mesh.geometry();
    let mut w = Work::new(mesh, &g, unfit);
    let bad = w.bad();
    if bad.is_empty() {
        return None;
    }
    w.limits = limits;
    w.cells = mesh.cells();
    let mut worst: Vec<(Cost, u32)> = bad.into_iter().map(|f| (w.cost(&[f]), f)).collect();
    worst.sort_by(|a, b| b.0 .0.cmp(&a.0 .0).then(b.0 .1.total_cmp(&a.0 .1)).then(a.1.cmp(&b.1)));
    let with = partners(&mut w, most, worst.into_iter().map(|x| x.1));
    let many = with.iter().flatten().count();
    if many == 0 {
        return None;
    }
    Some((take_in(mesh, &with), many))
}

/// Cells that go into others: for each the one it goes into.
fn take_in(mesh: &Mesh, with: &[Option<u32>]) -> Mesh {
    let into = |c: u32| with[c as usize].unwrap_or(c);
    let mut parts = Parts::default();
    for (f, own) in mesh.owner.iter().enumerate() {
        let other = mesh.neighbour.get(f).map_or_else(|| PATCH | mesh.patch_of(f) as u32, |n| into(*n));
        if into(*own) != other {
            parts.face(&mesh.faces[f], into(*own), other);
        }
    }
    parts.finish(mesh.points.clone(), mesh.n_cells(), mesh.patches.clone())
}

/// The few cells left with a low orthogonal quality, for which that now counts as much as the angles. None if there are
/// none or many, or if that does not leave less over what a mesh is asked for.
fn lift(mesh: &Mesh, limits: Limits, passes: usize, held: impl Fn(&Patch) -> bool) -> Option<Mesh> {
    // The limits are a little inside what is asked for
    let low = Limits { quality: 0.67 * limits.quality, ..Limits::NONE };
    let angles = Limits { non_orthogonality: limits.non_orthogonality + 5.0, skewness: limits.skewness + 0.5, ..Limits::NONE };
    let steep = Limits { non_orthogonality: 85.0, ..Limits::NONE };
    let turned = Limits { pyramid: 1e-300, ..Limits::NONE };
    let g = mesh.geometry();
    let before = [low, angles, steep, turned].map(|l| Work::new(mesh, &g, l).bad().len());
    if before[0] == 0 || before[0] > FEW || late() {
        return None;
    }
    let next = improve_at(mesh, low, Limits { weight: 1.0, ..limits }, passes, None, held).mesh;
    let g = next.geometry();
    let after = [low, angles, steep, turned].map(|l| Work::new(&next, &g, l).bad().len());
    (after[0] + after[1] < before[0] + before[1] && after[2] <= before[2] && after[3] <= before[3]).then_some(next)
}

/// So many faces that would fail a mesh check are seen to one at a time.
const SOME: usize = 8;

/// The cells at faces that would fail a mesh check.
fn stuck(mesh: &Mesh, limits: Limits) -> Vec<u32> {
    let failed = Limits { non_orthogonality: 88.0, skewness: limits.skewness.max(3.95), ..Limits::NONE };
    let sides = |f: u32| [mesh.owner.get(f as usize), mesh.neighbour.get(f as usize)].into_iter().flatten().copied();
    Work::new(mesh, &mesh.geometry(), failed).bad().into_iter().flat_map(sides).collect()
}

/// The cells that a solver would call poor, by its own centres, if asked those that would fail a mesh check, and those on both sides of a
/// face inside the mesh that has next to no area for what its triangles have: nobody can say which way such a face looks.
fn refusable(mesh: &Mesh, failing: Option<Limits>, least: f64) -> Vec<u32> {
    let g = mesh.geometry();
    let none = |f: &usize| norm(g.face_area[*f]) < 0.25 * surface(|| mesh.faces[*f].iter().map(|p| mesh.points[*p as usize]));
    let blind = (0..mesh.n_internal()).filter(none).flat_map(|f| [mesh.owner[f], mesh.neighbour[f]]);
    let failing = failing.map(|limits| stuck(mesh, limits)).unwrap_or_default();
    let all: BTreeSet<u32> = crate::solver::poor(mesh, least).into_iter().chain(blind).chain(failing).collect();
    all.into_iter().collect()
}

/// The last few cells that a solver would call poor, by its own centres, one at a time and each in a small piece of its
/// own: it goes into a neighbour, gets flatter faces, or is divided, whichever leaves the least wrong there.
fn mend_last(mesh: &Mesh, limits: Limits, failing: Option<Limits>, least: f64, passes: usize, held: &(impl Fn(&Patch) -> bool + Sync)) -> Option<Mesh> {
    let angles = Limits { non_orthogonality: limits.non_orthogonality + 5.0, skewness: limits.skewness + 0.5, ..Limits::NONE };
    let folds = Limits { pyramid: 1e-300, ..Limits::NONE };
    let low = Limits { quality: 0.67 * limits.quality, ..Limits::NONE };
    let flat = Limits { flatness: 0.8, weight: 1.0, ..limits };
    // What is joined or divided is hardly ever good before its points have moved
    let start = Limits { quality: 0.67 * limits.quality, flatness: 0.6, growth: 2.0 * limits.growth, ..angles };
    let held = |p: &Patch| part::is_cut(p) || held(p);
    let settle = |m: Mesh| improve_at(&m, start, flat, passes, None, held).mesh;
    let count = |m: &Mesh| {
        let g = m.geometry();
        let [angles, folds, low] = [angles, folds, low].map(|l| Work::new(m, &g, l).bad().len());
        let poor = [REFUSED, least].map(|l| refusable(m, None, l).len());
        let mut faces = vec![0usize; m.n_cells()];
        m.owner.iter().chain(&m.neighbour).for_each(|c| faces[*c as usize] += 1);
        // A cell that takes in neighbour after neighbour gets so jagged that nothing can mend it any more
        let failing = failing.map_or(0, |limits| stuck(m, limits).len());
        let jagged = faces.iter().filter(|n| **n > MOST).count();
        [folds, poor[1], angles + low + 3 * jagged, 8 * poor[0] + 2 * poor[1] + angles + low + 3 * jagged, failing + poor[0]]
    };
    // What is poor all together, and where that is more than one cell also the first alone: what one place needs may do harm
    // at another. After those the neighbours that fit less well, and last those cut in two that were joined to no good
    let attempt = |now: &Mesh, first: u32, poor: &[u32], way: usize| match way {
        0 => Some(settle(now.clone())),
        1..=4 => Some(settle(join_poor(now, poor, flat, way - 1))),
        5 => {
            let g = now.geometry();
            divide(now, &g, Work::new(now, &g, limits), poor.iter().copied().collect(), held).map(|x| settle(x.0))
        }
        6 | 7 => Some(settle(join_across(now, poor, way == 6))),
        12 => rings::cut(now, poor, Limits { non_orthogonality: 85.0, skewness: limits.skewness.max(3.5), ..Limits::NONE }).map(settle),
        _ if poor.len() > 1 => Some(settle(join_poor(now, &[first], flat, way - 8))),
        _ => Some(settle(join_poor(now, poor, flat, way - 4))),
    };
    // For each piece the first way that leaves nothing poor at no price, or the best of all. All ways of all pieces share
    // the threads, and what is chosen does not depend on how many there are
    const TRIED: usize = 13;
    let mended = |pieces: &[(&Mesh, u32)]| -> Vec<Option<Mesh>> {
        let before = par::map_each(pieces.len(), |i| par::alone(|| (refusable(pieces[i].0, failing, least), count(pieces[i].0))));
        let good: Vec<AtomicUsize> = pieces.iter().map(|_| AtomicUsize::new(TRIED)).collect();
        let mut made = par::map_each(TRIED * pieces.len(), |job| {
            let (way, i) = (job / pieces.len(), job % pieces.len());
            if good[i].load(Relaxed) < way || late() {
                return None;
            }
            let ((piece, first), (poor, before)) = (pieces[i], &before[i]);
            let new = par::alone(|| attempt(piece, first, poor, way))?;
            let after = par::alone(|| count(&new));
            // Cells that are turned over come before all else, then what fails a mesh check or a solver's own: one is no
            // better than the other
            let rank = |x: &[usize; 5]| (x[0], x[4], x[3]);
            if rank(&after) >= rank(before) {
                return None;
            }
            if after[0] == 0 && after[1] == 0 && after[2] <= before[2] {
                good[i].fetch_min(way, Relaxed);
            }
            Some((rank(&after), new))
        });
        let choose = |i: usize| {
            let of = |way: usize| way * pieces.len() + i;
            let first = good[i].load(Relaxed);
            if first < TRIED {
                return made[of(first)].take().map(|x| x.1);
            }
            let best = (0..TRIED).filter(|w| made[of(*w)].is_some()).min_by_key(|w| made[of(*w)].as_ref().map(|x| x.0))?;
            made[of(best)].take().map(|x| x.1)
        };
        (0..pieces.len()).map(choose).collect()
    };
    let mut best: Option<Mesh> = None;
    // What did not help is not tried again on the same cells, which have the same points
    let mut tried: HashSet<[u64; 3]> = HashSet::new();
    let same = |m: &Mesh| m.points.iter().fold([0.0; 3], |s, p| add(s, *p)).map(f64::to_bits);
    let (mut fewest, mut idle) = (usize::MAX, 0);
    for round in 0..40 {
        if late() {
            break;
        }
        let now = best.as_ref().unwrap_or(mesh);
        // Later rounds are only for what a solver might refuse, which can need those beside it to get better first, and only
        // as long as that gets less
        let left = refusable(now, failing, least.min(REFUSED)).len();
        idle = if left < fewest { 0 } else { idle + 1 };
        fewest = fewest.min(left);
        if (round >= 3 && left == 0) || idle > 2 {
            break;
        }
        // As many at a time as are not beside each other
        let mut taken = vec![false; now.n_cells()];
        let mut pieces = vec![];
        let mut whole = None;
        for c in refusable(now, failing, least) {
            if taken[c as usize] {
                continue;
            }
            let Some(p) = part::take(now, &HashSet::from([c]), 4) else {
                whole = tried.insert(same(now)).then_some(c);
                break;
            };
            if !tried.contains(&same(&p.mesh)) && p.claim(now, &mut taken) {
                tried.insert(same(&p.mesh));
                pieces.push((p.number(c), p));
            }
        }
        if let Some(c) = whole {
            match mended(&[(now, c)]).pop().flatten() {
                Some(new) => best = Some(new),
                None => break,
            }
            continue;
        }
        let new = mended(&pieces.iter().map(|(c, p)| (&p.mesh, *c)).collect::<Vec<_>>());
        let changed: Vec<(&part::Piece, &Mesh)> = pieces.iter().zip(&new).filter_map(|((_, p), m)| m.as_ref().map(|m| (p, m))).collect();
        if pieces.is_empty() {
            break;
        }
        if !changed.is_empty() {
            let whole = part::put_back(now, &changed);
            best = whole.or(best);
        }
    }
    best
}

/// Each of these cells joined with the neighbour behind its worst face, or behind its largest: a thin one between two others
/// belongs to one of them, whatever that does to the faces before the points have moved.
fn join_across(mesh: &Mesh, poor: &[u32], worst: bool) -> Mesh {
    let (g, cells) = (mesh.geometry(), mesh.cells());
    let mut with: Vec<Option<u32>> = vec![None; cells.len()];
    let mut taken = vec![false; cells.len()];
    for c in poor.iter().copied().filter(|c| cells[*c as usize].len() > 3) {
        let inner = cells[c as usize].iter().map(|x| x.0 as usize).filter(|f| *f < mesh.n_internal());
        let best = inner
            .map(|f| {
                let (n, far) = (unit(g.face_area[f]), if mesh.owner[f] == c { mesh.neighbour[f] } else { mesh.owner[f] });
                let out = if mesh.owner[f] == c { 1.0 } else { -1.0 };
                let along = |to: V3| out * dot(n, unit(sub(to, g.cell_centre[c as usize])));
                let angle = along(g.face_centre[f]).min(along(g.cell_centre[far as usize]));
                (if worst { angle } else { -norm(g.face_area[f]) }, far)
            })
            .min_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((_, far)) = best.filter(|x| !taken[c as usize] && !taken[x.1 as usize]) {
            with[c as usize] = Some(far);
            (taken[c as usize], taken[far as usize]) = (true, true);
        }
    }
    take_in(mesh, &with)
}

/// Each of these cells joined with a neighbour: the one that leaves the least over the limits, or by `rank` the next.
fn join_poor(mesh: &Mesh, poor: &[u32], limits: Limits, rank: usize) -> Mesh {
    let mut w = Work::new(mesh, &mesh.geometry(), limits);
    w.cells = mesh.cells();
    let mut with: Vec<Option<u32>> = vec![None; w.cells.len()];
    let mut taken = vec![false; w.cells.len()];
    let across = |f: u32, c: u32| mesh.neighbour.get(f as usize).map(|n| if *n == c { mesh.owner[f as usize] } else { *n });
    for c in poor.iter().copied() {
        let near: BTreeSet<u32> = w.cells[c as usize].iter().filter_map(|x| across(x.0, c)).collect();
        if taken[c as usize] || near.iter().any(|n| taken[*n as usize]) {
            continue;
        }
        let mut fits: Vec<(Cost, u32)> = near
            .iter()
            .map(|n| {
                let (before, after, _) = w.together(c, *n);
                ((after.0.saturating_sub(before.0), after.1 - before.1), *n)
            })
            .collect();
        fits.sort_by(|a, b| a.0 .0.cmp(&b.0 .0).then(a.0 .1.total_cmp(&b.0 .1)));
        if let Some((_, n)) = fits.get(rank) {
            with[c as usize] = Some(*n);
            taken[c as usize] = true;
            near.iter().for_each(|n| taken[*n as usize] = true);
        }
    }
    take_in(mesh, &with)
}

/// Move points and join cells in turn, until every cell is within the limits or neither helps. Returns how many cells
/// went into a neighbour.
pub fn mend(mesh: &Mesh, limits: Limits, held: impl Fn(&Patch) -> bool) -> Result<(Mesh, usize)> {
    let mut mesh = improve(mesh, limits, 20, &held).mesh;
    let mut gone = 0;
    for _ in 0..5 {
        let (joined, n) = join_bad(&mesh, limits, 3)?;
        if n == 0 {
            break;
        }
        gone += n;
        mesh = improve(&joined, limits, 20, &held).mesh;
    }
    Ok((mesh, gone))
}

/// Join cells that are still over the limits with a neighbour, where the two together are better than they were apart.
/// The result is a polyhedron, and the shape of the mesh stays exactly as it was. Meshes with named cell sets are left
/// alone. Returns how many cells went.
fn join_bad(mesh: &Mesh, limits: Limits, passes: usize) -> Result<(Mesh, usize)> {
    let mut mesh = mesh.clone();
    let mut gone = 0;
    if !mesh.cell_zones.is_empty() {
        return Ok((mesh, 0));
    }
    for _ in 0..passes {
        let g = mesh.geometry();
        let mut w = Work::new(&mesh, &g, limits);
        w.cells = mesh.cells();
        // checkMesh's own middles, the same way as everywhere here
        for c in 0..w.cells.len() as u32 {
            (w.centre[c as usize], w.volume[c as usize]) = w.cell(c);
        }
        let mut bad: Vec<((usize, f64), u32)> = (0..mesh.faces.len() as u32)
            .map(|f| (w.cost(&[f]), f))
            .filter(|(cost, _)| cost.0 > 0 || cost.1 > 0.0)
            .collect();
        bad.sort_by(|a, b| b.0 .0.cmp(&a.0 .0).then(b.0 .1.total_cmp(&a.0 .1)).then(a.1.cmp(&b.1)));
        let with = partners(&mut w, usize::MAX, bad.into_iter().map(|x| x.1));
        let joined = with.iter().flatten().count();
        if joined == 0 {
            break;
        }
        gone += joined;
        let into = |c: u32| with[c as usize].unwrap_or(c);
        let inner = |f: u32| mesh.neighbour.get(f as usize).is_some_and(|n| into(*n) == into(mesh.owner[f as usize]));
        let mut b = Builder { points: mesh.points.clone(), patches: mesh.patches.clone(), ..Default::default() };
        for f in mesh.n_internal()..mesh.faces.len() {
            b.boundary(&mesh.faces[f], mesh.patch_of(f));
        }
        let mut cells: Vec<Vec<Vec<u32>>> = vec![vec![]; w.cells.len()];
        for (c, cell) in w.cells.iter().enumerate() {
            let loops = outward(&mesh, cell);
            cells[into(c as u32) as usize].extend(cell.iter().zip(loops).filter(|((f, _), _)| !inner(*f)).map(|(_, l)| l));
        }
        b.cells = cells.into_iter().filter(|c| !c.is_empty()).collect();
        mesh = b.finish()?;
    }
    Ok((mesh, gone))
}

const S: f64 = std::f64::consts::FRAC_1_SQRT_2;
const T: f64 = 0.577_350_269_189_625_8;
/// Along the axes, across them and into the corners.
const WAYS: [V3; 26] = [
    [1.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, -1.0, 0.0],
    [0.0, 0.0, 1.0],
    [0.0, 0.0, -1.0],
    [S, S, 0.0],
    [S, -S, 0.0],
    [-S, S, 0.0],
    [-S, -S, 0.0],
    [S, 0.0, S],
    [S, 0.0, -S],
    [-S, 0.0, S],
    [-S, 0.0, -S],
    [0.0, S, S],
    [0.0, S, -S],
    [0.0, -S, S],
    [0.0, -S, -S],
    [T, T, T],
    [T, T, -T],
    [T, -T, T],
    [T, -T, -T],
    [-T, T, T],
    [-T, T, -T],
    [-T, -T, T],
    [-T, -T, -T],
];

/// How far all faces together are over the limits: a few just over them are better than one cell without a volume.
pub fn total(mesh: &Mesh, limits: Limits) -> f64 {
    let g = mesh.geometry();
    let w = Work::new(mesh, &g, limits);
    w.bad().into_iter().map(|f| w.fault(f as usize)).sum()
}

/// Twelve times the volume of a tetrahedron to the power 2/3 over the squares of its edges: a regular one has about one, a
/// flat one nothing, whatever the angles at its faces are. Below zero it is inside out.
fn roundness([a, b, c, d]: [V3; 4]) -> f64 {
    let v = dot(cross(sub(b, a), sub(c, a)), sub(d, a)) / 6.0;
    let edges: f64 = [(a, b), (a, c), (a, d), (b, c), (b, d), (c, d)].iter().map(|(p, q)| dist(*p, *q).powi(2)).sum();
    v.signum() * 12.0 * (3.0 * v.abs()).powf(2.0 / 3.0) / edges.max(1e-300)
}

/// Tetrahedra as flat as a sheet, all four corners on walls that have to stay, are beyond moving points, and Gmsh has
/// already tried to turn their edges. Such a one is taken out with some of the tetrahedra round it, and the hole filled
/// from a new point inside it. Every face on the boundary stays. Returns how many went.
pub fn renew_flat(mesh: &Mesh, limits: Limits) -> Option<(Mesh, usize)> {
    // Thin ones are many beside layers, take long to look at, and hardly get better
    const FLAT: f64 = 0.01;
    const ENOUGH: f64 = 0.05;
    const MOST: usize = 16;
    let g = mesh.geometry();
    let bad = Work::new(mesh, &g, limits).bad();
    if bad.is_empty() {
        return None;
    }
    let cells = mesh.cells();
    let plain = |c: u32| cells[c as usize].len() == 4 && cells[c as usize].iter().all(|f| mesh.faces[f.0 as usize].len() == 3);
    let round = |c: u32| {
        let mut ids: Vec<u32> = cells[c as usize].iter().flat_map(|f| mesh.faces[f.0 as usize].iter().copied()).collect();
        ids.sort_unstable();
        ids.dedup();
        <[u32; 4]>::try_from(ids).map_or(1.0, |t| roundness(t.map(|p| mesh.points[p as usize])).abs())
    };
    let beside = |c: u32, f: u32| {
        let next = mesh.neighbour.get(f as usize)?;
        Some(if *next == c { mesh.owner[f as usize] } else { *next })
    };
    // The worst new tetrahedron, were these cells filled from one point
    let worth = |group: &[u32]| {
        let mut faces = vec![];
        for c in group {
            for ((f, _), points) in cells[*c as usize].iter().zip(outward(mesh, &cells[*c as usize])) {
                if beside(*c, *f).map_or(true, |o| !group.contains(&o)) {
                    faces.push(points);
                }
            }
        }
        let start = mean(faces.iter().map(|f| face_geometry(&mesh.points, f).0));
        let (mut top, _) = crate::convert::middle_of(&mesh.points, &faces, start);
        let worst = |top: V3| {
            let of = |f: &Vec<u32>| {
                let [a, b, c] = [0, 1, 2].map(|k| mesh.points[f[k] as usize]);
                roundness([a, c, b, top])
            };
            faces.iter().map(of).fold(f64::MAX, f64::min)
        };
        // Farthest from all faces is not yet the best shape
        let mut now = worst(top);
        let mut step = 0.25 * faces.iter().map(|f| dist(top, mesh.points[f[0] as usize])).fold(0.0, f64::max);
        for _ in 0..12 {
            let next = WAYS.iter().map(|d| add(top, mul(*d, step))).map(|p| (worst(p), p)).max_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
            if next.0 > now {
                (now, top) = next;
            } else {
                step *= 0.5;
            }
        }
        (now, top)
    };
    let mut flat: Vec<u32> = bad.iter().flat_map(|f| [Some(mesh.owner[*f as usize]), mesh.neighbour.get(*f as usize).copied()]).flatten().collect();
    flat.sort_unstable();
    flat.dedup();
    flat.retain(|c| plain(*c) && round(*c) < FLAT);
    let mut taken: HashSet<u32> = HashSet::new();
    let (mut groups, mut tops) = (vec![], vec![]);
    for c in flat {
        if taken.contains(&c) {
            continue;
        }
        let mut group = vec![c];
        let mut best = (ENOUGH, 0, [0.0; 3]);
        while group.len() < MOST {
            let mut next: Vec<u32> =
                group.iter().flat_map(|c| cells[*c as usize].iter().filter_map(|f| beside(*c, f.0))).collect();
            next.sort_unstable();
            next.dedup();
            next.retain(|n| !group.contains(n) && !taken.contains(n) && plain(*n));
            let tried = next.into_iter().map(|n| {
                group.push(n);
                let w = worth(&group);
                group.pop();
                (w.0, n, w.1)
            });
            let Some((w, n, top)) = tried.max_by(|a, b| a.0.total_cmp(&b.0).then(b.1.cmp(&a.1))) else { break };
            group.push(n);
            if w > best.0 {
                best = (w, group.len(), top);
            }
        }
        group.truncate(best.1);
        if !group.is_empty() {
            taken.extend(&group);
            groups.push(group);
            tops.push(best.2);
        }
    }
    if groups.is_empty() {
        return None;
    }
    Some((refill_from(mesh, &groups, &tops).ok()?, groups.len()))
}

/// Take out groups of cells and fill each hole with tetrahedra and pyramids that meet in one point.
pub fn refill(mesh: &Mesh, groups: &[Vec<u32>]) -> Result<Mesh> {
    refill_from(mesh, groups, &[])
}

/// The same, with the point for each hole where it is known.
fn refill_from(mesh: &Mesh, groups: &[Vec<u32>], tops: &[V3]) -> Result<Mesh> {
    let cells = mesh.cells();
    let mut group_of = vec![usize::MAX; cells.len()];
    for (g, list) in groups.iter().enumerate() {
        for c in list {
            group_of[*c as usize] = g;
        }
    }
    let mut b = Builder::from(mesh);
    let mut number = vec![u32::MAX; cells.len()];
    let mut holes: Vec<Vec<Vec<u32>>> = vec![vec![]; groups.len()];
    for f in mesh.n_internal()..mesh.faces.len() {
        b.boundary(&mesh.faces[f], mesh.patch_of(f));
    }
    for (c, cell) in cells.iter().enumerate() {
        let g = group_of[c];
        if g == usize::MAX {
            number[c] = b.cells.len() as u32;
            b.cells.push(outward(mesh, cell));
            continue;
        }
        for ((f, _), points) in cell.iter().zip(outward(mesh, cell)) {
            let other = mesh.neighbour.get(*f as usize).map(|n| if *n as usize == c { mesh.owner[*f as usize] } else { *n });
            if other.map_or(true, |o| group_of[o as usize] != g) {
                holes[g].push(points);
            }
        }
    }
    for (g, faces) in holes.into_iter().enumerate().filter(|f| !f.1.is_empty()) {
        let start = mean(faces.iter().map(|f| face_geometry(&b.points, f).0));
        let (apex, depth) = tops.get(g).map_or_else(|| crate::convert::middle_of(&b.points, &faces, start), |p| (*p, 1.0));
        if depth <= 0.0 {
            return Err("The hole left by the cells cannot be filled from one point. Take out more, or fewer, cells".into());
        }
        let apex = b.point(apex);
        for f in faces {
            let mut new = vec![f.clone()];
            for k in 0..f.len() {
                new.push(vec![f[(k + 1) % f.len()], f[k], apex]);
            }
            b.cells.push(new);
        }
    }
    for zone in b.cell_zones.values_mut() {
        *zone = zone.iter().map(|c| number[*c as usize]).filter(|c| *c != u32::MAX).collect();
    }
    b.finish()
}

/// Make cells into one with a neighbour, across the largest face between them.
pub fn merge_cells(mesh: &Mesh, which: &[u32]) -> Result<Mesh> {
    let g = mesh.geometry();
    let cells = mesh.cells();
    let mut into: Vec<u32> = (0..cells.len() as u32).collect();
    for c in which {
        let across = cells[*c as usize]
            .iter()
            .filter(|(f, _)| (*f as usize) < mesh.n_internal())
            .map(|(f, _)| {
                let (o, n) = (mesh.owner[*f as usize], mesh.neighbour[*f as usize]);
                (norm(g.face_area[*f as usize]), if o == *c { n } else { o })
            })
            .filter(|(_, n)| into[*n as usize] == *n && !which.contains(n))
            .max_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((_, n)) = across {
            into[*c as usize] = n;
        }
    }
    let mut b = Builder::from(mesh);
    for f in mesh.n_internal()..mesh.faces.len() {
        b.boundary(&mesh.faces[f], mesh.patch_of(f));
    }
    let mut joined: HashMap<u32, Vec<Vec<u32>>> = HashMap::new();
    for (c, cell) in cells.iter().enumerate() {
        for ((f, _), points) in cell.iter().zip(outward(mesh, cell)) {
            let f = *f as usize;
            let inside = f < mesh.n_internal() && into[mesh.owner[f] as usize] == into[mesh.neighbour[f] as usize];
            if !inside {
                joined.entry(into[c]).or_default().push(points);
            }
        }
    }
    let mut number = vec![u32::MAX; cells.len()];
    for c in 0..cells.len() as u32 {
        if let Some(faces) = joined.remove(&c) {
            number[c as usize] = b.cells.len() as u32;
            b.cells.push(faces);
        }
    }
    for zone in b.cell_zones.values_mut() {
        *zone = zone.iter().map(|c| number[*c as usize]).filter(|c| *c != u32::MAX).collect();
    }
    b.finish()
}

/// Bring two points together. Faces and cells that vanish are taken out.
pub fn merge_points(mesh: &Mesh, a: u32, b: u32, at: V3) -> Result<Mesh> {
    let mut out = Builder::from(mesh);
    out.points[a as usize] = at;
    let squeeze = |f: &[u32]| {
        let mut new: Vec<u32> = f.iter().map(|p| if *p == b { a } else { *p }).collect();
        new.dedup();
        if new.len() > 1 && new.first() == new.last() {
            new.pop();
        }
        new
    };
    for f in mesh.n_internal()..mesh.faces.len() {
        let new = squeeze(&mesh.faces[f]);
        if new.len() > 2 {
            out.boundary(&new, mesh.patch_of(f));
        }
    }
    let mut number = vec![u32::MAX; mesh.n_cells()];
    for (c, cell) in mesh.cells().iter().enumerate() {
        let mut faces: Vec<Vec<u32>> = outward(mesh, cell).iter().map(|f| squeeze(f)).filter(|f| f.len() > 2).collect();
        // A cell squeezed flat has two faces with the same points left
        let mut seen: HashSet<Vec<u32>> = HashSet::new();
        let flat = faces.len() < 4 || !faces.iter().all(|f| seen.insert(key(f)));
        if !flat {
            number[c] = out.cells.len() as u32;
            out.cells.push(std::mem::take(&mut faces));
        } else if faces.iter().any(|f| out.on_patch.contains_key(&key(f))) && seen.len() > 1 {
            return Err("Bringing these points together would flatten a cell on the boundary".into());
        }
    }
    for zone in out.cell_zones.values_mut() {
        *zone = zone.iter().map(|c| number[*c as usize]).filter(|c| *c != u32::MAX).collect();
    }
    out.finish()
}

/// Carry moves of boundary points into the mesh by inverse distance weighting (Luke, Collins and Blades, Journal of
/// Computational Physics 231, 2012), so that points near a wall move with it and those far away hardly at all. Points
/// that are on none of the `held` patches, and have no move of their own, follow like those inside.
pub fn morph(mesh: &mut Mesh, moves: &HashMap<u32, V3>, held: &[usize]) {
    let mut boundary: BTreeSet<u32> = moves.keys().copied().collect();
    for p in held {
        let p = &mesh.patches[*p];
        boundary.extend((p.start..p.start + p.size).flat_map(|f| mesh.faces[f].iter().copied()));
    }
    let mut weight: HashMap<u32, f64> = HashMap::new();
    for f in mesh.n_internal()..mesh.faces.len() {
        let f = &mesh.faces[f];
        let share = norm(face_geometry(&mesh.points, f).1) / f.len() as f64;
        for p in f {
            *weight.entry(*p).or_default() += share;
        }
    }
    let known: Vec<(V3, V3, f64)> = boundary
        .iter()
        .map(|p| (mesh.points[*p as usize], moves.get(p).copied().unwrap_or([0.0; 3]), weight[p]))
        .collect();
    let largest = known.iter().map(|k| norm(k.1)).fold(0.0, f64::max);
    if largest == 0.0 {
        return;
    }
    let centre = mean(known.iter().map(|k| k.0));
    let span = known.iter().map(|k| dist(k.0, centre)).fold(0.0, f64::max);
    let near = (5.0 * largest).min(span);
    let old = mesh.points.clone();
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let share = old.len().div_ceil(threads).max(1);
    std::thread::scope(|scope| {
        for (n, part) in mesh.points.chunks_mut(share).enumerate() {
            let (old, known, boundary, moves) = (&old, &known, &boundary, &moves);
            scope.spawn(move || {
                for (i, p) in part.iter_mut().enumerate() {
                    let at = (n * share + i) as u32;
                    if boundary.contains(&at) {
                        *p = add(*p, moves.get(&at).copied().unwrap_or([0.0; 3]));
                        continue;
                    }
                    let (mut sum, mut total) = ([0.0; 3], 0.0);
                    for (q, s, a) in known.iter() {
                        let r = dist(old[at as usize], *q).max(1e-300);
                        let w = a * ((span / r).powi(3) + (near / r).powi(5));
                        sum = add(sum, mul(*s, w));
                        total += w;
                    }
                    *p = add(*p, mul(sum, 1.0 / total));
                }
            });
        }
    });
}
