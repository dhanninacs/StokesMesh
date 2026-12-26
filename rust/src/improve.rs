//! Making a finished mesh better by moving points, only where it is bad.

use crate::build::*;
use crate::fill::assemble::{Parts, PATCH};
use crate::mesh::*;
use crate::vec3::*;
use std::collections::{BTreeSet, HashMap, HashSet};

#[derive(Clone, Copy, Debug)]
pub struct Limits {
    /// Degrees between the line joining two cells and their common face's normal.
    pub non_orthogonality: f64,
    /// As checkMesh measures it.
    pub skewness: f64,
    /// Smallest pyramid from a cell's centre to a face, as a part of the cell's volume.
    pub pyramid: f64,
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
    let d = if let Some(nb) = other {
        pyramid(nb.1, -1.0, sub(c, nb.0));
        let d = sub(nb.0, own.0);
        let angle = (dot(d, n) / norm(d).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees();
        // One where the angle reaches 90 degrees: a face close to it is worse than several just over the limit
        let limit = limits.non_orthogonality;
        over(1.0 + (angle - limit) / (90.0 - limit).max(5.0), 1.0);
        d
    } else {
        mul(n, dot(n, from))
    };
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
    sum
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

struct Work<'a> {
    mesh: &'a Mesh,
    points: Vec<V3>,
    cells: Vec<Vec<(u32, bool)>>,
    around: Vec<Vec<u32>>,
    centre: Vec<V3>,
    volume: Vec<f64>,
    limits: Limits,
}

impl Work<'_> {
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

    /// How far a face is over the limits. Zero is good.
    fn fault(&self, f: usize) -> f64 {
        let side = |c: u32| (self.centre[c as usize], self.volume[c as usize]);
        let own = side(self.mesh.owner[f]);
        let other = self.mesh.neighbour.get(f).map(|c| side(*c));
        let points = &self.mesh.faces[f];
        fault(&self.limits, face_geometry(&self.points, points), own, other, || points.iter().map(|p| self.points[*p as usize]))
    }

    fn faces_near(&self, p: u32) -> Vec<u32> {
        let mut faces: Vec<u32> =
            self.around[p as usize].iter().flat_map(|c| self.cells[*c as usize].iter().map(|f| f.0)).collect();
        faces.sort_unstable();
        faces.dedup();
        faces
    }

    fn refresh(&mut self, p: u32) {
        for i in 0..self.around[p as usize].len() {
            let c = self.around[p as usize][i];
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
}

type Cost = (usize, f64);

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
        let own = &work.around[point as usize];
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
        for ((f, sides, _), shape) in self.faces.iter().zip(&self.shape) {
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

    /// A better place for the point, looked for in steps that get smaller.
    fn settle(&mut self, hold: &Hold, pass: usize) -> Option<V3> {
        let start = self.work.points[self.point as usize];
        let (folds, sum) = self.cost(start, (usize::MAX, f64::MAX));
        if sum <= 0.0 && folds == 0 {
            return None;
        }
        // Faces that are turned over and parts of faces that are, in one number: it may only go down
        let mut cost = (folds + self.turned(start), sum);
        let reach = self
            .faces
            .iter()
            .flat_map(|f| self.work.mesh.faces[f.0 as usize].iter())
            .filter(|q| **q != self.point)
            .map(|q| dist(self.work.points[*q as usize], start))
            .fold(f64::MAX, f64::min);
        let mut step = 0.3 * reach / (1.0 + pass as f64 * 0.3);
        let mut here = start;
        // A step has to be worth it, or a point creeps along a flat stretch of the cost for ever
        for _ in 0..60 {
            if step <= 1e-3 * reach || (cost.0 == 0 && cost.1 <= 0.0) {
                break;
            }
            let mut best = (cost, here);
            for d in WAYS {
                let mut q = add(here, mul(d, step));
                if let Hold::Slides(triangles) = hold {
                    q = nearest_of(triangles, q);
                }
                let less = |c: Cost, than: Cost| c.0 < than.0 || (c.0 == than.0 && c.1 < than.1 * (1.0 - 1e-3));
                let c = self.cost(q, best.0);
                // The parts take longer to count, so only where they decide
                if less(c, best.0) {
                    let c = (c.0 + self.turned(q), c.1);
                    if less(c, best.0) {
                        best = (c, q);
                    }
                }
            }
            if best.1 != here {
                (cost, here) = best;
            } else {
                step *= 0.5;
            }
        }
        (here != start).then_some(here)
    }
}

/// Where a point on the boundary may go.
enum Hold {
    Free,
    /// On the surface given by these triangles.
    Slides(Vec<[V3; 3]>),
    Fixed,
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

pub fn nearest_of(triangles: &[[V3; 3]], p: V3) -> V3 {
    triangles.iter().map(|t| nearest_on(t, p)).min_by(|a, b| dist(*a, p).total_cmp(&dist(*b, p))).unwrap_or(p)
}

pub struct Outcome {
    pub mesh: Mesh,
    pub bad_before: usize,
    pub bad_after: usize,
    pub moved: usize,
}

/// Move points near faces that are over the limits until they are not, or until nothing helps. Points on the boundary
/// slide along it; those on edges, corners and between patches stay where they are, and so do those on a patch that
/// `held` says to leave.
pub fn improve(mesh: &Mesh, limits: Limits, passes: usize, held: impl Fn(&Patch) -> bool) -> Outcome {
    let g = mesh.geometry();
    let cells = mesh.cells();
    let mut around: Vec<Vec<u32>> = vec![vec![]; mesh.points.len()];
    for (c, cell) in cells.iter().enumerate() {
        let points: BTreeSet<u32> = cell.iter().flat_map(|(f, _)| mesh.faces[*f as usize].iter().copied()).collect();
        for p in points {
            around[p as usize].push(c as u32);
        }
    }
    let mut on: HashMap<u32, Vec<u32>> = HashMap::new();
    for f in mesh.n_internal()..mesh.faces.len() {
        for p in &mesh.faces[f] {
            on.entry(*p).or_default().push(f as u32);
        }
    }
    let hold = |p: u32| -> Hold {
        let Some(faces) = on.get(&p) else { return Hold::Free };
        let patch = mesh.patch_of(faces[0] as usize);
        let n = unit(g.face_area[faces[0] as usize]);
        let smooth = faces
            .iter()
            .all(|f| mesh.patch_of(*f as usize) == patch && dot(unit(g.face_area[*f as usize]), n) > 0.9);
        if held(&mesh.patches[patch]) || !smooth {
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
            let f = &mesh.faces[f as usize];
            let at = |i: usize| mesh.points[f[i % f.len()] as usize];
            if f.len() == 3 {
                triangles.push([at(0), at(1), at(2)]);
            } else {
                let m = mean((0..f.len()).map(at));
                triangles.extend((0..f.len()).map(|i| [at(i), at(i + 1), m]));
            }
        }
        Hold::Slides(triangles)
    };

    let mut w = Work {
        mesh,
        points: mesh.points.clone(),
        cells,
        around,
        centre: g.cell_centre.clone(),
        volume: g.cell_volume.clone(),
        limits,
    };
    let mut bad: Vec<u32> = (0..mesh.faces.len() as u32).filter(|f| w.fault(*f as usize) > 0.0).collect();
    let bad_before = bad.len();
    let mut moved: HashSet<u32> = HashSet::new();
    let mut holds: HashMap<u32, Hold> = HashMap::new();
    for pass in 0..passes {
        if bad.is_empty() {
            break;
        }
        // The points of both cells at each bad face, a little inside the limits so that they stay good
        let mut points: BTreeSet<u32> = BTreeSet::new();
        for f in &bad {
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
        // In turns: points of one turn have no cell in common that either changes, so they can move at the same time
        let mut turns: Vec<Vec<u32>> = vec![];
        let (mut change, mut look): (HashMap<u32, u128>, HashMap<u32, u128>) = Default::default();
        for p in points {
            if matches!(holds[&p], Hold::Fixed) {
                continue;
            }
            let own = &w.around[p as usize];
            let mut wide: Vec<u32> = own.clone();
            for c in own {
                for (f, _) in &w.cells[*c as usize] {
                    wide.push(mesh.owner[*f as usize]);
                    wide.extend(mesh.neighbour.get(*f as usize));
                }
            }
            let of = |m: &HashMap<u32, u128>, c: &u32| m.get(c).copied().unwrap_or(0);
            let used = wide.iter().fold(0, |s, c| s | of(&change, c)) | own.iter().fold(0, |s, c| s | of(&look, c));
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
                *change.entry(*c).or_default() |= 1 << turn;
            }
            for c in &wide {
                *look.entry(*c).or_default() |= 1 << turn;
            }
        }
        let mut any = false;
        for turn in turns {
            let new = {
                let (w, holds) = (&w, &holds);
                crate::fill::par::ranges(turn.len(), 4, |r| {
                    r.map(|i| Near::new(w, turn[i]).settle(&holds[&turn[i]], pass)).collect::<Vec<_>>()
                })
            };
            for (p, q) in turn.iter().zip(new.into_iter().flatten()) {
                if let Some(q) = q {
                    w.points[*p as usize] = q;
                    w.refresh(*p);
                    moved.insert(*p);
                    any = true;
                }
            }
        }
        // Only faces of cells that changed can have changed
        let mut look: BTreeSet<u32> = bad.iter().copied().collect();
        for p in &moved {
            look.extend(w.faces_near(*p));
        }
        bad = look.into_iter().filter(|f| w.fault(*f as usize) > 0.0).collect();
        if !any {
            break;
        }
    }
    let mut new = mesh.clone();
    new.points = std::mem::take(&mut w.points);
    Outcome { mesh: new, bad_before, bad_after: bad.len(), moved: moved.len() }
}

/// For cells at these faces, the worst first, the neighbours that may go into them because the two together are better than
/// they were apart: by neighbour the cell it goes into.
fn partners(w: &mut Work, bad: impl Iterator<Item = u32>) -> Vec<Option<u32>> {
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
                let less = |a: (usize, f64), b: (usize, f64)| a.0 < b.0 || (a.0 == b.0 && a.1 < b.1);
                if less(after, (before.0, 0.8 * before.1)) && best.map_or(true, |b| less(after, b.0)) {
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

/// As `improve`, and where moving points leaves faces that no solver should get, turned over or skewed, their cells go
/// into a neighbour. For meshes without named sets of cells or faces.
pub fn repair(mesh: &Mesh, limits: Limits, passes: usize) -> Outcome {
    let mut done = improve(mesh, limits, passes, |_| false);
    for _ in 0..4 {
        let Some(mesh) = join_unfit(&done.mesh, limits) else { break };
        done = Outcome { bad_before: done.bad_before, ..improve(&mesh, limits, passes, |_| false) };
    }
    done
}

/// Cells with faces that are turned over or skewed, joined with a neighbour. None if there is nothing to join.
fn join_unfit(mesh: &Mesh, limits: Limits) -> Option<Mesh> {
    let g = mesh.geometry();
    let mut w = Work {
        mesh,
        points: mesh.points.clone(),
        cells: vec![],
        around: vec![],
        centre: g.cell_centre,
        volume: g.cell_volume,
        limits: Limits { non_orthogonality: 89.0, pyramid: 1e-300, ..limits },
    };
    let unfit: Vec<u32> = (0..mesh.faces.len() as u32).filter(|f| w.fault(*f as usize) > 0.0).collect();
    if unfit.is_empty() {
        return None;
    }
    w.limits = limits;
    w.cells = mesh.cells();
    let with = partners(&mut w, unfit.into_iter());
    if with.iter().all(Option::is_none) {
        return None;
    }
    let into = |c: u32| with[c as usize].unwrap_or(c);
    let mut parts = Parts::default();
    for (f, own) in mesh.owner.iter().enumerate() {
        let other = mesh.neighbour.get(f).map_or_else(|| PATCH | mesh.patch_of(f) as u32, |n| into(*n));
        if into(*own) != other {
            parts.face(&mesh.faces[f], into(*own), other);
        }
    }
    Some(parts.finish(mesh.points.clone(), mesh.n_cells(), mesh.patches.clone()))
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
        let mut w = Work {
            mesh: &mesh,
            points: mesh.points.clone(),
            cells: mesh.cells(),
            around: vec![],
            centre: g.cell_centre.clone(),
            volume: g.cell_volume.clone(),
            limits,
        };
        // checkMesh's own middles, the same way as everywhere here
        for c in 0..w.cells.len() as u32 {
            (w.centre[c as usize], w.volume[c as usize]) = w.cell(c);
        }
        let mut bad: Vec<((usize, f64), u32)> = (0..mesh.faces.len() as u32)
            .map(|f| (w.cost(&[f]), f))
            .filter(|(cost, _)| cost.0 > 0 || cost.1 > 0.0)
            .collect();
        bad.sort_by(|a, b| b.0 .0.cmp(&a.0 .0).then(b.0 .1.total_cmp(&a.0 .1)).then(a.1.cmp(&b.1)));
        let with = partners(&mut w, bad.into_iter().map(|x| x.1));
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

/// Take out groups of cells and fill each hole with tetrahedra and pyramids that meet in one point.
pub fn refill(mesh: &Mesh, groups: &[Vec<u32>]) -> Result<Mesh> {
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
    for faces in holes.into_iter().filter(|f| !f.is_empty()) {
        let start = mean(faces.iter().map(|f| face_geometry(&b.points, f).0));
        let (apex, depth) = crate::convert::middle_of(&b.points, &faces, start);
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
