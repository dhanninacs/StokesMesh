//! Is the mesh fit to run on? The checks OpenFOAM's checkMesh makes without options, on all cores.
//!
//! The limits, the wording and the order are checkMesh's, so what reads its log reads this one. How many parts a mesh
//! falls into is found by joining cells across each face once, where checkMesh passes a number from cell to neighbour
//! until nothing changes, which takes as many rounds as the mesh is cells long.

use crate::cores;
use crate::mesh::*;
use crate::periodic::{place, Place};
use crate::vec3::*;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicU32, AtomicU8, Ordering::Relaxed};

// OpenFOAM's rootVSmall, vSmall and rootSmall; its small is f64::EPSILON
const TINY: f64 = 1.4916681462400413e-154;
const NONE: f64 = f64::MIN_POSITIVE;
const FLAT: f64 = 1.4901161193847656e-8;
/// Marks a face that points into the cell.
const INWARD: u32 = 1 << 31;

pub struct Limits {
    /// In degrees.
    pub non_orthogonality: f64,
    pub skewness: f64,
    /// The region of every cell, or nothing. A face between two regions is a wall to each of them.
    pub regions: Vec<u32>,
    /// Only what checkMesh looks at, and nothing of what a solver's own check does.
    pub checkmesh_only: bool,
}

/// A number with six digits, as C++ streams write it.
fn short(x: f64) -> String {
    if x == 0.0 {
        return "0".into();
    }
    if !x.is_finite() {
        return format!("{x}").to_lowercase();
    }
    let s = format!("{x:.5e}");
    let (digits, power) = s.split_once('e').unwrap();
    let power: i32 = power.parse().unwrap();
    let trim = |s: &str| if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.into() };
    if (-4..6).contains(&power) {
        trim(&format!("{x:.*}", (5 - power) as usize))
    } else {
        format!("{}e{}{:02}", trim(digits), if power < 0 { '-' } else { '+' }, power.abs())
    }
}

fn point(p: V3) -> String {
    format!("({} {} {})", short(p[0]), short(p[1]), short(p[2]))
}

/// The faces around every cell.
struct Around {
    start: Vec<usize>,
    faces: Vec<AtomicU32>,
}

impl Around {
    fn new(mesh: &Mesh, n: usize) -> Around {
        let used = cores::counters(n);
        let sides = [(&mesh.owner, 0), (&mesh.neighbour, INWARD)];
        for (cells, _) in sides {
            cores::pieces(cells.len(), |r| cells[r].iter().for_each(|c| {
                used[*c as usize].fetch_add(1, Relaxed);
            }));
        }
        let mut start = Vec::with_capacity(n + 1);
        let mut sum = 0;
        start.push(0);
        for u in &used {
            sum += u.swap(0, Relaxed) as usize;
            start.push(sum);
        }
        let faces = cores::counters(sum);
        for (cells, mark) in sides {
            cores::pieces(cells.len(), |r| r.for_each(|f| {
                let c = cells[f] as usize;
                faces[start[c] + used[c].fetch_add(1, Relaxed) as usize].store(f as u32 | mark, Relaxed);
            }));
        }
        Around { start, faces }
    }

    /// The faces of one cell: those it owns, then the others, each by number.
    fn of(&self, c: usize, out: &mut Vec<u32>) {
        out.clear();
        out.extend(self.faces[self.start[c]..self.start[c + 1]].iter().map(|f| f.load(Relaxed)));
        out.sort_unstable();
    }
}

/// How many parts the cells fall into, joined two at a time.
fn parts(n: usize, joins: &[(&[u32], &[u32])]) -> usize {
    let parent = cores::counters(n);
    cores::pieces(n, |r| r.for_each(|i| parent[i].store(i as u32, Relaxed)));
    let top = |mut x: u32| loop {
        let p = parent[x as usize].load(Relaxed);
        if p == x {
            return x;
        }
        let above = parent[p as usize].load(Relaxed);
        if above != p {
            let _ = parent[x as usize].compare_exchange_weak(p, above, Relaxed, Relaxed);
        }
        x = above;
    };
    for (a, b) in joins {
        cores::pieces(a.len(), |r| r.for_each(|i| loop {
            let (x, y) = (top(a[i]), top(b[i]));
            // The lower number stays on top, so no two threads can close a ring
            let (low, high) = (x.min(y), x.max(y));
            if low == high || parent[high as usize].compare_exchange(high, low, Relaxed, Relaxed).is_ok() {
                break;
            }
        }));
    }
    cores::pieces(n, |r| r.filter(|i| parent[*i].load(Relaxed) as usize == *i).count()).into_iter().sum()
}

struct Pair {
    one: usize,
    two: usize,
    place: Place,
}

fn word<'a>(p: &'a Patch, key: &str) -> Option<&'a str> {
    p.extra.iter().find(|e| e.0 == key).map(|e| e.1.trim())
}

fn periodic(mesh: &Mesh) -> Result<Vec<Pair>> {
    let mut out = vec![];
    for (a, p) in mesh.patches.iter().enumerate() {
        if p.kind.starts_with("processor") && p.size > 0 {
            return Err("This is one processor's share of a mesh. Check the whole mesh, or run reconstructPar first".into());
        }
        if !p.kind.starts_with("cyclic") || p.size == 0 {
            continue;
        }
        let other = word(p, "neighbourPatch").ok_or(format!("The periodic patch {} names no neighbourPatch", p.name))?;
        let b = mesh.patch(other)?;
        if mesh.patches[b].size != p.size {
            return Err(format!("The periodic patches {} and {other} differ in their number of faces", p.name));
        }
        if a < b {
            let kind = word(p, "transformType").or(word(p, "transform"));
            let vector = |key: &str| -> Result<V3> {
                let text = word(p, key).ok_or(format!("The periodic patch {} has no {key}", p.name))?;
                let x: Vec<f64> = text.trim_matches(['(', ')']).split_whitespace().filter_map(|x| x.parse().ok()).collect();
                x.try_into().map_err(|_| format!("The patch {}: {key} is not three numbers", p.name))
            };
            let about = match kind {
                Some("rotational") => Some((vector("rotationAxis")?, vector("rotationCentre")?)),
                _ => None,
            };
            let place = if kind == Some("none") { Place::here() } else { place(mesh, a, b, about)? };
            out.push(Pair { one: a, two: b, place });
        }
    }
    Ok(out)
}

/// What the cells add up to.
struct Cells {
    illegal: usize,
    several: usize,
    disorder: bool,
    open: usize,
    openness: f64,
    long: usize,
    aspect: f64,
    volume: [f64; 3],
    inside_out: usize,
    /// Hexahedra, prisms, wedges, pyramids, tet wedges, tetrahedra.
    shapes: [usize; 6],
    others: BTreeMap<usize, usize>,
}

impl Cells {
    fn new() -> Cells {
        Cells {
            illegal: 0,
            several: 0,
            disorder: false,
            open: 0,
            openness: 0.0,
            long: 0,
            aspect: f64::MIN,
            volume: [f64::MAX, f64::MIN, 0.0],
            inside_out: 0,
            shapes: [0; 6],
            others: BTreeMap::new(),
        }
    }

    fn join(&mut self, x: Cells) {
        self.illegal += x.illegal;
        self.several += x.several;
        self.disorder |= x.disorder;
        self.open += x.open;
        self.openness = self.openness.max(x.openness);
        self.long += x.long;
        self.aspect = self.aspect.max(x.aspect);
        self.volume = [self.volume[0].min(x.volume[0]), self.volume[1].max(x.volume[1]), self.volume[2] + x.volume[2]];
        self.inside_out += x.inside_out;
        for (a, b) in self.shapes.iter_mut().zip(x.shapes) {
            *a += b;
        }
        for (k, v) in x.others {
            *self.others.entry(k).or_default() += v;
        }
    }
}

/// The middle of every cell, and what they add up to.
fn cells(mesh: &Mesh, n: usize, face: &[(V3, V3)], flow: [bool; 3]) -> (Vec<V3>, Cells) {
    let around = Around::new(mesh, n);
    cores::lap("faces around cells");
    let inner = mesh.n_internal();
    let mut sum = Cells::new();
    let mut centre = vec![[0.0; 3]; n];
    for part in cores::chunks(&mut centre, cores::PIECE, |from, centre| {
        let mut s = Cells::new();
        let (mut mine, mut points, mut beyond) = (vec![], vec![], vec![]);
        for (i, centre) in centre.iter_mut().enumerate() {
            let c = from + i;
            around.of(c, &mut mine);
            let sides = || mine.iter().map(|f| (face[(f & !INWARD) as usize], if f & INWARD == 0 { 1.0 } else { -1.0 }));
            s.illegal += (mine.len() <= 3) as usize;

            // Volume and centre, from pyramids to a first guess at the middle
            let middle = mul(sides().fold([0.0; 3], |m, ((x, _), _)| add(m, x)), 1.0 / mine.len().max(1) as f64);
            let (mut volume, mut moment, mut open, mut shadow) = (0.0, [0.0; 3], [0.0; 3], [0.0; 3]);
            for ((x, a), sign) in sides() {
                let v = sign * dot(a, sub(x, middle));
                volume += v;
                moment = add(moment, mul(add(mul(x, 0.75), mul(middle, 0.25)), v));
                open = add(open, mul(a, sign));
                shadow = add(shadow, a.map(f64::abs));
            }
            *centre = if volume.abs() > NONE { mul(moment, 1.0 / volume) } else { middle };
            volume /= 3.0;
            s.volume = [s.volume[0].min(volume), s.volume[1].max(volume), s.volume[2] + volume];
            s.inside_out += (volume < NONE) as usize;

            let openness = (0..3).map(|i| open[i].abs() / (shadow[i] + TINY)).fold(0.0, f64::max);
            s.openness = s.openness.max(openness);
            s.open += (openness > 1e-6) as usize;
            let seen = || (0..3).filter(|i| flow[*i]).map(|i| shadow[i]);
            let mut aspect = seen().fold(f64::MIN, f64::max) / (seen().fold(f64::MAX, f64::min) + TINY);
            if flow == [true; 3] {
                aspect = aspect.max((shadow[0] + shadow[1] + shadow[2]) / 6.0 / volume.max(TINY).powf(2.0 / 3.0));
            }
            s.aspect = s.aspect.max(aspect);
            s.long += (aspect > 1000.0) as usize;

            // Faces to higher cells have to come in the order of those cells
            beyond.clear();
            beyond.extend(mine.iter().filter(|f| ((*f & !INWARD) as usize) < inner).filter_map(|f| {
                let i = (f & !INWARD) as usize;
                let other = if f & INWARD == 0 { mesh.neighbour[i] } else { mesh.owner[i] };
                (other as usize > c).then_some((other, i))
            }));
            beyond.sort_by_key(|x| x.0);
            s.several += beyond.windows(2).any(|w| w[0].0 == w[1].0) as usize;
            s.disorder |= beyond.windows(2).any(|w| w[0].0 != w[1].0 && w[1].1 < w[0].1);

            let (mut threes, mut fours) = (0, 0);
            for f in &mine {
                match mesh.faces[(f & !INWARD) as usize].len() {
                    3 => threes += 1,
                    4 => fours += 1,
                    _ => {}
                }
            }
            let shape = [(0, 6, 8), (2, 3, 6), (2, 4, 7), (4, 1, 5), (2, 2, 5), (4, 0, 4)]
                .iter()
                .position(|x| (x.0, x.1) == (threes, fours) && threes + fours == mine.len())
                .filter(|i| {
                    points.clear();
                    points.extend(mine.iter().flat_map(|f| mesh.faces[(f & !INWARD) as usize].iter().copied()));
                    points.sort_unstable();
                    points.dedup();
                    points.len() == [8, 6, 7, 5, 5, 4][*i]
                });
            match shape {
                Some(i) => s.shapes[i] += 1,
                None => *s.others.entry(mine.len()).or_default() += 1,
            }
        }
        s
    }) {
        sum.join(part);
    }
    (centre, sum)
}

/// What the faces add up to.
struct Sides {
    area: [f64; 2],
    least: f64,
    sum: f64,
    counted: usize,
    slanted: usize,
    reversed: usize,
    pyramids: usize,
    skewness: f64,
    skewed: usize,
}

fn sides(mesh: &Mesh, face: &[(V3, V3)], centre: &[V3], pairs: &[Pair], limits: &Limits) -> Sides {
    let inner = mesh.n_internal();
    // Beyond a periodic face: the cell on the other side, as seen from here, and whether this side counts
    let mut across: BTreeMap<usize, (usize, usize, &Place, bool)> = BTreeMap::new();
    for p in pairs {
        let (a, b) = (&mesh.patches[p.one], &mesh.patches[p.two]);
        across.insert(a.start, (a.size, b.start, &p.place, true));
        across.insert(b.start, (b.size, a.start, &p.place, false));
    }
    let steep = limits.non_orthogonality.to_radians().cos();
    let start = || Sides {
        area: [f64::MAX, f64::MIN],
        least: f64::MAX,
        sum: 0.0,
        counted: 0,
        slanted: 0,
        reversed: 0,
        pyramids: 0,
        skewness: 0.0,
        skewed: 0,
    };
    let mut all = start();
    for s in cores::pieces(mesh.faces.len(), |range| {
        let mut s = start();
        for i in range {
            let (x, a) = face[i];
            let size = norm(a);
            s.area = [s.area[0].min(size), s.area[1].max(size)];
            let o = centre[mesh.owner[i] as usize];
            let (other, counts) = if i < inner {
                (Some(centre[mesh.neighbour[i] as usize]), true)
            } else {
                match across.range(..=i).next_back() {
                    Some((from, (n, there, place, first))) if i < from + n => {
                        let c = centre[mesh.owner[there + i - from] as usize];
                        (Some(if *first { place.back(c) } else { place.there(c) }), *first)
                    }
                    _ => (None, true),
                }
            };
            let apart = i < inner && !limits.regions.is_empty() && {
                let region = |c: u32| limits.regions[c as usize];
                region(mesh.owner[i]) != region(mesh.neighbour[i])
            };
            let to = sub(x, o);
            s.pyramids += (dot(a, to) / 3.0 < -f64::EPSILON) as usize;
            if i < inner {
                s.pyramids += (dot(a, sub(other.unwrap(), x)) / 3.0 < -f64::EPSILON) as usize;
            }
            let (d, share) = match other.filter(|_| !apart) {
                Some(c) => {
                    let d = sub(c, o);
                    let straight = dot(d, a) / (norm(d) * size + TINY);
                    if straight < steep {
                        if straight > f64::EPSILON {
                            s.slanted += 1;
                        } else {
                            s.reversed += 1;
                        }
                    }
                    if counts {
                        s.least = s.least.min(straight);
                        s.sum += straight;
                        s.counted += 1;
                    }
                    (d, 0.2)
                }
                None => {
                    let n = mul(a, 1.0 / (size + TINY));
                    (mul(n, dot(n, to)), 0.4)
                }
            };
            // From the middle of the face to where the line between the centres crosses it, over the face's size
            let skewness = |to: V3, d: V3| {
                let off = sub(to, mul(d, dot(a, to) / (dot(a, d) + TINY)));
                let far = norm(off);
                let way = mul(off, 1.0 / (far + TINY));
                let reach = mesh.faces[i]
                    .iter()
                    .map(|p| dot(way, sub(mesh.points[*p as usize], x)).abs())
                    .fold(share * norm(d) + TINY, f64::max);
                far / reach
            };
            let mut skew = skewness(to, d);
            if apart {
                let to = sub(x, other.unwrap());
                skew = skew.max(skewness(to, mul(a, dot(a, to) / (size * size + TINY))));
            }
            s.skewness = s.skewness.max(skew);
            s.skewed += (counts && skew > limits.skewness) as usize;
        }
        s
    }) {
        all.area = [all.area[0].min(s.area[0]), all.area[1].max(s.area[1])];
        all.least = all.least.min(s.least);
        all.sum += s.sum;
        all.counted += s.counted;
        all.slanted += s.slanted;
        all.reversed += s.reversed;
        all.pyramids += s.pyramids;
        all.skewness = all.skewness.max(s.skewness);
        all.skewed += s.skewed;
    }
    all
}

/// The points of a patch, and how its faces hang together.
fn patch_shape(mesh: &Mesh, p: &Patch) -> (usize, &'static str) {
    let corners = &mesh.faces.offset[p.start..=p.start + p.size];
    let points: usize = cores::gather(
        p.size,
        |r, give| r.flat_map(|f| &mesh.faces[p.start + f]).for_each(|a| give(*a, *a)),
        |all| all.chunk_by(|x, y| x == y).count(),
    )
    .into_iter()
    .sum();
    // Every edge with the corners at its ends, numbered through the patch. For each two that meet: the corners that are one
    let found = cores::gather(
        p.size,
        |r, give| {
            for f in r {
                let first = (corners[f] - corners[0]) as u32;
                let f = &mesh.faces[p.start + f];
                for (i, a) in f.iter().enumerate() {
                    let j = (i + 1) % f.len();
                    let (x, y) = ((*a, first + i as u32), (f[j], first + j as u32));
                    let (x, y) = if x.0 < y.0 { (x, y) } else { (y, x) };
                    give(x.0, (x.0, y.0, x.1, y.1));
                }
            }
        },
        |edges| {
            let (mut open, mut shared, mut a, mut b) = (false, false, vec![], vec![]);
            for same in edges.chunk_by(|x, y| (x.0, x.1) == (y.0, y.1)) {
                match same {
                    [_] => open = true,
                    [x, y] => {
                        a.extend([x.2, x.3]);
                        b.extend([y.2, y.3]);
                    }
                    _ => shared = true,
                }
            }
            (open, shared, a, b)
        },
    );
    let fans = || {
        let joins: Vec<(&[u32], &[u32])> = found.iter().map(|f| (&f.2[..], &f.3[..])).collect();
        parts(corners[p.size] - corners[0], &joins)
    };
    let said = if found.iter().any(|f| f.1) {
        "multiply connected (shared edge)"
    } else if p.size == 0 {
        "ok (empty)"
    } else if found.iter().any(|f| f.0) {
        "ok (non-closed singly connected)"
    } else if fans() > points {
        // Somewhere two fans of faces meet in nothing but a point
        "multiply connected (shared point)"
    } else {
        "ok (closed singly connected)"
    };
    (points, said)
}

struct Wedge {
    patch: usize,
    normal: V3,
    plane: V3,
    cos: f64,
    axis: V3,
}

fn wedges(mesh: &Mesh, face: &[(V3, V3)]) -> Result<Vec<Wedge>> {
    let mut out = vec![];
    for (i, p) in mesh.patches.iter().enumerate().filter(|(_, p)| p.kind == "wedge" && p.size > 0) {
        let normal = mean(face[p.start..p.start + p.size].iter().map(|f| unit(f.1)));
        let plane = unit(normal.map(|x| x.signum() * (x.abs().max(0.5) - 0.5)));
        let axis = cross(plane, normal);
        if (plane[0] + plane[1] + plane[2]).abs() < 1.0 - f64::EPSILON || norm(axis) < f64::EPSILON {
            return Err(format!("The wedge {} has to lie at a small angle to a coordinate plane", p.name));
        }
        out.push(Wedge { patch: i, normal, plane, cos: dot(plane, normal), axis: unit(axis) });
    }
    Ok(out)
}

/// Whether wedges come in pairs and are flat.
fn wedges_fit(mesh: &Mesh, all: &[Wedge], say: &mut dyn FnMut(String)) -> bool {
    for w in all {
        let p = &mesh.patches[w.patch];
        say(format!("    Wedge {} with angle {} degrees", p.name, short(w.cos.min(1.0).acos().to_degrees())));
        let opposite = all.iter().any(|o| {
            o.patch != w.patch
                && mesh.patches[o.patch].size == p.size
                && dot(o.axis, w.axis).abs() >= 1.0 - 1e-3
                && (dot(w.plane, o.normal) - w.cos).abs() >= 1e-3
        });
        if !opposite {
            say(format!(" ***Cannot find opposite wedge for wedge {}", p.name));
            return false;
        }
        let first = mesh.points[mesh.faces[p.start][0] as usize];
        for q in (p.start..p.start + p.size).flat_map(|f| &mesh.faces[f]) {
            let at = mesh.points[*q as usize];
            let d = dot(sub(at, first), w.normal).abs();
            if d > FLAT {
                say(format!(
                    " ***Wedge patch {} not planar. Point {} is not in patch plane by {} metre.",
                    p.name,
                    point(at),
                    short(d)
                ));
                return false;
            }
        }
    }
    true
}

/// Edges at an angle to the plane of a mesh in two dimensions, other than those on its wedges.
fn askew(mesh: &Mesh, flow: [bool; 3], wedges: &[Wedge]) -> usize {
    let on: Vec<_> = wedges.iter().map(|w| &mesh.patches[w.patch]).map(|p| p.start..p.start + p.size).collect();
    // The edges on wedges as (.., false), so that they come before the same edge at an angle
    cores::gather(
        mesh.faces.len(),
        |range, give| {
            for i in range {
                let f = &mesh.faces[i];
                let on = on.iter().any(|w| w.contains(&i));
                for (i, a) in f.iter().enumerate() {
                    let b = f[(i + 1) % f.len()];
                    if on {
                        give(b.min(*a), (b.min(*a), b.max(*a), false));
                        continue;
                    }
                    let d = sub(mesh.points[b as usize], mesh.points[*a as usize]);
                    let l = norm(d);
                    if *a < b && l > TINY {
                        let along = |k: &usize| (d[*k] / l).abs() > 1e-6;
                        let across = (0..3).filter(|k| !flow[*k]).filter(along).count();
                        if across > 1 || across == 1 && (0..3).filter(|k| flow[*k]).any(|k| along(&k)) {
                            give(*a, (*a, b, true));
                        }
                    }
                }
            }
        },
        |edges| edges.chunk_by(|x, y| (x.0, x.1) == (y.0, y.1)).filter(|same| same[0].2).count(),
    )
    .into_iter()
    .sum()
}

/// Whether the points of periodic faces lie on each other: the faces that do not, and how far off the others are.
fn points_meet(mesh: &Mesh, face: &[(V3, V3)], pairs: &[Pair]) -> (usize, f64) {
    let (mut wrong, mut off, mut n) = (0, 0.0, 0);
    for p in pairs {
        let (a, b) = (&mesh.patches[p.one], &mesh.patches[p.two]);
        for i in 0..a.size {
            let (f, g) = (&mesh.faces[a.start + i], &mesh.faces[b.start + i]);
            let middle = face[a.start + i].0;
            let at = |p: u32| mesh.points[p as usize];
            let near = f.iter().map(|q| dist(at(*q), middle)).fold(f64::EPSILON, f64::max);
            // The two go round in opposite directions, from the same point
            let fits = f.len() == g.len()
                && (0..f.len()).all(|j| {
                    let d = dist(at(f[(f.len() - j) % f.len()]), p.place.back(at(g[j])));
                    if d <= near {
                        off += d;
                        n += 1;
                    }
                    d <= near
                });
            wrong += !fits as usize;
        }
    }
    (wrong, off / f64::max(n as f64, 1.0))
}

/// Look the mesh over, saying what is found a line at a time. Gives the number of checks that failed.
pub fn check(mesh: &Mesh, limits: &Limits, say: &mut dyn FnMut(String)) -> Result<usize> {
    let mut failed = 0;
    let (nf, inner, np) = (mesh.faces.len(), mesh.n_internal(), mesh.points.len());
    if nf >= INWARD as usize {
        return Err("The mesh has more faces than can be checked".into());
    }
    let highest = |v: &[u32]| cores::pieces(v.len(), |r| v[r].iter().max().map_or(0, |m| *m as usize + 1)).into_iter().max();
    let n = highest(&mesh.owner).max(highest(&mesh.neighbour)).unwrap_or(0);
    if n == 0 || np == 0 {
        return Err("The mesh has no cells".into());
    }
    let pairs = periodic(mesh)?;
    cores::lap("numbering");
    let face = cores::list(nf, |i| face_geometry(&mesh.points, &mesh.faces[i]));

    cores::lap("faces");

    if !limits.regions.is_empty() && limits.regions.len() != n {
        return Err(format!("The mesh has {n} cells, and the region of {} is known", limits.regions.len()));
    }
    // The directions the flow is solved in, and those the mesh is resolved in
    let wedge = wedges(mesh, &face)?;
    let mut flat = [0.0; 3];
    for p in mesh.patches.iter().filter(|p| p.kind == "empty") {
        flat = face[p.start..p.start + p.size].iter().fold(flat, |s, f| add(s, f.1.map(f64::abs)));
    }
    let solved = unit(flat).map(|x| x <= 1e-6);
    let round = unit(wedge.iter().fold([0.0; 3], |s, w| add(s, w.plane.map(f64::abs))));
    let flow = if wedge.is_empty() { solved } else { round.map(|x| x <= 1e-6) };

    // The shapes of the patches meanwhile: each is one long sort
    let (shapes, (centre, found)) = std::thread::scope(|scope| {
        let all: Vec<_> = mesh.patches.iter().map(|p| scope.spawn(move || patch_shape(mesh, p))).collect();
        let found = cells(mesh, n, &face, flow);
        (all.into_iter().map(|h| h.join().expect("a thread stopped")).collect::<Vec<_>>(), found)
    });
    cores::lap("cells and patches");

    // Points: 1 for one on a face, 2 for one on the boundary
    let marks: Vec<AtomicU8> = (0..np).map(|_| AtomicU8::new(0)).collect();
    for (from, mark) in [(0, 1), (inner, 2)] {
        cores::pieces(nf - from, |r| {
            for p in r.flat_map(|i| &mesh.faces[from + i]) {
                marks[*p as usize].fetch_or(mark, Relaxed);
            }
        });
    }
    cores::lap("points used");
    let count = |what: u8| marks.iter().filter(|m| m.load(Relaxed) == what).count();
    let unused = count(0);
    let inside = np - marks.iter().filter(|m| m.load(Relaxed) & 2 != 0).count();
    let sorted = !marks[inside..].iter().any(|m| m.load(Relaxed) == 1);

    say("Mesh stats".into());
    say(format!("    points:           {np}"));
    if sorted {
        say(format!("    internal points:  {inside}"));
    }
    say(format!("    faces:            {nf}"));
    say(format!("    internal faces:   {inner}"));
    say(format!("    cells:            {n}"));
    say(format!("    faces per cell:   {}", short((nf + inner) as f64 / n as f64)));
    say(format!("    boundary patches: {}", mesh.patches.len()));
    say(format!("    face zones:       {}", mesh.face_zones.len()));
    say(format!("    cell zones:       {}\n", mesh.cell_zones.len()));
    say("Overall number of cells of each type:".into());
    for (name, k) in ["hexahedra:", "prisms:", "wedges:", "pyramids:", "tet wedges:", "tetrahedra:"].iter().zip(found.shapes) {
        say(format!("    {name:<14} {k}"));
    }
    say(format!("    {:<14} {}", "polyhedra:", found.others.values().sum::<usize>()));
    if !found.others.is_empty() {
        say("    Breakdown of polyhedra by number of faces:\n        faces   number of cells".into());
        for (faces, k) in &found.others {
            say(format!("{faces:>13}   {k}"));
        }
    }

    say("\nChecking topology...".into());
    let mut test = |fine: bool, good: String, bad: String, say: &mut dyn FnMut(String)| {
        failed += !fine as usize;
        if fine {
            say(format!("    {good}"));
        } else if !bad.is_empty() {
            say(format!(" ***{bad}"));
        }
    };
    let mut names: Vec<&str> = mesh.patches.iter().map(|p| p.name.as_str()).collect();
    names.sort_unstable();
    let twice = names.windows(2).find(|w| w[0] == w[1]);
    let mut next = inner;
    let follow = mesh.patches.iter().all(|p| {
        let fits = p.start == next;
        next += p.size;
        fits
    });
    test(
        twice.is_none() && follow && next == nf,
        "Boundary definition OK.".into(),
        match twice {
            Some(w) => format!("Boundary definition is in error: two patches are called {}.", w[0]),
            None => "Boundary definition is in error: the patches do not follow each other over the outer faces.".into(),
        },
        say,
    );
    let empty: usize = mesh.patches.iter().filter(|p| p.kind == "empty").map(|p| p.size).sum();
    if empty % n != 0 {
        say(" ***Total number of faces on empty patches is not divisible by the number of cells in the mesh. Hence this mesh is not 1D or 2D.".into());
    }
    test(
        found.illegal == 0,
        "Cell to face addressing OK.".into(),
        format!("Illegal cells (less than 4 faces or out of range faces) found,  number of cells: {}", found.illegal),
        say,
    );
    test(
        unused == 0,
        "Point usage OK.".into(),
        format!("Unused points found in the mesh, number unused by faces: {unused} number unused by cells: {unused}"),
        say,
    );
    if found.several > 0 {
        say(format!("  <<Found {} neighbouring cells with multiple in between faces.", found.several));
    }
    let ordered = !found.disorder
        && cores::pieces(inner, |mut r| r.all(|i| mesh.owner[i] < mesh.neighbour[i])).into_iter().all(|x| x);
    test(ordered, "Upper triangular ordering OK.".into(), "Faces not in upper triangular order.".into(), say);
    let repeats: usize = cores::pieces(nf, |r| {
        r.map(|i| &mesh.faces[i]).map(|f| (1..f.len()).filter(|k| f[..*k].contains(&f[*k])).count()).sum::<usize>()
    })
    .into_iter()
    .sum();
    test(
        repeats == 0,
        "Face vertices OK.".into(),
        format!("Faces with invalid vertex labels found,  number of faces: {repeats}"),
        say,
    );
    cores::lap("order and corners");
    let mut joins: Vec<(&[u32], &[u32])> = vec![(&mesh.neighbour, &mesh.owner[..inner])];
    for p in &pairs {
        let cells = |i: usize| &mesh.owner[mesh.patches[i].start..mesh.patches[i].start + mesh.patches[i].size];
        joins.push((cells(p.one), cells(p.two)));
    }
    let regions = parts(n, &joins);
    cores::lap("regions");
    if regions <= 1 {
        say(format!("    Number of regions: {regions} (OK)."));
    } else {
        say(format!("   *Number of regions: {regions}"));
        say("    The mesh has multiple regions which are not connected by any face.".into());
    }

    say("\nChecking patch topology for multiply connected surfaces...".into());
    say(format!("    {:<20}{:<9}{:<9}Surface topology", "Patch", "Faces", "Points"));
    for (p, (points, shape)) in mesh.patches.iter().zip(shapes) {
        say(format!("    {:<19} {:<8} {:<8} {shape}", p.name, p.size, points));
    }

    say("\nChecking geometry...".into());
    let (mut low, mut high, mut lost) = ([f64::MAX; 3], [f64::MIN; 3], 0);
    for (l, h, bad) in cores::pieces(np, |r| {
        mesh.points[r].iter().fold(([f64::MAX; 3], [f64::MIN; 3], 0usize), |(l, h, bad), p| {
            let least = |k: usize| l[k].min(p[k]);
            let most = |k: usize| h[k].max(p[k]);
            let wrong = p.iter().any(|x| !x.is_finite()) as usize;
            ([least(0), least(1), least(2)], [most(0), most(1), most(2)], bad + wrong)
        })
    }) {
        for k in 0..3 {
            low[k] = low[k].min(l[k]);
            high[k] = high[k].max(h[k]);
        }
        lost += bad;
    }
    say(format!("    Overall domain bounding box {} {}", point(low), point(high)));
    if lost > 0 {
        failed_line(&mut test, format!("Points whose coordinates are not numbers: {lost}"), say);
    }
    let directions = |d: [bool; 3]| (d.iter().filter(|x| **x).count(), d.map(|x| (x as u8).to_string()).join(" "));
    let ((k, which), (m, those)) = (directions(flow), directions(solved));
    say(format!("    Mesh has {k} geometric (non-empty/wedge) directions ({which})"));
    say(format!("    Mesh has {m} solution (non-empty) directions ({those})"));
    if k < 3 {
        let fits = flow == solved || wedges_fit(mesh, &wedge, say);
        if fits {
            let wrong = askew(mesh, flow, &wedge);
            test(
                wrong == 0,
                "All edges aligned with or perpendicular to non-empty directions.".into(),
                format!("Number of edges not aligned with or perpendicular to non-empty directions: {wrong}"),
                say,
            );
        } else {
            // What is wrong has been said
            failed_line(&mut test, String::new(), say);
        }
    }
    let (sum, size) = face[inner..].iter().fold(([0.0; 3], 0.0), |(s, m), f| (add(s, f.1), m + norm(f.1)));
    let open = mul(sum, 1.0 / (size + NONE));
    // checkMesh 14 means to say this too, but hands its limit over in the wrong place and never does. A hole here also
    // leaves a cell open, which counts below
    say(if open.iter().all(|x| x.abs() <= 1e-6) {
        format!("    Boundary openness {} OK.", point(open))
    } else {
        format!("   *Boundary openness {} possible hole in boundary description.", point(open))
    });
    if found.open > 0 {
        let bad = format!("Open cells found, max cell openness: {}, number of open cells {}", short(found.openness), found.open);
        failed_line(&mut test, bad, say);
    } else {
        if found.long == 0 {
            say(format!("    Max cell openness = {} OK.", short(found.openness)));
        }
        test(
            found.long == 0,
            format!("Max aspect ratio = {} OK.", short(found.aspect)),
            format!("High aspect ratio cells found, Max aspect ratio: {}, number of cells {}", short(found.aspect), found.long),
            say,
        );
    }
    cores::lap("bounds and closedness");
    let s = sides(mesh, &face, &centre, &pairs, limits);
    cores::lap("angles and skewness");
    let (least, most) = (short(s.area[0]), short(s.area[1]));
    test(
        s.area[0] >= NONE,
        format!("Minimum face area = {least}. Maximum face area = {most}.  Face area magnitudes OK."),
        format!("Zero or negative face area detected.  Minimum area: {least}"),
        say,
    );
    let v = found.volume.map(short);
    test(
        found.inside_out == 0,
        format!("Min volume = {}. Max volume = {}.  Total volume = {}.  Cell volumes OK.", v[0], v[1], v[2]),
        format!(
            "Zero or negative cell volume detected.  Minimum negative volume: {}, Number of negative volume cells: {}",
            v[0], found.inside_out
        ),
        say,
    );
    if s.counted > 0 {
        let angle = |x: f64| short(x.clamp(-1.0, 1.0).acos().to_degrees());
        say(format!("    Mesh non-orthogonality Max: {} average: {}", angle(s.least), angle(s.sum / s.counted as f64)));
    }
    if s.slanted > 0 {
        let limit = short(limits.non_orthogonality);
        say(format!("   *Number of severely non-orthogonal (> {limit} degrees) faces: {}.", s.slanted));
    }
    test(
        s.reversed == 0,
        "Non-orthogonality check OK.".into(),
        format!("Number of non-orthogonality errors: {}.", s.reversed),
        say,
    );
    test(
        s.pyramids == 0,
        "Face pyramids OK.".into(),
        format!("Error in face pyramids: {} faces are incorrectly oriented.", s.pyramids),
        say,
    );
    test(
        s.skewed == 0,
        format!("Max skewness = {} OK.", short(s.skewness)),
        format!(
            "Max skewness = {}, {} highly skew faces detected which may impair the quality of the results",
            short(s.skewness),
            s.skewed
        ),
        say,
    );
    let (wrong, off) = points_meet(mesh, &face, &pairs);
    test(
        wrong == 0,
        format!("Coupled point location match (average {}) OK.", short(off)),
        format!(
            "Error in coupled point location: {wrong} faces have their 0th or consecutive vertex not opposite their coupled \
             equivalent. Average mismatch {}.",
            short(off)
        ),
        say,
    );
    cores::lap("periodic points");
    if !limits.checkmesh_only {
        failed += crate::solver::judge(mesh, say);
        cores::lap("what solvers ask for");
    }
    say(if failed == 0 { "\nMesh OK.\n".into() } else { format!("\nFailed {failed} mesh checks.\n") });
    Ok(failed)
}

fn failed_line(
    test: &mut impl FnMut(bool, String, String, &mut dyn FnMut(String)),
    what: String,
    say: &mut dyn FnMut(String),
) {
    test(false, String::new(), what, say);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::block;

    fn said(mesh: &Mesh) -> (usize, String) {
        let mut text = String::new();
        let limits = Limits { non_orthogonality: 70.0, skewness: 4.0, regions: vec![], checkmesh_only: false };
        let failed = check(mesh, &limits, &mut |line| text += &(line + "\n")).unwrap();
        (failed, text)
    }

    #[test]
    fn numbers_as_streams_write_them() {
        for (x, s) in [(0.0, "0"), (1.0, "1"), (0.1127571, "0.112757"), (1e-5, "1e-05"), (123456.7, "123457"), (1234567.0, "1.23457e+06"), (-2.5e-19, "-2.5e-19"), (0.99999999, "1")] {
            assert_eq!(short(x), s);
        }
    }

    #[test]
    fn a_box_is_sound() {
        // Enough cells for several pieces
        let (failed, text) = said(&block(36));
        assert_eq!(failed, 0, "{text}");
        for line in ["hexahedra:     46656", "Number of regions: 1 (OK).", "Total volume = 1.", "Max skewness = ", "Mesh OK."] {
            assert!(text.contains(line), "{line} is missing in\n{text}");
        }
    }

    #[test]
    fn the_same_on_any_number_of_cores() {
        let mut m = block(36);
        for (i, p) in m.points.iter_mut().enumerate() {
            p[i % 3] += 0.003 * (i as f64).sin();
        }
        let all = said(&m);
        cores::set(1);
        let one = said(&m);
        cores::set(0);
        assert_eq!(all, one);
    }

    #[test]
    fn two_boxes_are_two_regions() {
        let mut m = block(3);
        let other = block(3);
        let (points, cells) = (m.points.len() as u32, m.n_cells() as u32);
        // Inner faces of both first, then the outer ones
        let mut joined = Mesh { patches: vec![], faces: Faces::new(), ..m.clone() };
        joined.points.extend(other.points.iter().map(|p| add(*p, [5.0, 0.0, 0.0])));
        joined.owner.clear();
        joined.neighbour = [m.neighbour.clone(), other.neighbour.iter().map(|c| c + cells).collect()].concat();
        let inner = m.n_internal();
        for range in [0..inner, inner..m.faces.len()] {
            for (from, k, c) in [(&m, 0, 0), (&other, points, cells)] {
                for f in range.clone() {
                    joined.faces.push(&from.faces[f].iter().map(|p| p + k).collect::<Vec<_>>());
                    joined.owner.push(from.owner[f] + c);
                }
            }
        }
        joined.patches = vec![Patch { size: 2 * (m.faces.len() - inner), start: 2 * inner, ..m.patches.remove(0) }];
        let (failed, text) = said(&joined);
        assert_eq!(failed, 0, "{text}");
        assert!(text.contains("*Number of regions: 2"), "{text}");
    }

    #[test]
    fn faults_are_found() {
        let fresh = || block(3);
        let mut m = fresh();
        m.points.push([0.5; 3]);
        assert!(said(&m).1.contains("***Unused points found in the mesh, number unused by faces: 1 "));

        let mut m = fresh();
        m.owner.swap(0, 1);
        m.neighbour.swap(0, 1);
        assert!(said(&m).1.contains("***"), "faces of other cells");

        // A corner pushed right through its cell
        let mut m = fresh();
        m.points[0] = [0.9; 3];
        let (failed, text) = said(&m);
        assert!(failed >= 2 && text.contains("Error in face pyramids"), "{text}");

        let mut m = fresh();
        m.points[0] = [f64::NAN; 3];
        assert!(said(&m).1.contains("not numbers: 1"));

        let mut m = fresh();
        m.patches[1].name = m.patches[0].name.clone();
        assert!(said(&m).1.contains("***Boundary definition is in error"));
    }

    #[test]
    fn a_periodic_box() {
        let mut m = block(4);
        crate::periodic::pair(&mut m, 0, 1).unwrap();
        let (failed, text) = said(&m);
        assert_eq!(failed, 0, "{text}");
        assert!(text.contains("Mesh non-orthogonality Max: 0 "), "{text}");
        assert!(text.contains("Coupled point location match"), "{text}");
    }

    #[test]
    fn faces_between_regions_are_walls() {
        // The middle layer of points pushed along, so that lines between cell centres lean there
        let mut m = block(4);
        for p in m.points.iter_mut().filter(|p| p[2] > 0.6) {
            p[0] += 0.8;
        }
        let regions: Vec<u32> = m.geometry().cell_centre.iter().map(|c| (c[2] > 0.5) as u32).collect();
        let look = |regions: Vec<u32>| {
            let mut text = String::new();
            let limits = Limits { non_orthogonality: 30.0, skewness: 4.0, regions, checkmesh_only: false };
            check(&m, &limits, &mut |line| text += &(line + "\n")).unwrap();
            let at = text.find("severely non-orthogonal (> 30 degrees) faces: ").unwrap() + 46;
            text[at..].split('.').next().unwrap().parse::<usize>().unwrap()
        };
        assert_eq!(look(vec![0; 64]) - look(regions), 16);
    }

    #[test]
    fn a_mesh_that_moves() {
        // Whether a zone's faces are turned is written in words, or once for all; later times have points alone
        let mut m = block(4);
        m.face_zones.insert("inside".into(), (0..12).map(|f| (f, true)).collect());
        let case = std::env::temp_dir().join(format!("stokesmesh-moves-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&case);
        m.write(&case).unwrap();
        let zones = case.join("constant/polyMesh/faceZones");
        let text = std::fs::read_to_string(&zones).unwrap();
        let from = text.find("List<bool>").unwrap() + 10;
        let to = from + text[from..].find(';').unwrap();
        std::fs::write(&zones, format!("{} 12\n(\n{}){}", &text[..from], "true\n".repeat(12), &text[to..])).unwrap();
        assert_eq!(Mesh::read(&case).unwrap().face_zones, m.face_zones);
        std::fs::write(&zones, format!("{} 12{{true}}{}", &text[..from], &text[to..])).unwrap();
        for t in ["2", "10"] {
            std::fs::create_dir_all(case.join(t).join("polyMesh")).unwrap();
            let points = std::fs::read_to_string(case.join("constant/polyMesh/points")).unwrap();
            let moved = points.replacen("(0 0 0)", &format!("(0 0 -{t})"), 1);
            std::fs::write(case.join(t).join("polyMesh/points"), moved).unwrap();
        }
        let read = Mesh::read(&case).unwrap();
        std::fs::remove_dir_all(&case).unwrap();
        assert!(read.points.contains(&[0.0, 0.0, -10.0]), "the points of the last time");
        assert_eq!(read.face_zones, m.face_zones);
        assert_eq!(read.faces.len(), m.faces.len());
    }
}
