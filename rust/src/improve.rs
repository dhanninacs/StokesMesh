//! Making a finished mesh better by moving points, only where it is bad.

use crate::build::*;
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
        let middle = mean(faces.iter().map(|x| x.0));
        let (mut v, mut m) = (0.0, [0.0; 3]);
        for (c, a) in faces {
            let p = dot(a, sub(c, middle)) / 3.0;
            v += p;
            m = add(m, mul(add(mul(c, 0.75), mul(middle, 0.25)), p));
        }
        (if v.abs() > 1e-300 { mul(m, 1.0 / v) } else { middle }, v)
    }

    /// How far a face is over the limits. Zero is good.
    fn fault(&self, f: usize) -> f64 {
        let points = &self.mesh.faces[f];
        let (c, a) = face_geometry(&self.points, points);
        let size = norm(a).max(1e-300);
        let n = mul(a, 1.0 / size);
        let o = self.mesh.owner[f] as usize;
        let from = sub(c, self.centre[o]);
        let mut sum = 0.0;
        let mut over = |value: f64, limit: f64| sum += (value / limit - 1.0).max(0.0).powi(2);

        let mut pyramid = |cell: usize, sign: f64, to: V3| {
            let part = sign * dot(a, to) / 3.0 / self.volume[cell].abs().max(1e-300);
            // One at the limit, rising as the pyramid shrinks and turns inside out
            over(2.0 - part / self.limits.pyramid, 1.0);
        };
        pyramid(o, 1.0, from);
        let d = if let Some(nb) = self.mesh.neighbour.get(f) {
            let nb = *nb as usize;
            pyramid(nb, -1.0, sub(c, self.centre[nb]));
            let d = sub(self.centre[nb], self.centre[o]);
            let angle = (dot(d, n) / norm(d).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees();
            // One where the angle reaches 90 degrees: a face close to it is worse than several just over the limit
            let limit = self.limits.non_orthogonality;
            over(1.0 + (angle - limit) / (90.0 - limit).max(5.0), 1.0);
            d
        } else {
            mul(n, dot(n, from))
        };
        let off = sub(from, mul(d, dot(a, from) / (dot(a, d) + 1e-300)));
        let to = unit(off);
        let inner = f < self.mesh.n_internal();
        let mut reach = if inner { 0.2 } else { 0.4 } * norm(d) + 1e-300;
        for p in points {
            reach = reach.max(dot(to, sub(self.points[*p as usize], c)).abs());
        }
        over(norm(off) / reach, self.limits.skewness);
        sum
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

    fn cost(&self, faces: &[u32]) -> f64 {
        faces.iter().map(|f| self.fault(*f as usize)).sum()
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
/// slide along it; those on edges, corners and between patches stay where they are.
pub fn improve(mesh: &Mesh, limits: Limits, passes: usize, hold_boundary: bool) -> Outcome {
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
        if hold_boundary || !smooth {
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
        let mut any = false;
        for p in points {
            let hold = holds.entry(p).or_insert_with(|| hold(p));
            if matches!(hold, Hold::Fixed) {
                continue;
            }
            let faces = w.faces_near(p);
            let mut cost = w.cost(&faces);
            if cost <= 0.0 {
                continue;
            }
            let start = w.points[p as usize];
            let reach = faces
                .iter()
                .flat_map(|f| mesh.faces[*f as usize].iter())
                .filter(|q| **q != p)
                .map(|q| dist(w.points[*q as usize], start))
                .fold(f64::MAX, f64::min);
            let mut step = 0.3 * reach / (1.0 + pass as f64 * 0.3);
            let mut here = start;
            while step > 1e-3 * reach {
                let mut best = (cost, here);
                for d in WAYS {
                    let mut q = add(here, mul(d, step));
                    if let Hold::Slides(triangles) = hold {
                        q = nearest_of(triangles, q);
                    }
                    w.points[p as usize] = q;
                    w.refresh(p);
                    let c = w.cost(&faces);
                    if c < best.0 * (1.0 - 1e-6) {
                        best = (c, q);
                    }
                }
                if best.0 < cost {
                    (cost, here) = best;
                } else {
                    step *= 0.5;
                }
            }
            w.points[p as usize] = here;
            w.refresh(p);
            if here != start {
                moved.insert(p);
                any = true;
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
