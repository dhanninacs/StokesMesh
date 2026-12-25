//! Cells cut along a plane, so that a thin plate, a porous face or a measuring plane lies exactly where it was drawn
//! and not on whichever cell faces are nearest.

use crate::build::{outward, reversed, Builder};
use crate::mesh::{face_geometry, Mesh, Result};
use crate::vec3::*;
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

/// A point this close to the cutting surface, as a share of its edges, is moved onto it instead of leaving a sliver.
const NEAR: f64 = 0.25;
/// Its shortest edge counts, but not below this share of the mean one: polyhedra have a few that are next to nothing.
const SHORT: f64 = 0.4;
/// Two points nearer to each other than this share of an edge are in the same place.
const SAME: f64 = 0.03;

/// What a mesh is cut along.
pub trait Level: Sync {
    /// How far a point is from it, below zero on the one side. `within` is a place just inside the mesh beside the
    /// point, for a surface that ends at the mesh's own boundary.
    fn height(&self, p: V3, within: V3) -> f64;
    /// The nearest point on it.
    fn onto(&self, p: V3) -> V3;
}

pub struct Plane {
    pub point: V3,
    pub normal: V3,
}

impl Level for Plane {
    fn height(&self, p: V3, _: V3) -> f64 {
        dot(sub(p, self.point), self.normal)
    }
    fn onto(&self, p: V3) -> V3 {
        sub(p, mul(self.normal, self.height(p, p)))
    }
}

pub struct Cut {
    pub mesh: Mesh,
    pub cells: usize,
    /// Cells it crosses that could not be cut in two.
    pub left: usize,
    /// For every cell of the new mesh, whether it lies below.
    pub below: Vec<bool>,
}

/// The directions a point on the boundary may not move in: the normals of the faces it is on, each once.
pub fn boundary_normals(mesh: &Mesh, wanted: impl Fn(u32) -> bool) -> HashMap<u32, Vec<V3>> {
    let mut out: HashMap<u32, Vec<V3>> = HashMap::new();
    for f in mesh.n_internal()..mesh.faces.len() {
        let f = &mesh.faces[f];
        if !f.iter().any(|p| wanted(*p)) {
            continue;
        }
        let n = unit(face_geometry(&mesh.points, f).1);
        for p in f {
            let known = out.entry(*p).or_default();
            if !known.iter().any(|k| dot(*k, n).abs() > 0.9998) {
                known.push(n);
            }
        }
    }
    out
}

/// What is left of a step when it may not cross the given faces; nothing when three of them hold the point.
pub fn slide(step: V3, normals: &[V3]) -> V3 {
    match normals {
        [] => step,
        [n] => sub(step, mul(*n, dot(step, *n))),
        [a, b] => {
            let along = unit(cross(*a, *b));
            mul(along, dot(step, along))
        }
        _ => [0.0; 3],
    }
}

/// The places on the surface that have a point. Everything outside a corner has that corner as its nearest place, so
/// without this two points could end up in one place and the cell between them with no size.
struct Places {
    size: f64,
    held: HashMap<[i64; 3], Vec<V3>>,
}

impl Places {
    /// `edge` is the longest edge that will ask.
    fn new(edge: f64) -> Self {
        Places { size: (SAME * edge).max(1e-300), held: HashMap::new() }
    }
    fn cell(&self, p: V3) -> [i64; 3] {
        p.map(|x| (x / self.size).floor() as i64)
    }
    fn add(&mut self, p: V3) {
        self.held.entry(self.cell(p)).or_default().push(p);
    }
    fn free(&self, p: V3, edge: f64) -> bool {
        let k = self.cell(p);
        !(-1..=1).any(|i| {
            (-1..=1).any(|j| {
                (-1..=1).any(|l| self.held.get(&[k[0] + i, k[1] + j, k[2] + l]).is_some_and(|v| v.iter().any(|q| dist(*q, p) < SAME * edge)))
            })
        })
    }
}

/// Which side every point is on, after moving those that are nearly on the surface onto it.
fn sides(mesh: &mut Mesh, cells: &[Vec<(u32, bool)>], crossed: &[usize], level: &dyn Level, heights: &mut [f64], fixed: &HashSet<u32>, places: &mut Places) -> Vec<i8> {
    let mut lengths: HashMap<u32, (f64, f64, f64)> = HashMap::new();
    for c in crossed {
        for (f, _) in &cells[*c] {
            let f = &mesh.faces[*f as usize];
            for (i, a) in f.iter().enumerate() {
                let b = f[(i + 1) % f.len()];
                let l = norm(sub(mesh.points[*a as usize], mesh.points[b as usize]));
                for p in [*a, b] {
                    let s = lengths.entry(p).or_insert((l, 0.0, 0.0));
                    *s = (s.0.min(l), s.1 + l, s.2 + 1.0);
                }
            }
        }
    }
    let normals = boundary_normals(mesh, |p| lengths.contains_key(&p));
    let mut order: Vec<(u32, f64)> = lengths.into_iter().map(|(p, (least, sum, n))| (p, least.max(SHORT * sum / n))).collect();
    order.sort_unstable_by_key(|x| x.0);
    let mut side: Vec<i8> = heights.iter().map(|h| if *h >= 0.0 { 1 } else { -1 }).collect();
    for (p, s) in &order {
        if heights[*p as usize].abs() < 1e-6 * s {
            places.add(mesh.points[*p as usize]);
        }
    }
    for (p, s) in order {
        let at = p as usize;
        // A point as good as on the surface counts as on it, whether or not it may move: a cut beside it leaves a cell
        // of no volume
        if heights[at].abs() < 0.01 * s && (fixed.contains(&p) || heights[at].abs() < 1e-6 * s) {
            side[at] = 0;
        } else if heights[at].abs() < NEAR * s && !fixed.contains(&p) {
            // A point on the boundary may only slide along it, so it takes a few steps to arrive
            let mut to = mesh.points[at];
            let held = normals.get(&p).map_or(&[][..], |n| n);
            for _ in 0..8 {
                to = add(to, slide(sub(level.onto(to), to), held));
            }
            // The mesh's boundary and the surface's own rim are the same only to the numbers they were written with
            let near = if held.is_empty() { 1e-6 } else { 1e-3 };
            if dist(to, level.onto(to)) < near * s && dist(to, mesh.points[at]) < 1.6 * NEAR * s && places.free(to, s) {
                places.add(to);
                mesh.points[at] = to;
                heights[at] = 0.0;
                side[at] = 0;
            }
        }
    }
    side
}

/// Cut the cells that the surface crosses and whose middle is where `within` says.
///
/// A cell can fail to come apart cleanly once its points have been moved: a face with three corners on the surface has no
/// single line across it. Its points then stay where they were, and the cut is made again.
pub fn cut(mesh: &Mesh, level: &dyn Level, within: impl Fn(V3) -> bool) -> Result<Cut> {
    let mut fixed: HashSet<u32> = HashSet::new();
    let mut height = heights(mesh, level);
    let (mut best, mut stuck, mut folds) = attempt(mesh, level, &height, &within, &fixed)?;
    // Cells round an edge of the surface come apart along it first. That numbers the points anew
    let mut opened = None;
    for _ in 0..8 {
        let Some(next) = open_folds(opened.as_ref().unwrap_or(mesh), &folds)? else { break };
        height = heights(&next, level);
        let (new, still, more) = attempt(&next, level, &height, &within, &fixed)?;
        opened = Some(next);
        (best, stuck, folds) = (new, still, more);
    }
    let mesh = opened.as_ref().unwrap_or(mesh);
    for _round in 0..6 {
        if stuck.is_empty() {
            break;
        }
        if std::env::var("STOKESMESH_DIAGNOSTICS").is_ok() {
            eprintln!("round {_round}: {} cells cut, {} left whole", best.cells, best.left);
        }
        fixed.extend(&stuck);
        let (new, still, _) = attempt(mesh, level, &height, &within, &fixed)?;
        if new.left < best.left {
            best = new;
        }
        stuck = still;
    }
    Ok(best)
}

/// The height of every point, on as many threads as there are.
fn heights(mesh: &Mesh, level: &dyn Level) -> Vec<f64> {
    let mut inward: HashMap<u32, V3> = HashMap::new();
    let centres = mesh.geometry().cell_centre;
    for f in mesh.n_internal()..mesh.faces.len() {
        for p in &mesh.faces[f] {
            inward.entry(*p).or_insert(centres[mesh.owner[f] as usize]);
        }
    }
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let share = mesh.points.len().div_ceil(threads).max(1);
    let mut out = vec![0.0; mesh.points.len()];
    std::thread::scope(|scope| {
        for (n, part) in out.chunks_mut(share).enumerate() {
            let inward = &inward;
            scope.spawn(move || {
                for (i, h) in part.iter_mut().enumerate() {
                    let p = mesh.points[n * share + i];
                    let within = inward.get(&((n * share + i) as u32)).map_or(p, |c| add(p, mul(sub(*c, p), 0.02)));
                    *h = level.height(p, within);
                }
            });
        }
    });
    out
}

/// The volume between a cell's middle and the side nearest to it: below zero when the cell is folded, which its whole
/// volume need not show.
pub fn flattest(mesh: &Mesh, cell: &[(u32, bool)]) -> f64 {
    let faces: Vec<(V3, V3)> = cell.iter().map(|(f, _)| face_geometry(&mesh.points, &mesh.faces[*f as usize])).collect();
    let centre = mean(faces.iter().map(|f| f.0));
    faces.iter().zip(cell).map(|((c, a), (_, out))| if *out { 1.0 } else { -1.0 } * dot(*a, sub(*c, centre))).fold(f64::MAX, f64::min)
}

/// The points that moved at cells whose flattest side came to nearly nothing.
fn crushed(old: &Mesh, new: &Mesh, cells: &[Vec<(u32, bool)>]) -> Vec<u32> {
    let moved = |p: u32| old.points[p as usize] != new.points[p as usize];
    let mut out = vec![];
    for cell in cells {
        let points = || cell.iter().flat_map(|(f, _)| mesh_face(new, *f)).filter(|p| moved(*p));
        if points().next().is_some() && flattest(new, cell) < 0.15 * flattest(old, cell) {
            out.extend(points());
        }
    }
    out
}

fn mesh_face(mesh: &Mesh, f: u32) -> impl Iterator<Item = u32> + '_ {
    mesh.faces[f as usize].iter().copied()
}

/// A cell with an edge of its own on an edge of the surface, and both its faces there on one side of it. The surface
/// leaves the edge two ways, so the cell has more than two parts.
struct Fold {
    cell: usize,
    /// The faces at the edge's two ends, the end each has, and its corners on the surface's other side.
    ends: [(u32, u32, Vec<u32>); 2],
}

/// Divide folded cells in two, from the edge through corners on the surface's other side. None when there are none.
fn open_folds(mesh: &Mesh, folds: &[Fold]) -> Result<Option<Mesh>> {
    let cells = mesh.cells();
    // A face has one line across it, whichever of its two cells asked first
    let mut line: HashMap<u32, (u32, u32)> = HashMap::new();
    let mut walls: HashMap<usize, Vec<u32>> = HashMap::new();
    for fold in folds {
        let mut near: HashMap<u32, Vec<u32>> = HashMap::new();
        for (f, _) in &cells[fold.cell] {
            let f = &mesh.faces[*f as usize];
            for (i, p) in f.iter().enumerate() {
                let q = f[(i + 1) % f.len()];
                near.entry(*p).or_default().push(q);
                near.entry(q).or_default().push(*p);
            }
        }
        let [(f, u, from), (g, v, to)] = &fold.ends;
        let other: HashSet<u32> = from.iter().chain(to).copied().collect();
        let may = |face: &u32, end: u32, p: u32| !near[&end].contains(&p) && line.get(face).map_or(true, |l| *l == (end, p));
        // The shortest way from one face to the other over corners there
        let mut came: BTreeMap<u32, u32> = from.iter().filter(|p| may(f, *u, **p)).map(|p| (*p, *p)).collect();
        let mut queue: VecDeque<u32> = came.keys().copied().collect();
        let mut last = None;
        while let Some(p) = queue.pop_front() {
            if to.contains(&p) && may(g, *v, p) {
                last = Some(p);
                break;
            }
            for q in near[&p].iter().filter(|q| other.contains(q)) {
                if !came.contains_key(q) {
                    came.insert(*q, p);
                    queue.push_back(*q);
                }
            }
        }
        let Some(last) = last else { continue };
        let mut wall = vec![*u, *v, last];
        let mut p = last;
        while came[&p] != p {
            p = came[&p];
            wall.push(p);
        }
        line.insert(*f, (*u, p));
        line.insert(*g, (*v, last));
        walls.insert(fold.cell, wall);
    }
    if walls.is_empty() {
        return Ok(None);
    }
    let split = |f: u32, loop_: &[u32]| -> Vec<Vec<u32>> {
        let Some((u, a)) = line.get(&f) else { return vec![loop_.to_vec()] };
        let n = loop_.len();
        let at = |p: &u32| loop_.iter().position(|q| q == p).unwrap();
        let walk = |i: usize, j: usize| (0..=(j + n - i) % n).map(|k| loop_[(i + k) % n]).collect::<Vec<u32>>();
        vec![walk(at(u), at(a)), walk(at(a), at(u))]
    };
    let mut b = Builder::from(mesh);
    for f in mesh.n_internal()..mesh.faces.len() {
        for piece in split(f as u32, &mesh.faces[f]) {
            b.boundary(&piece, mesh.patch_of(f));
        }
    }
    let mut new_cells: Vec<Vec<Vec<u32>>> = vec![];
    let mut added: Vec<(u32, Vec<Vec<u32>>)> = vec![];
    for (c, cell) in cells.iter().enumerate() {
        let faces: Vec<Vec<u32>> = cell.iter().zip(outward(mesh, cell)).flat_map(|((f, _), l)| split(*f, &l)).collect();
        let Some(wall) = walls.get(&c) else {
            new_cells.push(faces);
            continue;
        };
        let edges = |f: &[u32]| (0..f.len()).map(|i| (f[i], f[(i + 1) % f.len()])).collect::<Vec<_>>();
        let border: HashSet<(u32, u32)> = edges(wall).into_iter().flat_map(|(p, q)| [(p, q), (q, p)]).collect();
        let mut mine = vec![false; faces.len()];
        mine[0] = true;
        let mut todo = vec![0];
        while let Some(i) = todo.pop() {
            for (p, q) in edges(&faces[i]).into_iter().filter(|e| !border.contains(e)) {
                for j in 0..faces.len() {
                    if !mine[j] && edges(&faces[j]).contains(&(q, p)) {
                        mine[j] = true;
                        todo.push(j);
                    }
                }
            }
        }
        let (mut one, mut two): (Vec<_>, Vec<_>) = (vec![], vec![]);
        for (f, m) in faces.into_iter().zip(&mine) {
            if *m { &mut one } else { &mut two }.push(f);
        }
        if two.is_empty() {
            return Err("A cell round an edge did not come apart".into());
        }
        // Each edge of the wall is run along once each way in a closed half
        let runs = one.iter().any(|f| edges(f).contains(&(wall[0], wall[1])));
        one.push(if runs { reversed(wall) } else { wall.clone() });
        two.push(if runs { wall.clone() } else { reversed(wall) });
        new_cells.push(one);
        added.push((c as u32, two));
    }
    for (from, faces) in added {
        for zone in b.cell_zones.values_mut() {
            if zone.contains(&from) {
                zone.push(new_cells.len() as u32);
            }
        }
        new_cells.push(faces);
    }
    b.cells = new_cells;
    Ok(Some(b.finish()?))
}

/// Where a cell that cannot be cut in two folds round an edge of the surface.
fn fold_of(cell: usize, faces: &[(u32, Vec<u32>)], side: &[i8], points: usize) -> Option<Fold> {
    let mut ends: Vec<(u32, u32, Vec<u32>)> = vec![];
    for (f, loop_) in faces {
        let n = loop_.len();
        let sign = |i: usize| side[loop_[i % n] as usize];
        for i in 0..n {
            let (last, next) = (sign(i + n - 1), sign(i + 1));
            if sign(i) == 0 && last != 0 && last == next && (loop_[i] as usize) < points {
                let other: Vec<u32> = loop_.iter().copied().filter(|p| side[*p as usize] == -last).collect();
                if !other.is_empty() {
                    ends.push((*f, loop_[i], other));
                }
            }
        }
    }
    for i in 0..ends.len() {
        for j in i + 1..ends.len() {
            let (u, v) = (ends[i].1, ends[j].1);
            let joined = faces.iter().any(|(_, f)| (0..f.len()).any(|k| (f[k], f[(k + 1) % f.len()]) == (u, v)));
            if ends[i].0 != ends[j].0 && u != v && joined {
                return Some(Fold { cell, ends: [ends[i].clone(), ends[j].clone()] });
            }
        }
    }
    None
}

/// What one try gives: the cut, the points of the cells it left whole, and which of those are folded.
type Tried = (Cut, Vec<u32>, Vec<Fold>);

fn attempt(mesh: &Mesh, level: &dyn Level, heights: &[f64], within: &impl Fn(V3) -> bool, fixed: &HashSet<u32>) -> Result<Tried> {
    let mut mesh = mesh.clone();
    let unmoved = heights;
    let mut heights = heights.to_vec();
    let cells = mesh.cells();
    let middle = mesh.geometry().cell_centre;
    let crossed: Vec<usize> = (0..cells.len())
        .filter(|c| {
            let (mut above, mut below) = (false, false);
            for (f, _) in &cells[*c] {
                for p in &mesh.faces[*f as usize] {
                    above |= heights[*p as usize] > 0.0;
                    below |= heights[*p as usize] < 0.0;
                }
            }
            // The middle's foot on the surface, so that an edge of the cut does not depend on which side a cell leans to
            above && below && within(level.onto(middle[*c]))
        })
        .collect();
    let longest = crossed
        .iter()
        .flat_map(|c| &cells[*c])
        .map(|(f, _)| &mesh.faces[*f as usize])
        .flat_map(|f| (0..f.len()).map(|i| dist(mesh.points[f[i] as usize], mesh.points[f[(i + 1) % f.len()] as usize])))
        .fold(0.0, f64::max);
    let mut places = Places::new(longest);
    let whole = mesh.clone();
    let mut side = sides(&mut mesh, &cells, &crossed, level, &mut heights, fixed, &mut places);
    // A move that crushes a cell is not made, and everything is done again without it
    let crushed = crushed(&whole, &mesh, &cells);
    if !crushed.is_empty() {
        let mut fixed = fixed.clone();
        let before = fixed.len();
        fixed.extend(crushed);
        if fixed.len() > before {
            return attempt(&whole, level, &unmoved, within, &fixed);
        }
    }
    // A cell in a corner can have all its points on the surface: its middle says where it is
    let lower = |cell: &[(u32, bool)], side: &[i8], mesh: &Mesh| -> bool {
        let points = || cell.iter().flat_map(|(f, _)| mesh.faces[*f as usize].iter().copied());
        if points().all(|p| side[p as usize] == 0) {
            let middle = mean(points().map(|p| mesh.points[p as usize]));
            return level.height(middle, middle) < 0.0;
        }
        points().map(|p| side[p as usize] as i32).sum::<i32>() < 0
    };
    if crossed.is_empty() {
        let below = cells.iter().map(|c| lower(c, &side, &mesh)).collect();
        return Ok((Cut { mesh, cells: 0, left: 0, below }, vec![], vec![]));
    }
    let normals = boundary_normals(&mesh, |_| true);

    // New points on the edges that cross, one for each edge
    let mut b = Builder::from(&mesh);
    let mut on_edge: HashMap<(u32, u32), u32> = HashMap::new();
    let mut to_split: HashSet<u32> = HashSet::new();
    for c in &crossed {
        for (f, _) in &cells[*c] {
            to_split.insert(*f);
            let loop_ = &mesh.faces[*f as usize];
            for (i, p) in loop_.iter().enumerate() {
                let q = loop_[(i + 1) % loop_.len()];
                if side[*p as usize] * side[q as usize] < 0 {
                    on_edge.entry((*p.min(&q), *p.max(&q))).or_insert_with(|| {
                        let (x, y) = (mesh.points[*p as usize], mesh.points[q as usize]);
                        let (h, k) = (heights[*p as usize], heights[q as usize]);
                        let on = add(x, mul(sub(y, x), h / (h - k)));
                        // On a curved surface the straight guess is a little off it. Two ends on one boundary face keep
                        // the new point on that face
                        let held: Vec<V3> = match (normals.get(p), normals.get(&q)) {
                            (Some(a), Some(b)) => a.iter().filter(|n| b.iter().any(|m| dot(**n, *m).abs() > 0.9998)).copied().collect(),
                            _ => vec![],
                        };
                        let mut to = on;
                        for _ in 0..4 {
                            to = add(to, slide(sub(level.onto(to), to), &held));
                        }
                        let at = if dist(to, on) < 0.2 * dist(x, y) && places.free(to, dist(x, y)) { to } else { on };
                        places.add(at);
                        b.point(at)
                    });
                }
            }
        }
    }
    side.resize(b.points.len(), 0);

    // Every face as one loop, or as two where a crossed cell has it
    let b_points = b.points.clone();
    let pieces = |f: &[u32], split: bool| -> Vec<Vec<u32>> {
        let mut whole = vec![];
        for (i, p) in f.iter().enumerate() {
            let q = f[(i + 1) % f.len()];
            whole.push(*p);
            if let Some(m) = on_edge.get(&(*p.min(&q), *p.max(&q))) {
                whole.push(*m);
            }
        }
        if !split {
            return vec![whole];
        }
        // Once round the face, in stretches of one side. The stretch that is the only one of its side is cut off, along
        // the line between the corners on the surface at its ends. The rest may touch the surface in between, as long as
        // that line lies on the surface: where it does not, the face goes round an edge of it (see `Fold`)
        let n = whole.len();
        let sign = |i: usize| side[whole[i % n] as usize];
        let Some(start) = (0..n).find(|i| sign(*i) != sign(i + n - 1)) else { return vec![whole] };
        let mut runs: Vec<(i8, Vec<usize>)> = vec![];
        for i in start..start + n {
            match runs.last_mut() {
                Some(r) if r.0 == sign(i) => r.1.push(i % n),
                _ => runs.push((sign(i), vec![i % n])),
            }
        }
        for s in [1, -1] {
            let others = runs.iter().filter(|r| r.0 == -s).count();
            let mine: Vec<usize> = (0..runs.len()).filter(|k| runs[*k].0 == s).collect();
            if mine.len() != 1 || others == 0 {
                continue;
            }
            let (before, after) = (&runs[(mine[0] + runs.len() - 1) % runs.len()], &runs[(mine[0] + 1) % runs.len()]);
            if before.0 != 0 || after.0 != 0 {
                return vec![whole];
            }
            // Several corners there, where the surface has an edge along the face's own: the cut is the line that stays
            // on the surface. Both cells of the face have to choose the same one, so equals go by number
            let mut best = (f64::MAX, (u32::MAX, u32::MAX), (0, 0));
            for a in &before.1 {
                for b in &after.1 {
                    let (p, q) = (whole[*a], whole[*b]);
                    let off = if before.1.len() == 1 && after.1.len() == 1 && others == 1 {
                        0.0
                    } else {
                        let middle = mul(add(b_points[p as usize], b_points[q as usize]), 0.5);
                        let size = dist(b_points[p as usize], b_points[q as usize]).max(1e-300);
                        (dist(middle, level.onto(middle)) / size * 1e6).round()
                    };
                    let key = (off, (p.min(q), p.max(q)), (*a, *b));
                    if key < best {
                        best = key;
                    }
                }
            }
            if others > 1 && best.0 > 2e4 {
                continue;
            }
            let (a, b) = best.2;
            let walk = |from: usize, to: usize| (0..=(to + n - from) % n).map(|i| whole[(from + i) % n]).collect::<Vec<u32>>();
            let (one, two) = (walk(a, b), walk(b, a));
            if one.len() < 3 || two.len() < 3 {
                return vec![whole];
            }
            return vec![one, two];
        }
        vec![whole]
    };
    for f in mesh.n_internal()..mesh.faces.len() {
        let patch = mesh.patch_of(f);
        for piece in pieces(&mesh.faces[f], to_split.contains(&(f as u32))) {
            b.boundary(&piece, patch);
        }
    }

    let is_crossed: HashSet<usize> = crossed.iter().copied().collect();
    let mut new_cells: Vec<Vec<Vec<u32>>> = Vec::with_capacity(cells.len() + crossed.len());
    let mut added: Vec<(u32, Vec<Vec<u32>>)> = vec![];
    let mut left = 0;
    let mut stuck: Vec<u32> = vec![];
    let mut folds: Vec<Fold> = vec![];
    let mut below_: Vec<bool> = Vec::with_capacity(cells.len() + crossed.len());
    for (c, cell) in cells.iter().enumerate() {
        let mut faces = vec![];
        for ((f, _), loop_) in cell.iter().zip(outward(&mesh, cell)) {
            faces.extend(pieces(&loop_, to_split.contains(f)));
        }
        if is_crossed.contains(&c) {
            let of = |f: &Vec<u32>| f.iter().map(|p| side[*p as usize]).filter(|s| *s != 0).collect::<Vec<i8>>();
            let mixed = faces.iter().any(|f| {
                let s = of(f);
                s.contains(&1) && s.contains(&-1)
            });
            let above: Vec<Vec<u32>> = faces.iter().filter(|f| of(f).first() == Some(&1)).cloned().collect();
            let below: Vec<Vec<u32>> = faces.iter().filter(|f| of(f).first() == Some(&-1)).cloned().collect();
            // Faces that lie on the surface go with one half or the other: the way that leaves the flatter cut
            let flat: Vec<Vec<u32>> = faces.iter().filter(|f| of(f).is_empty()).cloned().collect();
            let with = |half: &[Vec<u32>]| half.iter().chain(&flat).cloned().collect::<Vec<_>>();
            let halves = if above.is_empty() || below.is_empty() {
                None // it only touched the surface once its points had moved
            } else if mixed {
                left += 1;
                stuck.extend(cell.iter().flat_map(|(f, _)| mesh.faces[*f as usize].iter().copied()));
                let whole: Vec<(u32, Vec<u32>)> =
                    cell.iter().zip(outward(&mesh, cell)).map(|((f, _), l)| (*f, pieces(&l, false).swap_remove(0))).collect();
                folds.extend(fold_of(c, &whole, &side, mesh.points.len()));
                None
            } else if let Some(found) = {
                let flatness = |cap: &[u32]| flatness(&b_points, cap);
                // A cell that has the cut as a face of its own only touches the surface there: a half would be flat
                let new = |cap: &Vec<u32>| {
                    let same: HashSet<u32> = cap.iter().copied().collect();
                    !faces.iter().any(|f| f.len() == cap.len() && f.iter().all(|p| same.contains(p)))
                };
                let up = rim(&with(&above), &side).filter(new).map(|cap| (flatness(&cap), (with(&above), below.clone(), cap)));
                let down = if flat.is_empty() { None } else { rim(&above, &side).filter(new).map(|cap| (flatness(&cap), (above.clone(), with(&below), cap))) };
                match (up, down) {
                    (Some(a), Some(b)) => Some(if b.0 > a.0 { b.1 } else { a.1 }),
                    (a, b) => a.or(b).map(|x| x.1),
                }
            } {
                Some(found)
            } else {
                left += 1;
                stuck.extend(cell.iter().flat_map(|(f, _)| mesh.faces[*f as usize].iter().copied()));
                None
            };
            if let Some((above, below, cap)) = halves {
                let mut upper = above;
                upper.push(reversed(&cap));
                let mut lower = below;
                lower.push(cap);
                new_cells.push(upper);
                below_.push(false);
                added.push((c as u32, lower));
                continue;
            }
        }
        new_cells.push(faces);
        below_.push(lower(cell, &side, &mesh));
    }
    let cut = added.len();
    for (from, faces) in added {
        for zone in b.cell_zones.values_mut() {
            if zone.contains(&from) {
                zone.push(new_cells.len() as u32);
            }
        }
        new_cells.push(faces);
        below_.push(true);
    }
    b.cells = new_cells;
    Ok((Cut { mesh: b.finish()?, cells: cut, left, below: below_ }, stuck, folds))
}

/// One for a flat face, less the more it bends.
fn flatness(points: &[V3], face: &[u32]) -> f64 {
    let c = mean(face.iter().map(|p| points[*p as usize]));
    let parts: Vec<V3> =
        (0..face.len()).map(|i| cross(sub(points[face[i] as usize], c), sub(points[face[(i + 1) % face.len()] as usize], c))).collect();
    norm(parts.iter().fold([0.0; 3], |s, a| add(s, *a))) / parts.iter().map(|a| norm(*a)).sum::<f64>().max(1e-300)
}

/// The loop where one half of a cell ends on the plane, in the direction its own faces run along it.
fn rim(half: &[Vec<u32>], side: &[i8]) -> Option<Vec<u32>> {
    // An edge that two of the faces run along, each its own way, is a fold between them and not an end
    let mut ends: HashSet<(u32, u32)> = HashSet::new();
    for f in half {
        for (i, p) in f.iter().enumerate() {
            let q = f[(i + 1) % f.len()];
            if side[*p as usize] == 0 && side[q as usize] == 0 && !ends.remove(&(q, *p)) {
                ends.insert((*p, q));
            }
        }
    }
    let mut next: HashMap<u32, u32> = HashMap::new();
    for (p, q) in ends {
        if next.insert(p, q).is_some() {
            return None;
        }
    }
    let first = *next.keys().min()?;
    let mut rim = vec![first];
    let mut at = *next.get(&first)?;
    while at != first {
        if rim.len() > next.len() {
            return None;
        }
        rim.push(at);
        at = *next.get(&at)?;
    }
    (rim.len() == next.len() && rim.len() >= 3).then_some(rim)
}

/// The faces inside the mesh that lie on the plane, and whether each points against it.
pub fn faces_on(mesh: &Mesh, point: V3, n: V3, within: impl Fn(V3) -> bool) -> Vec<(u32, bool)> {
    (0..mesh.n_internal())
        .filter_map(|i| {
            let f = &mesh.faces[i];
            let (c, a) = face_geometry(&mesh.points, f);
            let near = 1e-5 * norm(a).sqrt();
            let flat = f.iter().all(|p| dot(sub(mesh.points[*p as usize], point), n).abs() < near);
            (flat && within(c)).then_some((i as u32, dot(a, n) < 0.0))
        })
        .collect()
}
