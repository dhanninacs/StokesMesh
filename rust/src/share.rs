//! Bodies that share one set of faces where they touch.
//!
//! All the bodies are meshed as one, inside their common outer surface. The walls between them are then cut into that
//! mesh: points move onto the walls' edges and corners, then onto the walls, and the cells a wall still crosses come
//! apart along it. Each body's cells become its own region, and both sides of every wall have the same faces and points.

use crate::build::{outward, Builder};
use crate::couple;
use crate::cut::{boundary_normals, cut, flattest, slide, Level};
use crate::improve::{mend, Limits};
use crate::mesh::{face_geometry, Mesh, Patch, Result};
use crate::surface::{Surface, Tree};
use crate::vec3::*;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet};
use std::path::Path;

/// One body: its whole closed surface says what is inside, its shared walls say where to cut.
struct Body<'a> {
    closed: Tree<'a>,
    walls: Tree<'a>,
}

impl Level for Body<'_> {
    fn height(&self, p: V3, within: V3) -> f64 {
        let d = self.walls.nearest(p, f64::MAX).map_or(f64::MAX, |n| n.2);
        // On the wall itself the side is not asked for, and the winding number is a half
        if self.closed.winding(within) > 0.5 {
            -d
        } else {
            d
        }
    }
    fn onto(&self, p: V3) -> V3 {
        self.walls.nearest(p, f64::MAX).map_or(p, |n| n.1)
    }
}

/// The solids whose names say they are shared with another region, or the others.
fn solids_of(all: &Surface, name: &str, shared: bool) -> Surface {
    let start = format!("{name}_to_");
    let mut out = Surface { points: all.points.clone(), names: all.names.clone(), ..Default::default() };
    for (t, solid) in all.triangles.iter().zip(&all.solid) {
        if all.names[*solid as usize].starts_with(&start) == shared {
            out.triangles.push(*t);
            out.solid.push(*solid);
        }
    }
    out
}

/// The walls' sharp edges as lines from corner to corner: a corner is where edges end, meet or turn. An edge without one,
/// round a hole for instance, is three lines.
fn features(walls: &Surface, degrees: f64) -> Vec<Vec<V3>> {
    let sharp = degrees.to_radians().cos();
    let mut at: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for ((a, b), on) in walls.edges() {
        if on.len() == 2 && dot(unit(walls.area(on[0].0 as usize)), unit(walls.area(on[1].0 as usize))) <= sharp {
            at.entry(a).or_default().push(b);
            at.entry(b).or_default().push(a);
        }
    }
    for next in at.values_mut() {
        next.sort_unstable();
    }
    let place = |p: u32| walls.points[p as usize];
    let corner = |p: u32| {
        let d: Vec<V3> = at[&p].iter().map(|q| unit(sub(place(*q), place(p)))).collect();
        d.len() != 2 || dot(d[0], d[1]) > -sharp
    };
    let mut done: HashSet<(u32, u32)> = HashSet::new();
    let mut walk = |from: u32, to: u32| {
        let mut line = vec![from];
        let (mut last, mut now) = (from, to);
        while done.insert((last.min(now), last.max(now))) {
            line.push(now);
            if corner(now) || now == from {
                break;
            }
            let next = if at[&now][0] == last { at[&now][1] } else { at[&now][0] };
            (last, now) = (now, next);
        }
        line.iter().map(|p| place(*p)).collect::<Vec<V3>>()
    };
    let mut lines = vec![];
    for p in at.keys().filter(|p| corner(**p)) {
        lines.extend(at[p].iter().map(|q| walk(*p, *q)).filter(|l| l.len() > 1));
    }
    for p in at.keys().filter(|p| !corner(**p)) {
        let round = walk(*p, at[p][0]);
        if round.len() > 3 {
            let n = round.len() - 1;
            lines.extend([(0, n / 3), (n / 3, 2 * n / 3), (2 * n / 3, n)].map(|(a, b)| round[a..=b].to_vec()));
        }
    }
    lines
}

/// A line with the distance along it to each of its points.
struct Line {
    points: Vec<V3>,
    along: Vec<f64>,
}

impl Line {
    fn new(points: Vec<V3>) -> Self {
        let mut along = vec![0.0];
        for w in points.windows(2) {
            along.push(along[along.len() - 1] + dist(w[0], w[1]));
        }
        Line { points, along }
    }
    fn length(&self) -> f64 {
        self.along[self.along.len() - 1]
    }
    fn at(&self, s: f64) -> V3 {
        let i = self.along.partition_point(|a| *a <= s).clamp(1, self.along.len() - 1);
        let l = self.along[i] - self.along[i - 1];
        let u = if l > 0.0 { ((s - self.along[i - 1]) / l).clamp(0.0, 1.0) } else { 0.0 };
        add(self.points[i - 1], mul(sub(self.points[i], self.points[i - 1]), u))
    }
    /// How far a point is from the line, and how far along the nearest place is.
    fn nearest(&self, p: V3) -> (f64, f64) {
        let mut best = (f64::MAX, 0.0);
        for (i, w) in self.points.windows(2).enumerate() {
            let e = sub(w[1], w[0]);
            let u = (dot(sub(p, w[0]), e) / dot(e, e).max(1e-300)).clamp(0.0, 1.0);
            let d = dist(p, add(w[0], mul(e, u)));
            if d < best.0 {
                best = (d, self.along[i] + u * norm(e));
            }
        }
        best
    }
}

/// Neighbours of every point along the cells' edges.
fn neighbours(mesh: &Mesh) -> Vec<Vec<u32>> {
    let mut near: Vec<Vec<u32>> = vec![vec![]; mesh.points.len()];
    for f in mesh.faces.iter() {
        for (i, p) in f.iter().enumerate() {
            let q = f[(i + 1) % f.len()];
            near[*p as usize].push(q);
            near[q as usize].push(*p);
        }
    }
    for n in &mut near {
        n.sort_unstable();
        n.dedup();
    }
    near
}

/// The way from one point to another along the mesh's edges that stays nearest to a line. No two of its points are
/// joined but those that follow each other, so no cell gets three corners on one straight edge.
fn path(mesh: &Mesh, near: &[Vec<u32>], line: &Line, (from, to): (u32, u32), free: impl Fn(u32) -> bool) -> Option<Vec<u32>> {
    #[derive(PartialEq)]
    struct Next(f64, u32);
    impl Eq for Next {}
    impl PartialOrd for Next {
        fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
            Some(self.cmp(o))
        }
    }
    impl Ord for Next {
        fn cmp(&self, o: &Self) -> Ordering {
            o.0.total_cmp(&self.0).then(o.1.cmp(&self.1))
        }
    }
    let at = |p: u32| mesh.points[p as usize];
    let mut cost: HashMap<u32, (f64, u32)> = HashMap::from([(from, (0.0, from))]);
    let mut off: HashMap<u32, f64> = HashMap::new();
    let mut queue = BinaryHeap::from([Next(0.0, from)]);
    while let Some(Next(c, p)) = queue.pop() {
        if p == to {
            break;
        }
        if c > cost[&p].0 {
            continue;
        }
        for q in near[p as usize].iter().filter(|q| **q == to || free(**q)) {
            let l = dist(at(p), at(*q));
            let r = *off.entry(*q).or_insert_with(|| line.nearest(at(*q)).0) / l.max(1e-300);
            if r > 2.0 {
                continue;
            }
            let new = c + l * (1.0 + 6.0 * r * r);
            if cost.get(q).map_or(true, |k| new < k.0) {
                cost.insert(*q, (new, p));
                queue.push(Next(new, *q));
            }
        }
    }
    let mut back = vec![to];
    while back[back.len() - 1] != from {
        back.push(cost.get(&back[back.len() - 1])?.1);
    }
    back.reverse();
    let mut out = vec![from];
    let mut i = 0;
    while i + 1 < back.len() {
        i = (i + 1..back.len()).rev().find(|j| near[back[i] as usize].binary_search(&back[*j]).is_ok())?;
        out.push(back[i]);
    }
    Some(out)
}

/// Move points onto the walls' edges and corners: each corner takes a point, and each edge the points of a way through
/// the mesh between its corners, so the edge ends up on edges of the mesh. The points round them follow part of the
/// way. Returns how many arrived, and how many stopped short to keep the cells sound.
fn onto_edges(mesh: &mut Mesh, walls: &Surface, degrees: f64) -> (usize, usize) {
    let lines: Vec<Line> = features(walls, degrees).into_iter().map(Line::new).collect();
    if lines.is_empty() {
        return (0, 0);
    }
    let start = mesh.points.clone();
    let near = neighbours(mesh);
    // A corner whose point has to go back is tried again with another one
    let mut refused: HashSet<(Key, u32)> = HashSet::new();
    let mut best: Option<(usize, Vec<V3>, (usize, usize))> = None;
    for _ in 0..6 {
        mesh.points.clone_from(&start);
        let (lost, count) = place(mesh, &near, &lines, &refused);
        if best.as_ref().map_or(true, |b| (lost.len(), count.1) < (b.0, b.2 .1)) {
            best = Some((lost.len(), mesh.points.clone(), count));
        }
        if lost.is_empty() {
            break;
        }
        refused.extend(lost);
    }
    let (_, points, count) = best.unwrap();
    mesh.points = points;
    count
}

/// A place by its numbers, to look things up by.
type Key = [u64; 3];

/// One try of `onto_edges`. Returns the corners that did not get their point, with the point, and the two counts.
fn place(mesh: &mut Mesh, near: &[Vec<u32>], lines: &[Line], refused: &HashSet<(Key, u32)>) -> (Vec<(Key, u32)>, (usize, usize)) {
    let length = |p: usize, mesh: &Mesh| near[p].iter().map(|q| dist(mesh.points[p], mesh.points[*q as usize])).fold(f64::MAX, f64::min);
    let longest = (0..near.len()).filter(|p| !near[*p].is_empty()).map(|p| length(p, mesh)).fold(0.0, f64::max);
    let cell = |p: V3| p.map(|x| (x / longest).floor() as i64);
    let mut boxes: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    for (i, p) in mesh.points.iter().enumerate() {
        if !near[i].is_empty() {
            boxes.entry(cell(*p)).or_default().push(i as u32);
        }
    }
    // Every point round a place, the nearest first
    let around = |p: V3| -> Vec<(f64, u32)> {
        let k = cell(p);
        let mut found = vec![];
        for i in -1..=1 {
            for j in -1..=1 {
                for l in -1..=1 {
                    for q in boxes.get(&[k[0] + i, k[1] + j, k[2] + l]).into_iter().flatten() {
                        found.push((dist(p, mesh.points[*q as usize]), *q));
                    }
                }
            }
        }
        found.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        found
    };
    let on_boundary: HashSet<u32> = (mesh.n_internal()..mesh.faces.len()).flat_map(|f| mesh.faces[f].iter().copied()).collect();
    let normals = boundary_normals(mesh, |_| true);
    let held = |p: u32| normals.get(&p).map_or(&[][..], |n| n);
    let reaches = |q: u32, to: V3| {
        let at = mesh.points[q as usize];
        dist(add(at, slide(sub(to, at), held(q))), to) < 1e-3 * longest
    };

    // Each corner its own point. Of those about as near as the nearest it is the one from which the lines go on best
    let mut to: HashMap<u32, V3> = HashMap::new();
    let mut pins: HashMap<Key, u32> = HashMap::new();
    let key = |p: V3| p.map(f64::to_bits);
    for l in lines {
        for c in [l.points[0], l.points[l.points.len() - 1]] {
            if pins.contains_key(&key(c)) {
                continue;
            }
            let all: Vec<(f64, u32)> = around(c).into_iter().filter(|q| !to.contains_key(&q.1)).collect();
            let Some((least, first)) = all.first().copied() else { continue };
            let outside = on_boundary.contains(&first);
            let size = length(first as usize, mesh);
            let onward: Vec<V3> = lines
                .iter()
                .flat_map(|l| [(l.points[0], size), (l.points[l.points.len() - 1], l.length() - size)].map(|(e, s)| (l, e, s)))
                .filter(|(_, e, _)| key(*e) == key(c))
                .map(|(l, _, s)| l.at(s))
                .collect();
            let score = |q: &(f64, u32)| {
                q.0 + onward.iter().map(|o| near[q.1 as usize].iter().map(|n| dist(mesh.points[*n as usize], *o)).fold(f64::MAX, f64::min)).sum::<f64>()
            };
            let chosen = all
                .iter()
                .filter(|q| q.0 <= 1.8 * least.max(0.3 * size) && on_boundary.contains(&q.1) == outside && reaches(q.1, c))
                .filter(|q| !refused.contains(&(key(c), q.1)))
                .min_by(|a, b| score(a).total_cmp(&score(b)).then(a.1.cmp(&b.1)))
                .map_or(first, |q| q.1);
            to.insert(chosen, c);
            pins.insert(key(c), chosen);
        }
    }
    for l in lines {
        let ends = [l.points[0], l.points[l.points.len() - 1]].map(|e| pins.get(&key(e)).copied());
        let [Some(a), Some(b)] = ends else { continue };
        // A point on the outside only slides along it: of use where the line runs along the outside as well, not where it
        // ends there, or all such points would arrive at its end
        let along = |q: u32| {
            let s = l.nearest(mesh.points[q as usize]).1;
            let size = 0.5 * length(q as usize, mesh);
            [s, (s - size).max(0.0), (s + size).min(l.length())].iter().all(|s| reaches(q, l.at(*s)))
        };
        let free = |q: u32| !to.contains_key(&q) && (!on_boundary.contains(&q) || along(q));
        let Some(way) = path(mesh, near, l, (a, b), free) else { continue };
        let mut s: Vec<f64> = way.iter().map(|p| l.nearest(mesh.points[*p as usize]).1).collect();
        let n = s.len();
        (s[0], s[n - 1]) = (0.0, l.length());
        // In order, and none on top of the next
        for _ in 0..200 {
            let gap = 0.4 * l.length() / (n - 1) as f64;
            let Some(i) = (1..n).find(|i| s[*i] - s[i - 1] < gap) else { break };
            for k in i.saturating_sub(2).max(1)..(i + 2).min(n - 1) {
                s[k] = 0.5 * (s[k - 1] + s[k + 1]);
            }
        }
        for (p, s) in way.iter().zip(&s).take(n - 1).skip(1) {
            to.insert(*p, l.at(*s));
        }
    }
    let mut step: HashMap<u32, V3> = HashMap::new();
    for (p, target) in &to {
        step.insert(*p, slide(sub(*target, mesh.points[*p as usize]), held(*p)));
    }

    // Steps that would turn a cell over are given up, one for each such cell at a time
    let cells = mesh.cells();
    let old = mesh.points.clone();
    let corner_points: HashSet<u32> = pins.values().copied().collect();
    let before: Vec<f64> = cells.iter().map(|c| flattest(mesh, c)).collect();
    for round in 0.. {
        let mut all: HashMap<u32, V3> = step.clone();
        for _ in 0..12 {
            let mut ring: HashSet<u32> = all.keys().flat_map(|p| near[*p as usize].iter().copied()).collect();
            ring.extend(all.keys());
            let next: Vec<(u32, V3)> = ring
                .into_iter()
                .filter(|p| !step.contains_key(p) && !on_boundary.contains(p))
                .map(|p| {
                    let n = &near[p as usize];
                    (p, mul(n.iter().fold([0.0; 3], |s, q| add(s, all.get(q).copied().unwrap_or([0.0; 3]))), 1.0 / n.len() as f64))
                })
                .filter(|(_, s)| norm(*s) > 1e-3 * longest)
                .collect();
            all.extend(next);
        }
        mesh.points.clone_from(&old);
        for (p, s) in &all {
            mesh.points[*p as usize] = add(old[*p as usize], *s);
        }
        let mut bad: Vec<u32> = vec![];
        for c in 0..cells.len() {
            let points = || cells[c].iter().flat_map(|(f, _)| mesh.faces[*f as usize].iter().copied());
            if points().any(|p| all.contains_key(&p)) && flattest(mesh, &cells[c]) < 0.12 * before[c] {
                // Its own points that were placed, or those of the cells beside it that pushed it
                let mut own: Vec<u32> = points().filter(|p| step.contains_key(p)).collect();
                if own.is_empty() {
                    own = points().flat_map(|p| near[p as usize].iter().copied()).filter(|p| step.contains_key(p)).collect();
                }
                // One at a time: the longest step, and a corner only when nothing else is left
                let rank = |p: &u32| (!corner_points.contains(p), norm(step[p]));
                own.sort_by(|a, b| rank(b).0.cmp(&rank(a).0).then(rank(b).1.total_cmp(&rank(a).1)).then(a.cmp(b)));
                bad.extend(own.first());
            }
        }
        bad.sort_unstable();
        bad.dedup();
        if bad.is_empty() {
            break;
        }
        if round == 100 {
            step.clear(); // nothing is moved then, which is always sound
            mesh.points.clone_from(&old);
            break;
        }
        for p in bad {
            step.remove(&p);
        }
    }
    let arrived = step.keys().filter(|p| dist(mesh.points[**p as usize], to[*p]) < 1e-3 * longest).count();
    let mut lost: Vec<(Key, u32)> = pins.iter().filter(|(_, p)| !step.contains_key(p)).map(|(k, p)| (*k, *p)).collect();
    lost.sort_unstable();
    (lost, (arrived, to.len() - arrived))
}

/// Pieces of a region cut off from the rest of it go to the region they touch most.
fn gather(mesh: &Mesh, region: &mut [usize]) -> usize {
    let mut next: Vec<Vec<u32>> = vec![vec![]; region.len()];
    for (o, n) in mesh.owner.iter().zip(&mesh.neighbour) {
        next[*o as usize].push(*n);
        next[*n as usize].push(*o);
    }
    let mut piece = vec![usize::MAX; region.len()];
    let mut pieces: Vec<Vec<u32>> = vec![];
    for seed in 0..region.len() {
        if piece[seed] != usize::MAX {
            continue;
        }
        piece[seed] = pieces.len();
        let mut list = vec![seed as u32];
        let mut i = 0;
        while i < list.len() {
            for n in &next[list[i] as usize] {
                if piece[*n as usize] == usize::MAX && region[*n as usize] == region[seed] {
                    piece[*n as usize] = pieces.len();
                    list.push(*n);
                }
            }
            i += 1;
        }
        pieces.push(list);
    }
    let mut largest: HashMap<usize, usize> = HashMap::new();
    for p in &pieces {
        let l = largest.entry(region[p[0] as usize]).or_default();
        *l = (*l).max(p.len());
    }
    let mut moved = 0;
    for p in &pieces {
        let own = region[p[0] as usize];
        if p.len() * 200 > largest[&own] {
            continue; // a real part of the body: a second channel, for instance
        }
        let mut touch: HashMap<usize, usize> = HashMap::new();
        for c in p {
            for n in next[*c as usize].iter().filter(|n| region[**n as usize] != own) {
                *touch.entry(region[*n as usize]).or_default() += 1;
            }
        }
        if let Some((to, _)) = touch.into_iter().max_by_key(|t| (t.1, usize::MAX - t.0)) {
            for c in p {
                region[*c as usize] = to;
            }
            moved += p.len();
        }
    }
    moved
}

/// One region's own mesh. Its walls towards region `b` are the patch `a_to_b`. The others are named by the body's own
/// surface, where there is one: a face of the whole mesh can have lain across the end of a wall, and then both its pieces
/// still have the one patch of the whole.
fn part(mesh: &Mesh, region: &[usize], which: usize, names: &[&str], own: Option<&Surface>) -> Result<Mesh> {
    let mut b = Builder { points: mesh.points.clone(), patches: mesh.patches.clone(), ..Default::default() };
    let outside = own.map(|s| solids_of(s, names[which], false)).filter(|s| !s.triangles.is_empty());
    let mut patch_of_solid = vec![];
    for name in outside.iter().flat_map(|s| &s.names) {
        patch_of_solid.push(b.patches.iter().position(|p| p.name == *name).unwrap_or_else(|| {
            b.patches.push(Patch { name: name.clone(), kind: "wall".into(), extra: vec![], start: 0, size: 0 });
            b.patches.len() - 1
        }));
    }
    let tree = outside.as_ref().map(Tree::new);
    let named = |f: usize| -> usize {
        let old = mesh.patch_of(f);
        let (centre, area) = face_geometry(&mesh.points, &mesh.faces[f]);
        match tree.as_ref().and_then(|t| t.nearest(centre, 0.5 * norm(area).sqrt())) {
            Some((triangle, _, _)) => patch_of_solid[outside.as_ref().unwrap().solid[triangle as usize] as usize],
            None => old,
        }
    };
    let first = b.patches.len();
    for other in names {
        b.patches.push(Patch { name: format!("{}_to_{other}", names[which]), kind: "wall".into(), extra: vec![], start: 0, size: 0 });
    }
    for (c, cell) in mesh.cells().iter().enumerate() {
        if region[c] != which {
            continue;
        }
        let faces = outward(mesh, cell);
        for ((f, _), loop_) in cell.iter().zip(&faces) {
            let f = *f as usize;
            if f >= mesh.n_internal() {
                b.boundary(loop_, named(f));
            } else {
                let other = if mesh.owner[f] as usize == c { mesh.neighbour[f] } else { mesh.owner[f] };
                if region[other as usize] != which {
                    b.boundary(loop_, first + region[other as usize]);
                }
            }
        }
        b.cells.push(faces);
    }
    if b.cells.is_empty() {
        return Err(format!("No cells lie in {}: use smaller cells there", names[which]));
    }
    let mut out = b.finish()?;
    out.patches.retain(|p| p.size > 0);
    Ok(out)
}

/// Cut the case's mesh into the named regions. Every region but the last needs `constant/geometry/body_<name>.stl`, its
/// closed surface with the walls it shares as solids named `<name>_to_<other>`; the last has what the others leave, and
/// its file, when there is one, only names its patches.
pub fn share(case: &Path, names: &[&str], degrees: f64, limits: Limits) -> Result<String> {
    if names.len() < 2 {
        return Err("Sharing walls takes two regions or more".into());
    }
    let mut mesh = Mesh::read(case)?;
    mesh.cell_zones.clear();
    mesh.face_zones.clear();
    let mut said = String::new();
    let file = |name: &str| case.join(format!("constant/geometry/body_{name}.stl"));
    let mut surfaces: Vec<Option<Surface>> = vec![];
    for (i, name) in names.iter().enumerate() {
        surfaces.push(if i + 1 < names.len() || file(name).is_file() { Some(Surface::read(&file(name))?) } else { None });
    }
    for (name, all) in names[..names.len() - 1].iter().zip(surfaces.iter().flatten()) {
        let walls = solids_of(all, name, true);
        if walls.triangles.is_empty() {
            return Err(format!("The surface of {name} has no wall it shares: no solid is named {name}_to_..."));
        }
        let (moved, short) = onto_edges(&mut mesh, &walls, degrees);
        let body = Body { closed: Tree::new(all), walls: Tree::new(&walls) };
        let done = cut(&mesh, &body, |_| true)?;
        said += &format!("{name}: {moved} points moved onto edges, {short} stopped short, {} cells cut, {} left whole\n", done.cells, done.left);
        mesh = done.mesh;
        let taken: HashSet<u32> = mesh.cell_zones.values().flatten().copied().collect();
        let inside = (0..mesh.n_cells() as u32).filter(|c| done.below[*c as usize] && !taken.contains(c)).collect();
        mesh.cell_zones.insert((*name).into(), inside);
    }
    let mut region = vec![names.len() - 1; mesh.n_cells()];
    for (i, name) in names.iter().enumerate() {
        for c in mesh.cell_zones.get(*name).into_iter().flatten() {
            region[*c as usize] = i;
        }
    }
    let moved = gather(&mesh, &mut region);
    if moved > 0 {
        said += &format!("{moved} cells cut off from their region went to its neighbour\n");
    }
    for (i, name) in names.iter().enumerate() {
        // No point of a shared wall moves, so its faces stay the same on both sides
        let shared = format!("{name}_to_");
        let own = part(&mesh, &region, i, names, surfaces[i].as_ref())?;
        let (better, joined) = mend(&own, limits, |p| p.name.starts_with(&shared))?;
        if joined > 0 {
            said += &format!("{name}: {joined} poor cells joined with a neighbour\n");
        }
        better.write_to(&case.join("constant").join(name).join("polyMesh"))?;
    }
    Ok(said + &couple::couple(case, names)?)
}
