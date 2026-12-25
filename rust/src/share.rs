//! Bodies that share one set of faces where they touch.
//!
//! All the bodies are meshed as one, inside their common outer surface. The walls between them are then cut into that
//! mesh: points move onto the walls' edges and corners, then onto the walls, and the cells a wall still crosses come
//! apart along it. Each body's cells become its own region, and both sides of every wall have the same faces and points.

use crate::build::{outward, Builder};
use crate::couple;
use crate::cut::{boundary_normals, cut, slide, Level};
use crate::improve::{improve, Limits};
use crate::mesh::{Mesh, Patch, Result};
use crate::surface::{Surface, Tree};
use crate::vec3::*;
use std::collections::{HashMap, HashSet};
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

/// The solids whose names say they are shared with another region.
fn shared_part(all: &Surface, name: &str) -> Result<Surface> {
    let start = format!("{name}_to_");
    let mut out = Surface { points: all.points.clone(), names: all.names.clone(), ..Default::default() };
    for (t, solid) in all.triangles.iter().zip(&all.solid) {
        if all.names[*solid as usize].starts_with(&start) {
            out.triangles.push(*t);
            out.solid.push(*solid);
        }
    }
    if out.triangles.is_empty() {
        return Err(format!("The surface of {name} has no wall it shares: no solid is named {start}..."));
    }
    Ok(out)
}

/// The walls' sharp edges as segments, and the points where edges end, meet or turn.
fn features(walls: &Surface, degrees: f64) -> (Vec<[V3; 2]>, Vec<V3>) {
    let sharp = degrees.to_radians().cos();
    let mut segments = vec![];
    let mut at: HashMap<u32, Vec<V3>> = HashMap::new();
    for ((a, b), on) in walls.edges() {
        if on.len() == 2 && dot(unit(walls.area(on[0].0 as usize)), unit(walls.area(on[1].0 as usize))) <= sharp {
            let (p, q) = (walls.points[a as usize], walls.points[b as usize]);
            segments.push([p, q]);
            at.entry(a).or_default().push(unit(sub(q, p)));
            at.entry(b).or_default().push(unit(sub(p, q)));
        }
    }
    let mut corners: Vec<(u32, V3)> =
        at.iter().filter(|(_, d)| d.len() != 2 || dot(d[0], d[1]) > -sharp).map(|(p, _)| (*p, walls.points[*p as usize])).collect();
    corners.sort_unstable_by_key(|c| c.0);
    (segments, corners.into_iter().map(|c| c.1).collect())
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

/// Move points onto the walls' edges and corners: every point the edge passes nearest to. Points whose surroundings an
/// edge runs through one after the other are neighbours, so the edge ends up on edges of the mesh. The points round
/// them follow part of the way. Returns how many moved.
fn onto_edges(mesh: &mut Mesh, walls: &Surface, degrees: f64) -> usize {
    let (segments, corners) = features(walls, degrees);
    if segments.is_empty() {
        return 0;
    }
    let near = neighbours(mesh);
    let length = |p: usize, mesh: &Mesh| near[p].iter().map(|q| dist(mesh.points[p], mesh.points[*q as usize])).fold(f64::MAX, f64::min);
    let longest = (0..near.len()).filter(|p| !near[*p].is_empty()).map(|p| length(p, mesh)).fold(0.0, f64::max);
    let cell = |p: V3| p.map(|x| (x / longest).floor() as i64);
    let mut boxes: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    for (i, p) in mesh.points.iter().enumerate() {
        if !near[i].is_empty() {
            boxes.entry(cell(*p)).or_default().push(i as u32);
        }
    }
    let closest = |p: V3, taken: &HashMap<u32, (f64, V3)>| -> Option<(f64, u32)> {
        let k = cell(p);
        let mut best: Option<(f64, u32)> = None;
        for i in -1..=1 {
            for j in -1..=1 {
                for l in -1..=1 {
                    for q in boxes.get(&[k[0] + i, k[1] + j, k[2] + l]).into_iter().flatten() {
                        let d = dist(p, mesh.points[*q as usize]);
                        if best.map_or(true, |b| d < b.0 || (d == b.0 && *q < b.1)) && !taken.contains_key(q) {
                            best = Some((d, *q));
                        }
                    }
                }
            }
        }
        best
    };
    // Corners first, each its own point
    let mut to: HashMap<u32, (f64, V3)> = HashMap::new();
    for c in &corners {
        if let Some((_, q)) = closest(*c, &to) {
            to.insert(q, (-1.0, *c));
        }
    }
    let empty = HashMap::new();
    for [a, b] in &segments {
        let mut s = 0.0;
        let total = dist(*a, *b);
        while s <= total {
            let p = add(*a, mul(sub(*b, *a), if total > 0.0 { s / total } else { 0.0 }));
            let Some((d, q)) = closest(p, &empty) else { break };
            let e = to.entry(q).or_insert((f64::MAX, p));
            if d < e.0 {
                *e = (d, p);
            }
            s += 0.1 * length(q as usize, mesh);
        }
    }
    let normals = boundary_normals(mesh, |p| to.contains_key(&p));
    let on_boundary: HashSet<u32> = (mesh.n_internal()..mesh.faces.len()).flat_map(|f| mesh.faces[f].iter().copied()).collect();
    let mut step: HashMap<u32, V3> = HashMap::new();
    for (p, (_, target)) in &to {
        let held = normals.get(p).map_or(&[][..], |n| n);
        step.insert(*p, slide(sub(*target, mesh.points[*p as usize]), held));
    }

    // Steps that would turn a cell over are given up, a few points at a time
    let cells = mesh.cells();
    let old = mesh.points.clone();
    let before = mesh.geometry().cell_volume;
    for round in 0..6 {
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
        let after = mesh.geometry().cell_volume;
        let mut bad: Vec<u32> = vec![];
        for c in 0..cells.len() {
            if after[c] < 0.12 * before[c] {
                bad.extend(cells[c].iter().flat_map(|(f, _)| mesh.faces[*f as usize].iter()).filter(|p| step.contains_key(p)));
            }
        }
        if bad.is_empty() {
            break;
        }
        for p in bad {
            if round < 3 {
                if let Some(s) = step.get_mut(&p) {
                    *s = mul(*s, 0.7);
                }
            } else {
                step.remove(&p);
            }
        }
    }
    step.len()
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

/// One region's own mesh. Its walls towards region `b` are the patch `a_to_b`.
fn part(mesh: &Mesh, region: &[usize], which: usize, names: &[&str]) -> Result<Mesh> {
    let mut b = Builder { points: mesh.points.clone(), patches: mesh.patches.clone(), ..Default::default() };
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
                b.boundary(loop_, mesh.patch_of(f));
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
/// closed surface with the walls it shares as solids named `<name>_to_<other>`; the last has what the others leave.
pub fn share(case: &Path, names: &[&str], degrees: f64, limits: Limits) -> Result<String> {
    if names.len() < 2 {
        return Err("Sharing walls takes two regions or more".into());
    }
    let mut mesh = Mesh::read(case)?;
    mesh.cell_zones.clear();
    mesh.face_zones.clear();
    let mut said = String::new();
    for name in &names[..names.len() - 1] {
        let all = Surface::read(&case.join(format!("constant/geometry/body_{name}.stl")))?;
        let walls = shared_part(&all, name)?;
        let moved = onto_edges(&mut mesh, &walls, degrees);
        let body = Body { closed: Tree::new(&all), walls: Tree::new(&walls) };
        let done = cut(&mesh, &body, |_| true)?;
        said += &format!("{name}: {moved} points moved onto edges, {} cells cut, {} left whole\n", done.cells, done.left);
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
        // Only points inside a region move, so the shared faces stay the same on both sides
        let better = improve(&part(&mesh, &region, i, names)?, limits, 20, true);
        better.mesh.write_to(&case.join("constant").join(name).join("polyMesh"))?;
    }
    Ok(said + &couple::couple(case, names)?)
}
