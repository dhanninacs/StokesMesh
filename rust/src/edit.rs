//! Moving, copying, joining and extruding finished meshes, and dividing their boundary.

use crate::build::*;
use crate::mesh::*;
use crate::vec3::*;
use std::collections::{HashMap, HashSet};

pub fn map_points(mesh: &mut Mesh, f: impl Fn(V3) -> V3) {
    for p in &mut mesh.points {
        *p = f(*p);
    }
}

/// Mirror in a plane. Faces are turned round so that they still point the right way.
pub fn mirror(mesh: &mut Mesh, origin: V3, normal: V3) {
    let n = unit(normal);
    map_points(mesh, |p| sub(p, mul(n, 2.0 * dot(sub(p, origin), n))));
    let mut faces = Faces::new();
    for f in mesh.faces.iter() {
        faces.push(&reversed(f));
    }
    mesh.faces = faces;
}

/// Points that are the same within a distance get the same number.
struct Same {
    size: f64,
    boxes: HashMap<[i64; 3], Vec<u32>>,
}

impl Same {
    fn find(&self, points: &[V3], p: V3) -> Option<u32> {
        let b = p.map(|x| (x / self.size).floor() as i64);
        let mut best: Option<(f64, u32)> = None;
        for i in -1..=1 {
            for j in -1..=1 {
                for k in -1..=1 {
                    for q in self.boxes.get(&[b[0] + i, b[1] + j, b[2] + k]).into_iter().flatten() {
                        let d = dist(points[*q as usize], p);
                        if d <= self.size && best.map_or(true, |x| (d, *q) < x) {
                            best = Some((d, *q));
                        }
                    }
                }
            }
        }
        best.map(|x| x.1)
    }
    fn add(&mut self, p: V3, i: u32) {
        self.boxes.entry(p.map(|x| (x / self.size).floor() as i64)).or_default().push(i);
    }
}

/// Put meshes together. Boundary faces of different meshes that lie on each other become inner faces. Patches of the
/// same name become one.
pub fn join(meshes: &[Mesh], tolerance: f64) -> Result<(Mesh, usize)> {
    let mut b = Builder::default();
    let mut same = Same { size: tolerance.max(1e-300), boxes: HashMap::new() };
    let mut before = 0;
    for mesh in meshes {
        let on_boundary: HashSet<u32> =
            (mesh.n_internal()..mesh.faces.len()).flat_map(|f| mesh.faces[f].iter().copied()).collect();
        let mut number = Vec::with_capacity(mesh.points.len());
        let mut new = vec![];
        for (i, p) in mesh.points.iter().enumerate() {
            let edge = on_boundary.contains(&(i as u32));
            let n = match if edge { same.find(&b.points, *p) } else { None } {
                Some(n) => n,
                None => {
                    let n = b.point(*p);
                    if edge {
                        new.push((*p, n));
                    }
                    n
                }
            };
            number.push(n);
        }
        // Only now, so that a mesh is never folded onto itself
        for (p, n) in new {
            same.add(p, n);
        }
        let to: Vec<usize> = mesh
            .patches
            .iter()
            .map(|p| {
                b.patches.iter().position(|q| q.name == p.name).unwrap_or_else(|| {
                    b.patches.push(p.clone());
                    b.patches.len() - 1
                })
            })
            .collect();
        for (i, p) in mesh.patches.iter().enumerate() {
            for f in p.start..p.start + p.size {
                let f: Vec<u32> = mesh.faces[f].iter().map(|p| number[*p as usize]).collect();
                b.boundary(&f, to[i]);
            }
        }
        let first = b.cells.len() as u32;
        for cell in mesh.cells() {
            let faces = outward(mesh, &cell);
            b.cells.push(faces.into_iter().map(|f| f.into_iter().map(|p| number[p as usize]).collect()).collect());
        }
        for (name, cells) in &mesh.cell_zones {
            b.cell_zones.entry(name.clone()).or_default().extend(cells.iter().map(|c| c + first));
        }
        before += mesh.n_internal();
    }
    let mesh = b.finish()?;
    let joined = mesh.n_internal() - before;
    Ok((mesh, joined))
}

/// How thick each new layer is: `total` thickness in `n` layers growing by `ratio`, as distances from the start.
pub fn grading(n: usize, ratio: f64, total: f64) -> Vec<f64> {
    let sum: f64 = (0..n).map(|i| ratio.powi(i as i32)).sum();
    let mut at = 0.0;
    (0..n)
        .map(|i| {
            at += ratio.powi(i as i32) / sum * total;
            at
        })
        .collect()
}

/// Add layers of cells on a patch. They go straight along `along`, or outwards along the patch's own normals.
/// The patch moves to the new end; the new sides join the patches next to it.
pub fn extrude(mesh: &Mesh, patch: usize, at: &[f64], along: Option<V3>) -> Result<Mesh> {
    if at.is_empty() || at[0] <= 0.0 {
        return Err("Extruding needs a thickness above zero and at least one layer".into());
    }
    let p = &mesh.patches[patch];
    let here: Vec<usize> = (p.start..p.start + p.size).collect();
    if here.is_empty() {
        return Err(format!("Patch {} has no faces", p.name));
    }
    let mut b = Builder::from(mesh);
    for (i, q) in mesh.patches.iter().enumerate() {
        if i != patch {
            for f in q.start..q.start + q.size {
                b.boundary(&mesh.faces[f], i);
            }
        }
    }
    let mut normals: HashMap<u32, Vec<V3>> = HashMap::new();
    for f in &here {
        let n = unit(face_geometry(&mesh.points, &mesh.faces[*f]).1);
        for q in &mesh.faces[*f] {
            normals.entry(*q).or_default().push(n);
        }
    }
    let mut level: Vec<HashMap<u32, u32>> = vec![normals.keys().map(|k| (*k, *k)).collect()];
    let mut order: Vec<u32> = normals.keys().copied().collect();
    order.sort_unstable();
    let way: HashMap<u32, V3> = order
        .iter()
        .map(|q| {
            let list = &normals[q];
            let v = match along {
                Some(v) => unit(v),
                None => {
                    // Lengthened at corners, so that every face moves by the full thickness
                    let n = unit(list.iter().fold([0.0; 3], |s, x| add(s, *x)));
                    let least = list.iter().map(|x| dot(*x, n)).fold(1.0, f64::min);
                    mul(n, 1.0 / least.max(0.3))
                }
            };
            (*q, v)
        })
        .collect();
    for d in at {
        let new =
            order.iter().map(|q| (*q, b.point(add(mesh.points[*q as usize], mul(way[q], *d))))).collect();
        level.push(new);
    }
    // The patch across each outer edge of this one
    let mut uses: HashMap<(u32, u32), u32> = HashMap::new();
    for f in &here {
        for (a, c) in edges(&mesh.faces[*f]) {
            *uses.entry((a.min(c), a.max(c))).or_default() += 1;
        }
    }
    let mut beside: HashMap<(u32, u32), usize> = HashMap::new();
    for (i, q) in mesh.patches.iter().enumerate() {
        if i != patch {
            for f in q.start..q.start + q.size {
                for (a, c) in edges(&mesh.faces[f]) {
                    let e = (a.min(c), a.max(c));
                    if uses.contains_key(&e) {
                        beside.entry(e).or_insert(i);
                    }
                }
            }
        }
    }
    b.cells = mesh.cells().iter().map(|c| outward(mesh, c)).collect();
    for f in &here {
        let f = &mesh.faces[*f];
        for l in 0..at.len() {
            let (low, high) = (&level[l], &level[l + 1]);
            let mut cell = vec![
                reversed(&f.iter().map(|q| low[q]).collect::<Vec<_>>()),
                f.iter().map(|q| high[q]).collect::<Vec<_>>(),
            ];
            for (a, c) in edges(f) {
                let side = vec![low[&a], low[&c], high[&c], high[&a]];
                let e = (a.min(c), a.max(c));
                if uses[&e] == 1 {
                    let to = beside.get(&e).copied().unwrap_or(patch);
                    b.boundary(&side, to);
                }
                cell.push(side);
            }
            if l + 1 == at.len() {
                b.boundary(&cell[1], patch);
            }
            b.cells.push(cell);
        }
    }
    b.finish()
}

fn edges(f: &[u32]) -> impl Iterator<Item = (u32, u32)> + '_ {
    (0..f.len()).map(|i| (f[i], f[(i + 1) % f.len()]))
}

/// Give every boundary face a new patch: `to[i]` for boundary face i, in the list `patches`.
pub fn reassign(mesh: &Mesh, patches: Vec<Patch>, to: &[usize]) -> Mesh {
    let inner = mesh.n_internal();
    let mut order: Vec<usize> = (0..to.len()).collect();
    order.sort_by_key(|i| (to[*i], *i));
    let mut new = Mesh { faces: Faces::new(), owner: mesh.owner[..inner].to_vec(), ..mesh.clone() };
    for f in 0..inner {
        new.faces.push(&mesh.faces[f]);
    }
    let mut number: Vec<u32> = (0..mesh.faces.len() as u32).collect();
    new.patches = patches.into_iter().map(|p| Patch { size: 0, start: 0, ..p }).collect();
    for i in order {
        number[inner + i] = new.faces.len() as u32;
        new.patches[to[i]].size += 1;
        new.faces.push(&mesh.faces[inner + i]);
        new.owner.push(mesh.owner[inner + i]);
    }
    let mut at = inner;
    for p in &mut new.patches {
        p.start = at;
        at += p.size;
    }
    for zone in new.face_zones.values_mut() {
        for f in zone.iter_mut() {
            f.0 = number[f.0 as usize];
        }
        zone.sort_unstable();
    }
    new
}

fn patch_list(mesh: &Mesh) -> Vec<usize> {
    let mut to = vec![];
    for (i, p) in mesh.patches.iter().enumerate() {
        to.extend(std::iter::repeat(i).take(p.size));
    }
    to
}

/// Several patches into one. The first keeps its place and type.
pub fn merge_patches(mesh: &Mesh, names: &[&str], into: &str) -> Result<Mesh> {
    let ids: Vec<usize> = names.iter().map(|n| mesh.patch(n)).collect::<Result<_>>()?;
    let mut patches = mesh.patches.clone();
    patches[ids[0]].name = into.into();
    let to = patch_list(mesh).into_iter().map(|p| if ids.contains(&p) { ids[0] } else { p }).collect::<Vec<_>>();
    let mut new = reassign(mesh, patches, &to);
    let mut i = 0;
    new.patches.retain(|_| {
        i += 1;
        i - 1 == ids[0] || !ids.contains(&(i - 1))
    });
    Ok(new)
}

/// Divide a patch where its faces meet at more than an angle. The largest piece keeps the name.
pub fn split_by_angle(mesh: &Mesh, patch: usize, degrees: f64) -> Mesh {
    let p = mesh.patches[patch].clone();
    let normal: Vec<V3> =
        (p.start..p.start + p.size).map(|f| unit(face_geometry(&mesh.points, &mesh.faces[f]).1)).collect();
    let mut at_edge: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for i in 0..p.size {
        for (a, b) in edges(&mesh.faces[p.start + i]) {
            at_edge.entry((a.min(b), a.max(b))).or_default().push(i);
        }
    }
    let least = degrees.to_radians().cos();
    let mut piece = vec![usize::MAX; p.size];
    let mut sizes = vec![];
    for seed in 0..p.size {
        if piece[seed] != usize::MAX {
            continue;
        }
        let n = sizes.len();
        sizes.push(0);
        piece[seed] = n;
        let mut front = vec![seed];
        while let Some(i) = front.pop() {
            sizes[n] += 1;
            for (a, b) in edges(&mesh.faces[p.start + i]) {
                for j in &at_edge[&(a.min(b), a.max(b))] {
                    if piece[*j] == usize::MAX && dot(normal[i], normal[*j]) >= least {
                        piece[*j] = n;
                        front.push(*j);
                    }
                }
            }
        }
    }
    let mut rank: Vec<usize> = (0..sizes.len()).collect();
    rank.sort_by_key(|i| (std::cmp::Reverse(sizes[*i]), *i));
    let mut patches = mesh.patches.clone();
    let mut target = vec![patch; sizes.len()];
    for (k, i) in rank.iter().enumerate().skip(1) {
        target[*i] = patches.len();
        patches.push(Patch { name: format!("{}_{}", p.name, k + 1), ..p.clone() });
    }
    let mut to = patch_list(mesh);
    let first = p.start - mesh.n_internal();
    for i in 0..p.size {
        to[first + i] = target[piece[i]];
    }
    reassign(mesh, patches, &to)
}

/// Move the faces of a patch that pass a test to another patch, made if it is not there.
pub fn split_where(mesh: &Mesh, patch: usize, name: &str, test: impl Fn(V3) -> bool) -> (Mesh, usize) {
    let mut patches = mesh.patches.clone();
    let target = patches.iter().position(|p| p.name == name).unwrap_or_else(|| {
        patches.push(Patch { name: name.into(), ..patches[patch].clone() });
        patches.len() - 1
    });
    let mut to = patch_list(mesh);
    let mut n = 0;
    let first = mesh.patches[patch].start;
    for f in first..first + mesh.patches[patch].size {
        if test(face_geometry(&mesh.points, &mesh.faces[f]).0) {
            to[f - mesh.n_internal()] = target;
            n += 1;
        }
    }
    (reassign(mesh, patches, &to), n)
}

/// Turn inner faces into a wall of no thickness, or an interface: each becomes one face on either side. With
/// `apart` the two sides also get their own points, except where the wall ends inside the mesh.
pub fn open_faces(mesh: &Mesh, zone: &[(u32, bool)], names: (&str, &str), kind: &str, apart: bool) -> Result<Mesh> {
    let opened: HashMap<u32, bool> = zone.iter().copied().filter(|f| (f.0 as usize) < mesh.n_internal()).collect();
    if opened.is_empty() {
        return Err("None of the faces are inside the mesh".into());
    }
    let mut b = Builder::from(mesh);
    let add_patch = |b: &mut Builder, name: &str| {
        b.patches.iter().position(|p| p.name == name).unwrap_or_else(|| {
            b.patches.push(Patch { name: name.into(), kind: kind.into(), extra: vec![], start: 0, size: 0 });
            b.patches.len() - 1
        })
    };
    let (one, two) = (add_patch(&mut b, names.0), add_patch(&mut b, names.1));

    // Around each point of the wall, cells still joined by faces that stay closed keep one point between them
    let cells = mesh.cells();
    let mut touched: HashSet<u32> = HashSet::new();
    for f in opened.keys() {
        touched.extend(&mesh.faces[*f as usize]);
    }
    let mut around: HashMap<u32, Vec<u32>> = HashMap::new();
    let mut closed: HashMap<u32, Vec<(u32, u32)>> = HashMap::new();
    for (c, cell) in cells.iter().enumerate() {
        for (f, _) in cell {
            for p in &mesh.faces[*f as usize] {
                if touched.contains(p) {
                    around.entry(*p).or_default().push(c as u32);
                }
            }
        }
    }
    for f in 0..mesh.n_internal() {
        if !opened.contains_key(&(f as u32)) {
            for p in &mesh.faces[f] {
                if touched.contains(p) {
                    closed.entry(*p).or_default().push((mesh.owner[f], mesh.neighbour[f]));
                }
            }
        }
    }
    // Always split the points while matching faces, so that the two sides are told apart
    let mut own: HashMap<(u32, u32), u32> = HashMap::new();
    let mut original: HashMap<u32, u32> = HashMap::new();
    let mut points: Vec<u32> = touched.into_iter().collect();
    points.sort_unstable();
    for p in points {
        let mut list = around.remove(&p).unwrap_or_default();
        list.sort_unstable();
        list.dedup();
        let mut left: HashSet<u32> = list.iter().copied().collect();
        let mut first = true;
        for seed in list {
            if !left.remove(&seed) {
                continue;
            }
            let mut group = vec![seed];
            let mut i = 0;
            while i < group.len() {
                for (x, y) in closed.get(&p).into_iter().flatten() {
                    for (x, y) in [(x, y), (y, x)] {
                        if *x == group[i] && left.remove(y) {
                            group.push(*y);
                        }
                    }
                }
                i += 1;
            }
            let n = if first { p } else { b.point(mesh.points[p as usize]) };
            original.insert(n, p);
            first = false;
            for c in group {
                own.insert((c, p), n);
            }
        }
    }
    let mut lone = 0;
    for (c, cell) in cells.iter().enumerate() {
        let mut faces = vec![];
        for (f, out) in cell {
            let old = &mesh.faces[*f as usize];
            let mut new: Vec<u32> = old.iter().map(|p| *own.get(&(c as u32, *p)).unwrap_or(p)).collect();
            if let Some(flip) = opened.get(f) {
                b.boundary(&new, if *out != *flip { one } else { two });
                if new == old && !*out {
                    lone += 1;
                }
            } else if *f as usize >= mesh.n_internal() {
                b.boundary(&new, mesh.patch_of(*f as usize));
            }
            if !*out {
                new = reversed(&new);
            }
            faces.push(new);
        }
        b.cells.push(faces);
    }
    let _ = lone;
    let mut new = b.finish_split()?;
    if !apart {
        // Give the two sides their common points back
        let back: HashMap<[u64; 3], u32> = {
            let mut m = HashMap::new();
            for (i, p) in new.points.iter().enumerate() {
                m.entry(p.map(f64::to_bits)).or_insert(i as u32);
            }
            m
        };
        for p in &mut new.faces.points {
            *p = back[&new.points[*p as usize].map(f64::to_bits)];
        }
        drop_unused(&mut new);
    }
    Ok(new)
}

pub fn drop_unused(mesh: &mut Mesh) {
    let mut number = vec![u32::MAX; mesh.points.len()];
    let mut points = vec![];
    for p in &mut mesh.faces.points {
        let n = &mut number[*p as usize];
        if *n == u32::MAX {
            *n = points.len() as u32;
            points.push(mesh.points[*p as usize]);
        }
        *p = *n;
    }
    mesh.points = points;
}

/// Keep some of the cells. Faces that lose their neighbour go to a patch of the given name.
pub fn keep_cells(mesh: &Mesh, keep: &[bool], name: &str) -> Result<Mesh> {
    let mut b = Builder::from(mesh);
    let rest = b.patches.iter().position(|p| p.name == name).unwrap_or_else(|| {
        b.patches.push(Patch { name: name.into(), kind: "wall".into(), extra: vec![], start: 0, size: 0 });
        b.patches.len() - 1
    });
    let mut number = vec![u32::MAX; mesh.n_cells()];
    for (c, cell) in mesh.cells().iter().enumerate() {
        if !keep[c] {
            continue;
        }
        number[c] = b.cells.len() as u32;
        for (f, _) in cell {
            let i = *f as usize;
            if i >= mesh.n_internal() {
                b.boundary(&mesh.faces[i], mesh.patch_of(i));
            } else if keep[mesh.owner[i] as usize] != keep[mesh.neighbour[i] as usize] {
                b.boundary(&mesh.faces[i], rest);
            }
        }
        b.cells.push(outward(mesh, cell));
    }
    if b.cells.is_empty() {
        return Err("No cells would be left".into());
    }
    for zone in b.cell_zones.values_mut() {
        *zone = zone.iter().map(|c| number[*c as usize]).filter(|c| *c != u32::MAX).collect();
    }
    b.finish()
}
