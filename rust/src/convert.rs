//! Changing what kinds of cells a mesh is made of.

use crate::build::*;
use crate::mesh::*;
use crate::vec3::*;
use std::collections::HashMap;

/// Tetrahedron, pyramid, prism or hexahedron, told by the corners of its faces.
pub fn standard(faces: &[Vec<u32>]) -> Option<&'static str> {
    let (mut three, mut four) = (0, 0);
    for f in faces {
        match f.len() {
            3 => three += 1,
            4 => four += 1,
            _ => return None,
        }
    }
    let mut points: Vec<u32> = faces.concat();
    points.sort_unstable();
    points.dedup();
    match (three, four, points.len()) {
        (4, 0, 4) => Some("tetrahedron"),
        (4, 1, 5) => Some("pyramid"),
        (2, 3, 6) => Some("prism"),
        (0, 6, 8) => Some("hexahedron"),
        _ => None,
    }
}

pub fn count_shapes(mesh: &Mesh) -> Vec<(&'static str, usize)> {
    let mut n = [0; 5];
    let names = ["hexahedron", "prism", "pyramid", "tetrahedron", "polyhedron"];
    for cell in mesh.cells() {
        let shape = standard(&outward(mesh, &cell)).unwrap_or("polyhedron");
        n[names.iter().position(|x| *x == shape).unwrap()] += 1;
    }
    names.into_iter().zip(n).collect()
}

/// A point that sees every triangle of the cell from the inside, as far from the nearest one as can be found.
pub fn middle_of(points: &[V3], faces: &[Vec<u32>], start: V3) -> (V3, f64) {
    let planes: Vec<(V3, V3)> = faces
        .iter()
        .map(|f| {
            let (c, a) = face_geometry(points, f);
            (c, unit(a))
        })
        .collect();
    let worst = |p: V3| {
        planes.iter().map(|(c, n)| (dot(*n, sub(*c, p)), *n)).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap()
    };
    let (mut p, (mut depth, mut n)) = (start, worst(start));
    let mut step = depth.abs().max(1e-3 * planes.iter().map(|(c, _)| dist(*c, start)).fold(0.0, f64::max));
    for _ in 0..200 {
        let q = sub(p, mul(n, step));
        let (d, m) = worst(q);
        if d > depth {
            (p, depth, n) = (q, d, m);
        } else {
            step *= 0.7;
        }
    }
    (p, depth)
}

/// Cut the marked cells, and every other cell with a face that has to be cut, into tetrahedra and pyramids.
/// With `all_triangles` the quadrilaterals between two marked cells are cut too, which leaves only tetrahedra there.
pub fn cut_cells(mesh: &Mesh, marked: &[bool], all_triangles: bool) -> Result<Mesh> {
    let cells = mesh.cells();
    let mut cut: Vec<bool> = marked.to_vec();
    for (c, cell) in cells.iter().enumerate() {
        cut[c] |= standard(&outward(mesh, cell)).is_none();
    }
    let geometry = mesh.geometry();
    let mut b = Builder::from(mesh);
    b.cell_zones.clear();
    let mut pieces: Vec<Vec<Vec<u32>>> = Vec::with_capacity(mesh.faces.len());
    let mut kept = 0;
    for (i, f) in mesh.faces.iter().enumerate() {
        let sides = [Some(mesh.owner[i]), mesh.neighbour.get(i).copied()];
        let ours = sides.iter().flatten().all(|c| marked[*c as usize]);
        // A face has to be cut when it has more than four sides, and may be when nothing next to it minds
        let new = if f.len() > 4 {
            let m = b.point(geometry.face_centre[i]);
            (0..f.len()).map(|k| vec![f[k], f[(k + 1) % f.len()], m]).collect()
        } else if f.len() == 4 && all_triangles && ours {
            let at = |k: usize| mesh.points[f[k] as usize];
            if dist(at(0), at(2)) <= dist(at(1), at(3)) {
                vec![vec![f[0], f[1], f[2]], vec![f[0], f[2], f[3]]]
            } else {
                vec![vec![f[1], f[2], f[3]], vec![f[1], f[3], f[0]]]
            }
        } else {
            kept += 1;
            vec![f.to_vec()]
        };
        if i >= mesh.n_internal() {
            let patch = mesh.patch_of(i);
            for p in &new {
                b.boundary(p, patch);
            }
        }
        pieces.push(new);
    }
    let _ = kept;
    let mut poor = 0;
    let mut from = vec![];
    for (c, cell) in cells.iter().enumerate() {
        let faces: Vec<Vec<u32>> = cell
            .iter()
            .flat_map(|(f, out)| pieces[*f as usize].iter().map(|p| if *out { p.clone() } else { reversed(p) }))
            .collect();
        if !cut[c] || (standard(&faces) == Some("tetrahedron")) {
            b.cells.push(faces);
            from.push(c as u32);
            continue;
        }
        let (apex, depth) = middle_of(&b.points, &faces, geometry.cell_centre[c]);
        if depth <= 0.0 {
            poor += 1;
        }
        let apex = b.point(apex);
        for f in faces {
            let mut new = vec![f.clone()];
            for k in 0..f.len() {
                new.push(vec![f[(k + 1) % f.len()], f[k], apex]);
            }
            b.cells.push(new);
            from.push(c as u32);
        }
    }
    if poor > 0 {
        eprintln!("{poor} cells are not convex enough to be cut cleanly; check the mesh there");
    }
    b.cell_zones = carry(&mesh.cell_zones, &from);
    b.finish()
}

fn carry(
    zones: &std::collections::BTreeMap<String, Vec<u32>>,
    from: &[u32],
) -> std::collections::BTreeMap<String, Vec<u32>> {
    zones
        .iter()
        .map(|(name, cells)| {
            let inside: std::collections::HashSet<u32> = cells.iter().copied().collect();
            let new = from.iter().enumerate().filter(|(_, c)| inside.contains(c)).map(|(i, _)| i as u32).collect();
            (name.clone(), new)
        })
        .collect()
}

/// How many cells away from the given patches each cell is: 0 for the cells on them.
pub fn rows_from(mesh: &Mesh, patches: &[usize]) -> Vec<u32> {
    let mut row = vec![u32::MAX; mesh.n_cells()];
    let mut front = vec![];
    for p in patches {
        let p = &mesh.patches[*p];
        for f in p.start..p.start + p.size {
            let c = mesh.owner[f] as usize;
            if row[c] != 0 {
                row[c] = 0;
                front.push(c);
            }
        }
    }
    let mut next_to = vec![vec![]; mesh.n_cells()];
    for (a, b) in mesh.owner.iter().zip(&mesh.neighbour) {
        next_to[*a as usize].push(*b);
        next_to[*b as usize].push(*a);
    }
    let mut n = 0;
    while !front.is_empty() {
        n += 1;
        let mut next = vec![];
        for c in front {
            for d in &next_to[c] {
                if row[*d as usize] == u32::MAX {
                    row[*d as usize] = n;
                    next.push(*d as usize);
                }
            }
        }
        front = next;
    }
    row
}

/// Hexahedra in the middle and tetrahedra near the walls. The first `layers` rows stay as they are.
pub fn hex_core(mesh: &Mesh, walls: &[usize], rows: u32, layers: u32) -> Result<Mesh> {
    let marked: Vec<bool> = rows_from(mesh, walls).iter().map(|r| *r >= layers && *r < layers + rows).collect();
    cut_cells(mesh, &marked, true)
}

/// Only hexahedra: each corner of each cell becomes one. Every corner has to join exactly three faces of its cell;
/// where one does not, the whole mesh is cut into tetrahedra first.
pub fn all_hex(mesh: &Mesh) -> Result<Mesh> {
    let simple = |m: &Mesh| {
        m.cells().iter().all(|cell| {
            let mut n: HashMap<u32, u32> = HashMap::new();
            for (f, _) in cell {
                for p in &m.faces[*f as usize] {
                    *n.entry(*p).or_default() += 1;
                }
            }
            n.values().all(|x| *x == 3)
        })
    };
    let cut;
    let mesh = if simple(mesh) {
        mesh
    } else {
        println!("Some cells have corners with more than three faces: cutting into tetrahedra first");
        cut = cut_cells(mesh, &vec![true; mesh.n_cells()], true)?;
        if !simple(&cut) {
            return Err("The mesh could not be cut into tetrahedra".into());
        }
        &cut
    };
    let geometry = mesh.geometry();
    let mut b = Builder::from(mesh);
    b.cell_zones.clear();
    let mut middle: HashMap<(u32, u32), u32> = HashMap::new();
    let mut face_mid = vec![];
    for (i, f) in mesh.faces.iter().enumerate() {
        for k in 0..f.len() {
            let (p, q) = (f[k], f[(k + 1) % f.len()]);
            middle
                .entry((p.min(q), p.max(q)))
                .or_insert_with(|| b.point(mean([mesh.points[p as usize], mesh.points[q as usize]])));
        }
        face_mid.push(b.point(geometry.face_centre[i]));
        if i >= mesh.n_internal() {
            let patch = mesh.patch_of(i);
            for k in 0..f.len() {
                let quad = corner(f, k, &middle, face_mid[i]);
                b.boundary(&quad, patch);
            }
        }
    }
    let mut from = vec![];
    for (c, cell) in mesh.cells().iter().enumerate() {
        let centre = b.point(geometry.cell_centre[c]);
        let mut hexes: std::collections::BTreeMap<u32, Vec<Vec<u32>>> = Default::default();
        for (fi, out) in cell {
            let f = &mesh.faces[*fi as usize];
            let f = if *out { f.to_vec() } else { reversed(f) };
            for k in 0..f.len() {
                let q = corner(&f, k, &middle, face_mid[*fi as usize]);
                // The outer quadrilateral, and the inner one that starts at the edge leaving this corner
                let hex = hexes.entry(f[k]).or_default();
                hex.push(q.clone());
            }
        }
        for (_, outer) in hexes {
            let mut faces = outer.clone();
            // Each edge middle joins two face middles and the centre
            for q in &outer {
                let edge = q[1];
                let other = outer.iter().find(|r| r[3] == edge).ok_or("a cell is not closed")?;
                faces.push(vec![edge, other[2], centre, q[2]]);
            }
            b.cells.push(faces);
            from.push(c as u32);
        }
    }
    b.cell_zones = carry(&mesh.cell_zones, &from);
    b.finish()
}

/// Corner point, middle of the edge after it, middle of the face, middle of the edge before it.
fn corner(f: &[u32], k: usize, middle: &HashMap<(u32, u32), u32>, centre: u32) -> Vec<u32> {
    let n = f.len();
    let mid = |a: u32, b: u32| middle[&(a.min(b), a.max(b))];
    vec![f[k], mid(f[k], f[(k + 1) % n]), centre, mid(f[(k + n - 1) % n], f[k])]
}
