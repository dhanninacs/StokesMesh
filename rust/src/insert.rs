//! One mesh put into another: a body with its layers, meshed by itself in a small volume of its own, in a mesh of
//! everything round it. The background's cells there are taken out with some room round them, and what is left open
//! between the two is filled with tetrahedra by Gmsh. The cells of both stay as they are, so a body can be put
//! elsewhere, turned, or put in many times, without being meshed again.
//!
//! This is what overset meshes are used for where the solver has no interpolation between meshes: the result is one
//! mesh whose faces all match.

use crate::fill::assemble::{Parts, PATCH};
use crate::fill::layers::{From, Front};
use crate::fill::tets::{Tets, FACE};
use crate::fill::{core, gmsh, par, volumes};
use crate::mesh::*;
use crate::surface::*;
use crate::vec3::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

pub struct Wish<'a> {
    /// The patch of the second mesh that is its outside, which is to vanish.
    pub outer: &'a str,
    /// A name for its cells.
    pub zone: Option<&'a str>,
    /// Cells of room between the two.
    pub room: f64,
    pub gmsh: &'a str,
}

/// Faces on the side of the opening, pointing out of their cells and into it, and the cell behind each.
struct Skin {
    faces: Vec<Vec<u32>>,
    cell: Vec<u32>,
}

pub fn insert(case: &Path, around: &Mesh, body: &Mesh, wish: &Wish) -> Result<(Mesh, String)> {
    let outer = body.patch(wish.outer)?;
    let patch = &body.patches[outer];
    if patch.size == 0 {
        return Err(format!("{} has no faces", wish.outer));
    }
    let outside = outline(body, patch)?;
    let mut said = String::new();
    // Where Gmsh cannot fill the opening it gets more room
    let mut last = String::new();
    for room in [wish.room, wish.room + 0.6, wish.room + 1.2] {
        let gone = opening(around, &outside, room)?;
        let count = gone.iter().filter(|g| **g).count();
        match put(case, around, body, outer, &gone, wish) {
            Ok((mesh, tets)) => {
                said += &format!("{count} cells taken out, {} put in, {tets} between them\n", body.n_cells());
                return Ok((mesh, said));
            }
            Err(e) => {
                said += &format!("{e}; trying again with more room\n");
                last = e;
            }
        }
    }
    Err(last)
}

/// The faces of `patch` in triangles, pointing out of the mesh. They have to be closed.
fn outline(mesh: &Mesh, patch: &Patch) -> Result<Surface> {
    let mut s = Surface { points: mesh.points.clone(), names: vec![patch.name.clone()], ..Default::default() };
    for f in patch.start..patch.start + patch.size {
        let f = &mesh.faces[f];
        for k in 1..f.len() - 1 {
            s.triangles.push([f[0], f[k], f[k + 1]]);
            s.solid.push(0);
        }
    }
    if let Some(e) = s.sides().chunk_by(same_edge).find(|e| e.len() % 2 == 1) {
        let p = s.points[e[0].0 as usize];
        return Err(format!(
            "{} is not closed at ({:.6} {:.6} {:.6}): it has to be the whole outside of the mesh that is put in",
            patch.name, p[0], p[1], p[2]
        ));
    }
    Ok(s)
}

/// The cells to take out: those in the way or too near, and more until the opening has a plain outside.
fn opening(mesh: &Mesh, outside: &Surface, room: f64) -> Result<Vec<bool>> {
    let g = mesh.geometry();
    let tree = Tree::new(outside);
    let (low, high) = bounds((0..outside.triangles.len()).flat_map(|t| outside.corners(t)));
    let long = |t: u32| {
        let [a, b, c] = outside.corners(t as usize);
        (dist(a, b) + dist(b, c) + dist(c, a)) / 3.0
    };
    let longest = (0..outside.triangles.len()).map(|t| long(t as u32)).fold(0.0, f64::max);
    let mut gone: Vec<bool> = par::map(g.cell_centre.len(), |c| {
        let (p, size) = (g.cell_centre[c], g.cell_volume[c].abs().cbrt());
        let reach = 0.7 * size + 0.8 * room * size.max(longest);
        if (0..3).any(|k| p[k] < low[k] - reach || p[k] > high[k] + reach) {
            return false;
        }
        tree.nearest(p, reach).is_some_and(|(t, _, d)| d < 0.7 * size + 0.8 * room * size.max(long(t))) || tree.winding(p) > 0.5
    });
    if !gone.contains(&true) {
        return Err("The mesh that is put in lies outside the other one".into());
    }
    let cells = mesh.cells();
    let mut of_point: HashMap<u32, Vec<u32>> = HashMap::new();
    for _ in 0..200 {
        if let Some(f) = (mesh.n_internal()..mesh.faces.len()).find(|f| gone[mesh.owner[*f] as usize]) {
            let (p, name) = (g.face_centre[f], &mesh.patches[mesh.patch_of(f)].name);
            return Err(format!(
                "There is no room beside {name} at ({:.6} {:.6} {:.6}): the mesh that is put in needs about {:.0} cells of the other \
                 one round it",
                p[0], p[1], p[2], room + 1.0
            ));
        }
        let mut more: HashSet<u32> = HashSet::new();
        let skin: Vec<usize> = (0..mesh.n_internal())
            .filter(|f| gone[mesh.owner[*f] as usize] != gone[mesh.neighbour[*f] as usize])
            .collect();
        let kept = |f: usize| if gone[mesh.owner[f] as usize] { mesh.neighbour[f] } else { mesh.owner[f] };
        // A cell that stands out into the opening
        let mut open: HashMap<u32, f64> = HashMap::new();
        for f in &skin {
            *open.entry(kept(*f)).or_default() += norm(g.face_area[*f]);
        }
        for (c, area) in open {
            let whole: f64 = cells[c as usize].iter().map(|(f, _)| norm(g.face_area[*f as usize])).sum();
            if area > 0.45 * whole {
                more.insert(c);
            }
        }
        // Edges with more than two faces, and points where the outside touches itself
        let mut at_edge: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
        let mut at_point: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (i, f) in skin.iter().enumerate() {
            let f = &mesh.faces[*f];
            for k in 0..f.len() {
                let (a, b) = (f[k], f[(k + 1) % f.len()]);
                at_edge.entry((a.min(b), a.max(b))).or_default().push(i);
                at_point.entry(a).or_default().push(i);
            }
        }
        let mut pinched: Vec<u32> = at_edge.iter().filter(|(_, l)| l.len() != 2).flat_map(|((a, b), _)| [*a, *b]).collect();
        for (p, faces) in &at_point {
            // One fan of faces from edge to edge
            let mut left: Vec<usize> = faces.clone();
            let mut todo = vec![left.pop().unwrap()];
            while let Some(i) = todo.pop() {
                let f = &mesh.faces[skin[i]];
                let k = f.iter().position(|q| q == p).unwrap();
                for q in [f[(k + 1) % f.len()], f[(k + f.len() - 1) % f.len()]] {
                    for j in &at_edge[&(*p.min(&q), *p.max(&q))] {
                        if let Some(n) = left.iter().position(|l| l == j) {
                            todo.push(left.swap_remove(n));
                        }
                    }
                }
            }
            if !left.is_empty() {
                pinched.push(*p);
            }
        }
        if !pinched.is_empty() {
            if of_point.is_empty() {
                for (c, cell) in cells.iter().enumerate() {
                    let mut own: Vec<u32> = cell.iter().flat_map(|(f, _)| mesh.faces[*f as usize].iter().copied()).collect();
                    own.sort_unstable();
                    own.dedup();
                    for p in own {
                        of_point.entry(p).or_default().push(c as u32);
                    }
                }
            }
            more.extend(pinched.iter().flat_map(|p| of_point[p].iter().copied()).filter(|c| !gone[*c as usize]));
        }
        if more.is_empty() {
            return Ok(gone);
        }
        for c in more {
            gone[c as usize] = true;
        }
    }
    Err("The opening has no plain outside: the background is too coarse there, or too uneven".into())
}

fn put(case: &Path, around: &Mesh, body: &Mesh, outer: usize, gone: &[bool], wish: &Wish) -> Result<(Mesh, usize)> {
    let mut number = vec![u32::MAX; gone.len()];
    let mut n = 0;
    for c in (0..gone.len()).filter(|c| !gone[*c]) {
        number[c] = n;
        n += 1;
    }
    let first_body = n;
    let first_tet = n as usize + body.n_cells();
    let mut points = around.points.clone();
    let shift = points.len() as u32;
    points.extend(&body.points);
    let of_body = |f: usize| -> Vec<u32> { body.faces[f].iter().map(|p| p + shift).collect() };

    // Both sides of the opening
    let mut skin = Skin { faces: vec![], cell: vec![] };
    let mut parts = Parts::default();
    for f in 0..around.faces.len() {
        let own = around.owner[f] as usize;
        let face = &around.faces[f];
        match around.neighbour.get(f).map(|c| *c as usize) {
            Some(other) => match (gone[own], gone[other]) {
                (false, false) => parts.face(face, number[own], number[other]),
                (false, true) => {
                    skin.faces.push(face.to_vec());
                    skin.cell.push(number[own]);
                }
                (true, false) => {
                    skin.faces.push(face.iter().rev().copied().collect());
                    skin.cell.push(number[other]);
                }
                _ => {}
            },
            None => parts.face(face, number[own], PATCH | around.patch_of(f) as u32),
        }
    }
    let mut patches = around.patches.clone();
    let to: Vec<u32> = body
        .patches
        .iter()
        .enumerate()
        .map(|(i, p)| {
            if i == outer {
                return u32::MAX;
            }
            let same = patches.iter().position(|q| q.name == p.name);
            same.unwrap_or_else(|| {
                patches.push(p.clone());
                patches.len() - 1
            }) as u32
        })
        .collect();
    for f in 0..body.n_internal() {
        parts.face(&of_body(f), first_body + body.owner[f], first_body + body.neighbour[f]);
    }
    for (i, p) in body.patches.iter().enumerate() {
        for f in p.start..p.start + p.size {
            let cell = first_body + body.owner[f];
            if i == outer {
                skin.faces.push(of_body(f));
                skin.cell.push(cell);
            } else {
                parts.face(&of_body(f), cell, PATCH | to[i]);
            }
        }
    }

    let (triangles, behind, nudge) = triangles(&skin, &points);
    let from = behind.iter().map(|c| From::Core(*c)).collect();
    let front = Front { points: points.clone(), triangles, from, ..Front::empty() };
    let (shells, volumes) = volumes(&front)?;
    let made = gmsh::fill(&case.join("constant/fill"), wish.gmsh, &mut points, &shells, &volumes, &nudge, None)?;
    let mut seen = points.clone();
    for (p, by) in &nudge {
        seen[*p as usize] = add(seen[*p as usize], *by);
    }
    let tets = Tets::new(&seen, made, &front.triangles)?;
    for (i, corners) in tets.corners.iter().enumerate() {
        for k in 0..4 {
            let f = FACE[k].map(|c| corners[c]);
            let other = tets.near[i][k];
            let me = (first_tet + i) as u32;
            if other & PATCH != 0 {
                parts.face(&f, me, behind[(other & !PATCH) as usize]);
            } else if other > i as u32 {
                parts.face(&f, me, first_tet as u32 + other);
            }
        }
    }
    let (mut mesh, fresh) = parts.finish_numbered(points, first_tet + tets.corners.len(), patches);
    let mut zones: BTreeMap<String, Vec<u32>> = BTreeMap::new();
    for (name, list) in &around.cell_zones {
        let left = list.iter().filter(|c| !gone[**c as usize]).map(|c| fresh[number[*c as usize] as usize]);
        zones.entry(name.clone()).or_default().extend(left);
    }
    for (name, list) in &body.cell_zones {
        zones.entry(name.clone()).or_default().extend(list.iter().map(|c| fresh[(first_body + c) as usize]));
    }
    if let Some(name) = wish.zone {
        zones.entry(name.into()).or_default().extend((0..body.n_cells() as u32).map(|c| fresh[(first_body + c) as usize]));
    }
    for list in zones.values_mut() {
        list.sort_unstable();
        list.dedup();
    }
    mesh.cell_zones = zones;
    Ok((mesh, tets.corners.len()))
}

/// The skin in triangles that point out of the opening, the cell behind each, and tiny moves of its points into the
/// opening that make the diagonals chosen here the ones Gmsh has as well (see `core::Core::nudge`).
#[allow(clippy::type_complexity)]
fn triangles(skin: &Skin, points: &[V3]) -> (Vec<[u32; 3]>, Vec<u32>, Vec<(u32, V3)>) {
    // How far each point stands out: of every square one diagonal's ends more than the other's
    let mut high: HashMap<u32, u32> = HashMap::new();
    for p in skin.faces.iter().filter(|f| f.len() > 3).flatten() {
        high.insert(*p, 1 + (*p).wrapping_mul(2_654_435_769) >> 28);
    }
    for _ in 0..50 {
        let mut even = 0;
        for f in skin.faces.iter().filter(|f| f.len() == 4) {
            if high[&f[0]] + high[&f[2]] == high[&f[1]] + high[&f[3]] {
                even += 1;
                *high.get_mut(&f[even % 4]).unwrap() += 1;
            }
        }
        if even == 0 {
            break;
        }
    }
    let mut way: BTreeMap<u32, (V3, f64)> = BTreeMap::new();
    let (mut out, mut behind) = (vec![], vec![]);
    for (f, cell) in skin.faces.iter().zip(&skin.cell) {
        if f.len() > 3 {
            let into = unit(face_geometry(points, f).1);
            let size = (0..f.len()).map(|k| dist(points[f[k] as usize], points[f[(k + 1) % f.len()] as usize])).fold(f64::MAX, f64::min);
            for p in f {
                let w = way.entry(*p).or_insert(([0.0; 3], f64::MAX));
                *w = (add(w.0, into), w.1.min(size));
            }
        }
        let back: Vec<u32> = f.iter().rev().copied().collect();
        let stand: Vec<u32> = back.iter().map(|p| high.get(p).copied().unwrap_or(0)).collect();
        for t in core::cut(&back, points, &stand) {
            out.push(t);
            behind.push(*cell);
        }
    }
    let nudge = way.into_iter().map(|(p, (to, size))| (p, mul(unit(to), 1e-3 * size * high[&p] as f64))).filter(|x| x.1 != [0.0; 3]).collect();
    (out, behind, nudge)
}
