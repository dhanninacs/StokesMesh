//! A volume mesh built up from a surface mesh that stays as it is: layers, then what fills the rest.

pub mod assemble;
pub mod bodies;
pub mod core;
pub mod dual;
pub mod gmsh;
pub mod layers;
pub mod par;
pub mod tets;

use crate::improve::{improve, Limits};
use crate::mesh::*;
use crate::skin::folds;
use crate::surface::*;
use crate::vec3::*;
use assemble::{Parts, PATCH};
use layers::{Edge, From, Front};
use std::collections::HashSet;
use std::path::Path;
use std::time::Instant;
use tets::{Tets, FACE};

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum With {
    Tetrahedra,
    /// Cubes inside, tetrahedra between them and the surface.
    Hexcore,
    Polyhedra,
    /// Cubes inside, polyhedra between them and the surface.
    PolyHexcore,
}

pub struct Wish {
    pub with: With,
    pub layers: Option<layers::Wish>,
    pub gmsh: String,
    /// The type each solid's patch gets.
    pub kinds: Vec<String>,
    /// Solids another body is filled from as well: their faces have to come out the same from both sides.
    pub shared: Vec<bool>,
    pub core: core::Wish,
    /// Move points where cells are worse than this.
    pub repair: Option<Limits>,
}

/// The front's pieces as shells, and the volumes they enclose.
fn volumes(front: &Front) -> Result<(Vec<gmsh::Shell>, Vec<gmsh::Volume>)> {
    let whole = Surface {
        points: front.points.clone(),
        triangles: front.triangles.clone(),
        solid: vec![0; front.triangles.len()],
        names: vec![String::new()],
    };
    let (count, piece) = whole.pieces();
    let mut shells: Vec<Surface> = (0..count).map(|_| Surface { points: whole.points.clone(), ..Default::default() }).collect();
    for (t, p) in piece.iter().enumerate() {
        shells[*p as usize].triangles.push(whole.triangles[t]);
        shells[*p as usize].solid.push(0);
    }
    let size: Vec<f64> = shells.iter().map(Surface::volume).collect();
    let (outer, holes): (Vec<usize>, Vec<usize>) = (0..size.len()).partition(|i| size[*i] > 0.0);
    let at = |hole: usize| whole.points[shells[hole].triangles[0][0] as usize];
    // The smallest outer shell round each hole
    let mut round: Vec<Option<usize>> = vec![None; holes.len()];
    for i in outer.iter().filter(|_| !holes.is_empty()) {
        let tree = Tree::new(&shells[*i]);
        for (hole, best) in holes.iter().zip(&mut round) {
            if best.is_none_or(|b| size[*i] < size[b]) && tree.winding(at(*hole)) > 0.5 {
                *best = Some(*i);
            }
        }
    }
    let mut out: Vec<gmsh::Volume> = outer.iter().map(|i| gmsh::Volume { outer: *i, holes: vec![] }).collect();
    for (hole, best) in holes.iter().zip(round) {
        let p = at(*hole);
        let best = best.ok_or(format!("Part of the surface faces the wrong way at ({:.6} {:.6} {:.6})", p[0], p[1], p[2]))?;
        out.iter_mut().find(|o| o.outer == best).unwrap().holes.push(*hole);
    }
    if out.is_empty() {
        return Err("The surface encloses nothing. Try surface-orient".into());
    }
    Ok((shells.into_iter().map(|s| gmsh::Shell { triangles: s.triangles }).collect(), out))
}

/// The surface mesh by itself, as the outside of a single cell: a mesh that every viewer of OpenFOAM's can show.
pub fn only_surface(surface: &Surface, kinds: &[String]) -> Mesh {
    let mut parts = Parts::default();
    for (t, s) in surface.triangles.iter().zip(&surface.solid) {
        parts.face(t, 0, PATCH | s);
    }
    parts.finish(surface.points.clone(), 1, patches(surface, kinds))
}

fn patches(surface: &Surface, kinds: &[String]) -> Vec<Patch> {
    let named = surface.names.iter().zip(kinds);
    named.map(|(n, k)| Patch { name: n.clone(), kind: k.clone(), extra: vec![], start: 0, size: 0 }).collect()
}

pub fn fill(case: &Path, surface: &Surface, wish: &Wish) -> Result<(Mesh, String)> {
    fill_from(case, surface, grow(surface, wish)?, &HashSet::new(), wish)
}

/// What is left to fill once the layers are there.
pub fn grow(surface: &Surface, wish: &Wish) -> Result<Front> {
    let open = surface.sides().chunk_by(same_edge).filter(|e| e.len() == 1).count();
    if open > 0 {
        return Err(format!("The surface mesh is not closed: {open} open edges. See surface-check and surface-wrap"));
    }
    for (what, list) in [("pass through", crossing(surface)), ("lie folded onto", folds(surface))] {
        if let Some((t, _)) = list.first() {
            let p = mean(surface.corners(*t as usize));
            return Err(format!(
                "Triangles of the surface mesh {what} each other in {} places, first at ({:.6} {:.6} {:.6}). \
                 surface-remesh with a shorter --length, or surface-pinch, can settle that",
                list.len(), p[0], p[1], p[2]
            ));
        }
    }
    match &wish.layers {
        Some(l) => layers::grow(surface, l),
        None => Ok(layers::none(surface)),
    }
}

/// `cut` are edges of shared walls where the layers of the body behind end, which divide its polyhedra there.
fn fill_from(case: &Path, surface: &Surface, grown: Front, cut: &HashSet<Edge>, wish: &Wish) -> Result<(Mesh, String)> {
    let start = Instant::now();
    let mut said = String::new();
    let mut lap = start;
    let mut time = |said: &mut String, what: &str| {
        *said += &format!("  {what:<28} {:.2} s\n", lap.elapsed().as_secs_f64());
        lap = Instant::now();
    };
    let cubes = matches!(wish.with, With::Hexcore | With::PolyHexcore);
    // Where Gmsh cannot fill the space round the cubes, they get more room, and then there are none
    let mut tries = if cubes { vec![Some(wish.core.rows), Some(wish.core.rows + 1.5), None] } else { vec![None] }.into_iter();
    let (tets, front, core, mut points) = loop {
        let rows = tries.next().unwrap();
        let mut front = Front { points: grown.points.clone(), triangles: grown.triangles.clone(), from: grown.from.clone(), ..Front::empty() };
        let mut core = None;
        if let Some(rows) = rows {
            let inside = Surface {
                points: front.points.clone(),
                triangles: front.triangles.clone(),
                solid: vec![0; front.triangles.len()],
                names: vec![String::new()],
            };
            core = core::fill(&inside, &core::Wish { rows, ..wish.core }, &mut front.points);
            if let Some(c) = &core {
                front.triangles.extend(&c.triangles);
                front.from.extend(c.polygon.iter().map(|q| From::Core(*q)));
            }
            time(&mut said, "cubes");
        }
        let (shells, volumes) = volumes(&front)?;
        let mut points = front.points.clone();
        let nudge = core.as_ref().map_or(&[][..], |c| &c.nudge);
        let made = gmsh::fill(&case.join("constant/fill"), &wish.gmsh, &mut points, &shells, &volumes, nudge, None);
        time(&mut said, "filling");
        // Which way round a cell is depends on where Gmsh had its corners
        let mut seen = points.clone();
        for (p, by) in nudge {
            seen[*p as usize] = add(seen[*p as usize], *by);
        }
        match made.and_then(|made| Tets::new(&seen, made, &front.triangles)) {
            Ok(tets) => break (tets, front, core, points),
            Err(e) if tries.len() == 0 => return Err(e),
            Err(e) => said += &format!("  {e}; trying again with {}\n", if tries.len() == 1 { "no cubes" } else { "more room" }),
        }
    };
    let front = Front { layers: grown.layers, rims: grown.rims, ..front };
    let (mut parts, mut cells) = match wish.with {
        With::Tetrahedra | With::Hexcore => tetrahedra(&tets, &front, core.as_ref()),
        With::Polyhedra | With::PolyHexcore => dual::polyhedra(&tets, &front, core.as_ref(), &mut points, 30.0, &wish.shared, cut),
    };
    if let Some(c) = core.filter(|_| wish.with == With::Hexcore) {
        let mut inner = c.inner;
        for s in &mut inner.sides {
            *s = (s.0 + cells as u32, s.1 + cells as u32);
        }
        parts.append(inner);
        cells += c.cells;
    }
    let mesh = parts.finish(points, cells, patches(surface, &wish.kinds));
    time(&mut said, "putting together");
    let mesh = match wish.repair {
        Some(limits) => {
            // Polyhedra have small faces that are as they should be
            let small = matches!(wish.with, With::Polyhedra | With::PolyHexcore);
            let limits = Limits { pyramid: if small { 1e-3 * limits.pyramid } else { limits.pyramid }, ..limits };
            let held: Vec<&String> = surface.names.iter().zip(&wish.shared).filter(|x| *x.1).map(|x| x.0).collect();
            let done = improve(&mesh, limits, 12, |p| held.contains(&&p.name));
            time(&mut said, "repairs");
            said += &format!("  {} faces over the limits before, {} after\n", done.bad_before, done.bad_after);
            done.mesh
        }
        None => mesh,
    };
    said += &format!("  {:<28} {:.2} s\n", "in all", start.elapsed().as_secs_f64());
    Ok((mesh, said))
}

/// Prisms in the layers and tetrahedra in the rest, with their faces towards the cubes.
fn tetrahedra(tets: &Tets, front: &Front, core: Option<&core::Core>) -> (Parts, usize) {
    let n = tets.corners.len();
    let count = front.layers.as_ref().map_or(0, |l| l.columns[0].len() - 1);
    let cubes = n + front.layers.as_ref().map_or(0, |l| l.triangles.len() * count);
    let prism = |j: usize, k: usize| (n + j * count + k) as u32;
    let mut parts = Parts::default();
    for part in par::ranges(n, 1024, |r| {
        let mut parts = Parts::default();
        for i in r {
            for k in 0..4 {
                let f = FACE[k].map(|c| tets.corners[i][c]);
                let o = tets.near[i][k];
                if o & PATCH != 0 {
                    let into = match front.from[(o & !PATCH) as usize] {
                        From::Patch(p) => PATCH | p,
                        From::Layer(j) => prism(j as usize, count - 1),
                        From::Core(q) => cubes as u32 + core.unwrap().cell[q as usize],
                    };
                    parts.face(&f, i as u32, into);
                } else if o > i as u32 {
                    parts.face(&f, i as u32, o);
                }
            }
        }
        parts
    }) {
        parts.append(part);
    }
    let Some(l) = &front.layers else { return (parts, n) };
    // The prisms next to each other, and sides on the opening the layers slide along
    let quad = |a: u32, b: u32, k: usize| {
        let (a, b) = (&l.columns[a as usize], &l.columns[b as usize]);
        [a[k], b[k], b[k + 1], a[k + 1]]
    };
    let mut sides: Vec<Side> = vec![];
    for (j, t) in l.triangles.iter().enumerate() {
        for e in 0..3 {
            let (a, b) = (t[e], t[(e + 1) % 3]);
            sides.push((a.min(b), a.max(b), j as u32, a < b));
        }
    }
    par::sort(&mut sides);
    // For each side the triangle before it that has it as well
    let mut other = vec![[u32::MAX; 3]; l.triangles.len()];
    let mut rims: Vec<(u32, u32, u32)> = vec![];
    for list in sides.chunk_by(same_edge) {
        let mut open: Vec<&Side> = vec![];
        for s in list {
            if let Some(i) = open.iter().position(|o| o.3 != s.3) {
                let t = l.triangles[s.2 as usize];
                let (a, b) = if s.3 { (s.0, s.1) } else { (s.1, s.0) };
                let e = (0..3).find(|e| (t[*e], t[(e + 1) % 3]) == (a, b)).unwrap();
                other[s.2 as usize][e] = open.remove(i).2;
            } else {
                open.push(s);
            }
        }
        rims.extend(open.iter().map(|s| if s.3 { (s.2, s.0, s.1) } else { (s.2, s.1, s.0) }));
    }
    for part in par::ranges(l.triangles.len(), 256, |r| {
        let mut parts = Parts::default();
        for j in r {
            let t = l.triangles[j];
            for k in 0..count {
                let into = if k == 0 { PATCH | l.patch[j] } else { prism(j, k - 1) };
                parts.face(&t.map(|c| l.columns[c as usize][k]), prism(j, k), into);
            }
            for e in (0..3).filter(|e| other[j][*e] != u32::MAX) {
                for k in 0..count {
                    // Seen from outside the wall is at the bottom and runs the other way
                    parts.face(&quad(t[(e + 1) % 3], t[e], k), prism(j, k), prism(other[j][e] as usize, k));
                }
            }
        }
        parts
    }) {
        parts.append(part);
    }
    for (j, a, b) in rims {
        let p = [a, b].map(|c| *l.columns[c as usize].last().unwrap());
        let Some(patch) = front.rim(p[0], p[1]) else { continue };
        for k in 0..count {
            parts.face(&quad(b, a, k), prism(j as usize, k), PATCH | patch);
        }
    }
    (parts, n + l.triangles.len() * count)
}
