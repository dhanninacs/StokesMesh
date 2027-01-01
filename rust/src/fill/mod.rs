//! A volume mesh built up from a surface mesh that stays as it is: layers, then what fills the rest.

pub mod assemble;
pub mod bodies;
pub mod core;
pub mod dual;
pub mod gmsh;
pub mod layers;
pub mod own;
pub mod par;
pub mod ring;
pub mod space;
pub mod tets;

use crate::improve::sides::join_halves;
use crate::improve::{go_back, improve, improve_among, renew_flat, repair, round_last, total, unfit, Limits, Outcome};
use crate::mesh::*;
use crate::sizes::Sizes;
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
    /// Pairs of triangles that make a square carry hexahedra where there are layers.
    pub quads: bool,
    pub gmsh: String,
    pub filler: space::Filler,
    /// The type each solid's patch gets.
    pub kinds: Vec<String>,
    /// Solids another body is filled from as well: their faces have to come out the same from both sides.
    pub shared: Vec<bool>,
    pub core: core::Wish,
    /// Where cells are to be smaller.
    pub finer: Sizes,
    /// Solids that make a box square to the axes, which cubes are to fill up to its sides.
    pub square: Vec<u32>,
    /// Move points where cells are worse than this.
    pub repair: Option<Limits>,
    /// Two sides that are each other's copy and are to stay so.
    pub same: Option<(u32, u32)>,
}

/// The front's pieces as shells, and the volumes they enclose.
pub fn volumes(front: &Front) -> Result<(Vec<gmsh::Shell>, Vec<gmsh::Volume>)> {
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
    let folder = case.join("constant/fill");
    let grown = grow(surface, wish)?;
    let columns = grown.clone();
    let (Some(layers), Some(limits)) = (&wish.layers, wish.repair) else { return fill_from(&folder, surface, grown, &HashSet::new(), wish, false) };
    let (mut mesh, words) = fill_from(&folder, surface, grown, &HashSet::new(), wish, true)?;
    let mut said = cut_short(surface, wish, "") + &words;
    // What repairs cannot settle in the layers takes having none there: the whole is made again without them. The best is
    // kept, and what there is stays if that does not work out
    let mut bare = HashSet::new();
    let (mut many, mut fresh) = skewed_layers(&mesh, &columns);
    for _ in 0..3 {
        let old = bare.len();
        bare.extend(fresh);
        if many == 0 || bare.len() == old {
            break;
        }
        said += &format!("  {many} faces of the layers still too skewed: once more without layers at {} points\n", bare.len());
        let Ok(next) = layers::grow_without(surface, layers, wish.same, &bare) else { break };
        let columns = next.clone();
        let Ok((other, words)) = fill_from(&folder, surface, next, &HashSet::new(), wish, true) else { break };
        said += &words;
        let left = skewed_layers(&other, &columns);
        if left.0 < many {
            (mesh, many) = (other, left.0);
        }
        fresh = left.1;
    }
    // The last cells take longest, and are gone back to only in the mesh that stays
    if matches!(wish.with, With::Polyhedra | With::PolyHexcore) {
        let start = std::time::Instant::now();
        let held = |p: &Patch| surface.names.iter().zip(&wish.shared).any(|(n, s)| *s && *n == p.name);
        if let Some(better) = go_back(&mesh, Limits { pyramid: 1e-3 * limits.pyramid, ..limits }, 12, held) {
            mesh = join_halves(&better, held).0;
        }
        said += &format!("  {:<28} {:.2} s\n", "the last cells", start.elapsed().as_secs_f64());
    }
    Ok((mesh, said))
}

/// How many faces in or on the layers are more skewed than `checkMesh` allows, and the points of the surface below them.
pub fn skewed_layers(mesh: &Mesh, front: &Front) -> (usize, HashSet<u32>) {
    let Some(l) = &front.layers else { return (0, HashSet::new()) };
    let all = crate::quality::measure(mesh);
    let skew = all.iter().find(|x| x.name == "skewness").unwrap();
    let grown: Vec<&Vec<u32>> = l.columns.iter().zip(&l.share).filter(|x| *x.1 > 0.0).map(|x| x.0).collect();
    let apart = |p: V3, c: &[u32]| {
        let step = |w: &[u32]| {
            let (a, b) = (front.points[w[0] as usize], front.points[w[1] as usize]);
            let d = sub(b, a);
            let along = (dot(sub(p, a), d) / dot(d, d).max(1e-300)).clamp(0.0, 1.0);
            dist(p, add(a, mul(d, along)))
        };
        c.windows(2).map(step).fold(f64::MAX, f64::min)
    };
    let nearest = |p: V3| grown.iter().map(|c| (apart(p, c), c[0])).min_by(|a, b| a.0.total_cmp(&b.0));
    let (mut many, mut out) = (0, HashSet::new());
    for f in (0..skew.values.len().min(mesh.faces.len())).filter(|f| skew.values[*f] > 4.0) {
        let at: Vec<V3> = mesh.faces[f].iter().map(|p| mesh.points[*p as usize]).collect();
        let long = (0..at.len()).map(|i| dist(at[i], at[(i + 1) % at.len()])).fold(0.0, f64::max);
        let mut own: Vec<u32> = at.iter().filter_map(|p| nearest(*p)).filter(|x| x.0 < 0.25 * long).map(|x| x.1).collect();
        if own.is_empty() {
            // Faces of polyhedra lie between the columns
            own.extend(nearest(mean(at.iter().copied())).filter(|x| x.0 < long).map(|x| x.1));
        }
        many += !own.is_empty() as usize;
        out.extend(own);
    }
    (many, out)
}

/// Where layers end in the middle of a flat wall, in words. `body` is the one that the surface goes round, if it has a name.
pub fn cut_short(surface: &Surface, wish: &Wish, body: &str) -> String {
    let Some(l) = &wish.layers else { return String::new() };
    let name = |s: u32| &surface.names[s as usize];
    let full = |s: u32| if body.is_empty() { name(s).clone() } else { format!("{body}/{}", name(s)) };
    layers::cut_short(surface, l)
        .into_iter()
        .map(|(w, o, long)| {
            format!(
                "  the layers of {} run out before {}, which goes on just as flat, along {long:.4}: the last cells on the wall \
                 there are large. Layers on it too, with {} in --walls, keep them small\n",
                name(w), name(o), full(o)
            )
        })
        .collect()
}

/// Whether every edge has a triangle on both sides that faces the same way, or why there is nothing to fill.
pub fn closed(surface: &Surface) -> Result<()> {
    let sides = surface.sides();
    let (mut open, mut turned) = (0, 0);
    for e in sides.chunk_by(same_edge) {
        open += usize::from(e.len() == 1);
        turned += usize::from(e.len() == 2 && e[0].3 == e[1].3);
    }
    if open > 0 {
        return Err(format!("The surface mesh is not closed: {open} open edges. See surface-check and surface-wrap"));
    }
    if turned > 0 {
        return Err(format!("Neighbouring triangles of the surface mesh face different ways at {turned} edges. surface-orient turns them"));
    }
    Ok(())
}

/// What is left to fill once the layers are there.
pub fn grow(surface: &Surface, wish: &Wish) -> Result<Front> {
    closed(surface)?;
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
        Some(l) => layers::grow(surface, l, wish.same),
        None => {
            if let Some((a, b)) = wish.same {
                crate::twins::find(surface, a, b)?;
            }
            Ok(layers::none(surface))
        }
    }
}

/// The box that the solids of `Wish::square` make, or why they do not make one.
fn square_box(surface: &Surface, wish: &Wish) -> Result<Option<core::Square>> {
    if wish.square.is_empty() {
        return Ok(None);
    }
    let own: Vec<usize> = (0..surface.triangles.len()).filter(|t| wish.square.contains(&surface.solid[*t])).collect();
    let (low, high) = bounds(own.iter().flat_map(|t| surface.corners(*t)));
    let near = 1e-6 * dist(low, high);
    let mut patch = [u32::MAX; 6];
    let mut area = [0.0; 6];
    for t in own {
        let corners = surface.corners(t);
        let side = (0..6).find(|s| {
            let at = if s % 2 == 1 { high } else { low }[s / 2];
            corners.iter().all(|p| (p[s / 2] - at).abs() < near)
        });
        let name = &surface.names[surface.solid[t] as usize];
        let s = side.ok_or(format!("--square: {name} is not on the sides of a box square to the axes"))?;
        if patch[s] != u32::MAX && patch[s] != surface.solid[t] {
            return Err(format!("--square: one side of the box has both {name} and {}", surface.names[patch[s] as usize]));
        }
        patch[s] = surface.solid[t];
        area[s] += norm(surface.area(t));
    }
    let long = sub(high, low);
    let whole = |s: usize| long[(s / 2 + 1) % 3] * long[(s / 2 + 2) % 3];
    if (0..6).any(|s| area[s] == 0.0) {
        return Err("--square: these do not make a whole box: a side is missing".into());
    }
    // What a body stands on is missing from that side
    let touched = [0, 1, 2, 3, 4, 5].map(|s| (area[s] - whole(s)).abs() > 1e-7 * whole(s));
    Ok(Some(core::Square { low, high, patch, touched, caps: vec![] }))
}

/// `cut` are edges of shared walls where the layers of the body behind end, which divide its polyhedra there.
fn fill_from(folder: &Path, surface: &Surface, grown: Front, cut: &HashSet<Edge>, wish: &Wish, once: bool) -> Result<(Mesh, String)> {
    let start = Instant::now();
    let mut said = String::new();
    let mut lap = start;
    let mut time = |said: &mut String, what: &str| {
        *said += &format!("  {what:<28} {:.2} s\n", lap.elapsed().as_secs_f64());
        lap = Instant::now();
    };
    let cubes = matches!(wish.with, With::Hexcore | With::PolyHexcore);
    // Where nothing can fill the space round the cubes, they get more room, and then there are none
    let more = [Some(wish.core.rows), Some(wish.core.rows + 1.5)];
    let mut square = if cubes { square_box(surface, wish)? } else { None };
    let longest = surface.triangles.iter().flat_map(|t| [0, 1, 2].map(|k| (t[k], t[(k + 1) % 3])));
    let longest = longest.map(|(a, b)| dist(surface.points[a as usize], surface.points[b as usize])).fold(0.0, f64::max);
    let sizes = wish.finer.for_gmsh(folder, longest.max(if cubes { wish.core.largest } else { 0.0 }))?;
    let mut tries: Vec<(Option<f64>, bool)> = vec![];
    if cubes {
        tries.extend(more.iter().filter(|_| square.is_some()).map(|r| (*r, true)));
        tries.extend(more.iter().map(|r| (*r, false)));
    }
    tries.push((None, false));
    let mut tries = tries.into_iter();
    let (tets, front, core, mut points) = loop {
        let (rows, up_to_it) = tries.next().unwrap();
        // The box itself is left out where the cubes go up to it
        let keep = |f: &From| !(up_to_it && matches!(f, From::Patch(p) if wish.square.contains(p)));
        let kept = |t: &usize| keep(&grown.from[*t]);
        let mut front = Front {
            points: grown.points.clone(),
            triangles: (0..grown.from.len()).filter(kept).map(|t| grown.triangles[t]).collect(),
            from: grown.from.iter().filter(|f| keep(f)).cloned().collect(),
            ..Front::empty()
        };
        let mut core = None;
        if let Some(rows) = rows {
            let mut inside = Surface {
                points: front.points.clone(),
                triangles: front.triangles.clone(),
                solid: vec![0; front.triangles.len()],
                names: vec![String::new()],
            };
            if let Some(s) = square.as_mut().filter(|_| up_to_it) {
                let open = ring::outlines(&front.points, &front.triangles, s.low, s.high)?;
                if (0..6).any(|k| s.touched[k] != open.iter().any(|o| o.side == k)) {
                    return Err("--square: these do not make a whole box".into());
                }
                s.caps = ring::caps(&mut inside.points, &open);
            }
            let square = square.as_ref().filter(|_| up_to_it);
            let room = core::Wish { rows, ..wish.core };
            core = core::fill(&inside, &room, &wish.finer, square, wish.with == With::PolyHexcore, &mut front.points);
            if up_to_it && core.is_none() {
                said += "  the surface is too near the box for cubes up to its sides\n";
                time(&mut said, "cubes");
                continue;
            }
            if let Some(c) = &core {
                front.triangles.extend(&c.triangles);
                front.from.extend(c.polygon.iter().map(|q| From::Core(*q)));
            }
            time(&mut said, "cubes");
            if let Some(s) = square.filter(|s| s.touched.contains(&true)) {
                // What is left of the sides that the body stands on
                let made = ring::outlines(&front.points, &front.triangles, s.low, s.high)
                    .and_then(|open| ring::fill(folder, &wish.gmsh, &mut front.points, &open, s, sizes.as_deref()));
                match made {
                    Ok(made) => {
                        front.triangles.extend(made.iter().map(|t| t.0));
                        front.from.extend(made.iter().map(|t| From::Patch(s.patch[t.1])));
                    }
                    Err(e) => {
                        said += &format!("  {e}; trying again with other cubes\n");
                        continue;
                    }
                }
                time(&mut said, "ground");
            }
        }
        let mut points = front.points.clone();
        let nudge = core.as_ref().map_or(&[][..], |c| &c.nudge);
        let made = space::fill(folder, (wish.filler, &wish.gmsh), &mut points, &front, nudge, &wish.finer, sizes.as_deref());
        time(&mut said, "filling");
        match made {
            Ok((tets, told)) => {
                said += &told;
                break (tets, front, core, points);
            }
            Err(e) if tries.len() == 0 => return Err(e),
            Err(e) => said += &format!("  {e}; trying again with {}\n", if tries.len() == 1 { "no cubes" } else { "other cubes" }),
        }
    };
    let front = Front { layers: grown.layers, rims: grown.rims, ..front };
    let held: Vec<&String> = surface.names.iter().zip(&wish.shared).filter(|x| *x.1).map(|x| x.0).collect();
    let held = |p: &Patch| held.contains(&&p.name);
    let tell = |said: &mut String, done: &Outcome| {
        *said += &format!("  {} faces over the limits before, {} after\n", done.bad_before, done.bad_after);
        if done.changed > 0 {
            *said += &format!("  {} cells joined with a neighbour or divided\n", done.changed);
        }
    };
    // Now, and not with the rest at the end: repairs can take most of the time, and nothing else shows that it goes on
    let body = folder.file_name().filter(|n| *n != "fill").map_or(String::new(), |n| format!("{}: ", n.to_string_lossy()));
    let begin = |mesh: &Mesh| println!("{body}{} cells after {:.1} s, now the repairs", mesh.n_cells(), start.elapsed().as_secs_f64());
    if matches!(wish.with, With::Polyhedra | With::PolyHexcore) {
        let (may, above) = may_be_plain(&front, points.len(), wish);
        let (old, mut plain) = (points.len(), vec![false; points.len()]);
        let mut before: Option<Outcome> = None;
        let mesh = loop {
            points.truncate(old);
            let (parts, of) = sound_polyhedra(&tets, &front, core.as_ref(), &mut points, cut, wish, (&may, &above), &mut plain);
            let many = plain.iter().filter(|p| **p).count();
            if many > 0 {
                said += &format!("  {many} points without a polyhedron: tetrahedra and prisms round them\n");
            }
            let (mesh, number) = parts.finish_numbered(points.clone(), of.len(), patches(surface, &wish.kinds));
            let (mesh, halves) = join_halves(&mesh, held);
            said += &format!("  {halves} faces joined with their other half\n");
            time(&mut said, "putting together");
            let Some(limits) = wish.repair else { break mesh };
            begin(&mesh);
            // Polyhedra have small faces that are as they should be
            let mut done = repair(&mesh, Limits { pyramid: 1e-3 * limits.pyramid, once, ..limits }, 12, held);
            if done.changed > 0 {
                done.mesh = join_halves(&done.mesh, held).0;
            }
            time(&mut said, "repairs");
            tell(&mut said, &done);
            // Where that was not enough once more without polyhedra; over layers only where a cell is still turned over,
            // for the tetrahedra there cost more than they mend
            let stuck: HashSet<u32> = done.stuck.iter().copied().collect();
            let fresh = number.iter().zip(&of).filter(|x| stuck.contains(x.0)).flat_map(|x| x.1.points(&tets, &front));
            let may = |p: &u32| may[*p as usize] && !plain[*p as usize] && (done.folded > 0 || !above[*p as usize]);
            let fresh: Vec<u32> = fresh.filter(may).collect();
            if let Some(first) = before {
                break if (first.folded, first.stuck.len()) < (done.folded, done.stuck.len()) { first.mesh } else { done.mesh };
            }
            if fresh.is_empty() {
                break done.mesh;
            }
            before = Some(done);
            fresh.into_iter().for_each(|p| plain[p as usize] = true);
        };
        said += &format!("  {:<28} {:.2} s\n", "in all", start.elapsed().as_secs_f64());
        return Ok((mesh, said));
    }
    let (mut parts, mut cells) = tetrahedra(&tets, &front, core.as_ref(), wish.quads);
    if let Some(c) = core {
        let mut inner = c.inner;
        for s in &mut inner.sides {
            *s = (s.0 + cells as u32, if s.1 & PATCH == 0 { s.1 + cells as u32 } else { s.1 });
        }
        parts.append(inner);
        cells += c.cells;
    }
    let mesh = parts.finish(points, cells, patches(surface, &wish.kinds));
    time(&mut said, "putting together");
    let mesh = match wish.repair {
        Some(limits) => {
            begin(&mesh);
            let mut done = improve(&mesh, limits, 12, held);
            let mut renewed = 0;
            if let Some((mesh, many)) = renew_flat(&done.mesh, limits) {
                let next = improve_among(&mesh, limits, 12, &round_last(&mesh, many), held);
                if next.folded <= done.folded && total(&next.mesh, limits) < total(&done.mesh, limits) {
                    done = Outcome { bad_before: done.bad_before, ..next };
                    renewed = many;
                }
            }
            time(&mut said, "repairs");
            tell(&mut said, &done);
            if renewed > 0 {
                said += &format!("  {renewed} flat tetrahedra made anew with those round them\n");
            }
            done.mesh
        }
        None => mesh,
    };
    said += &format!("  {:<28} {:.2} s\n", "in all", start.elapsed().as_secs_f64());
    Ok((mesh, said))
}

/// Which points can do without a polyhedron: not those on the cubes, nor on walls that have to come out the same twice.
/// Over whole layers on such a wall they can, for the cells of the layers stay as they are: those are the second list.
fn may_be_plain(front: &Front, points: usize, wish: &Wish) -> (Vec<bool>, Vec<bool>) {
    let (mut may, mut above) = (vec![true; points], vec![false; points]);
    let high = front.layers.as_ref().map_or(vec![], |l| l.high());
    let twice = |s: u32| wish.shared[s as usize] || wish.same.is_some_and(|(a, b)| s == a || s == b);
    let mut others = vec![false; points];
    for (t, from) in front.triangles.iter().zip(&front.from) {
        let fine = match from {
            From::Patch(p) => !twice(*p),
            From::Core(_) => false,
            From::Layer(j) => {
                let l = front.layers.as_ref().unwrap();
                let count = l.columns[0].len() - 1;
                let whole = |c: &u32| high[*c as usize] == count && l.share[*c as usize] >= 0.2;
                let shared = twice(l.patch[*j as usize]);
                t.iter().for_each(|p| if shared { above[*p as usize] = true } else { others[*p as usize] = true });
                !shared || l.triangles[*j as usize].iter().all(whole)
            }
        };
        if !fine {
            t.iter().for_each(|p| may[*p as usize] = false);
        }
    }
    // Where such a wall meets one that is not
    (0..points).filter(|p| above[*p] && others[*p]).for_each(|p| may[p] = false);
    (may, above)
}

/// Polyhedra, but where they come out turned over or badly bent the points get none, and are marked in `plain`: the
/// tetrahedra and prisms there stay. With the faces comes what each cell is made of.
#[allow(clippy::too_many_arguments)]
fn sound_polyhedra(
    tets: &Tets,
    front: &Front,
    core: Option<&core::Core>,
    points: &mut Vec<V3>,
    cut: &HashSet<Edge>,
    wish: &Wish,
    (may, above): (&[bool], &[bool]),
    plain: &mut [bool],
) -> (Parts, Vec<dual::Of>) {
    let old = points.len();
    let mut even = vec![false; old];
    for round in 0.. {
        points.truncate(old);
        let (parts, of) = dual::polyhedra(tets, front, core, points, 30.0, &wish.shared, cut, (&*plain, above, &even));
        let mut fresh = 0;
        if let (Some(limits), true) = (wish.repair, round < 5) {
            for c in unfit(&parts, points, of.len(), limits) {
                for p in of[c as usize].points(tets, front) {
                    // First with their corners in the middle, which is often enough
                    let marked = if round == 0 { &mut even } else { &mut *plain };
                    if may[p as usize] && !above[p as usize] && !std::mem::replace(&mut marked[p as usize], true) {
                        fresh += 1;
                    }
                }
            }
        }
        if fresh == 0 {
            return (parts, of);
        }
    }
    unreachable!()
}

/// A triangle's corners, or those of the square it makes with another. The two triangles meet at the second and fourth.
fn outline(t: [u32; 3], other: Option<[u32; 3]>) -> Vec<u32> {
    let Some(q) = other else { return t.to_vec() };
    let k = (0..3).find(|k| !q.contains(&t[*k])).unwrap();
    vec![t[k], t[(k + 1) % 3], q.into_iter().find(|c| !t.contains(c)).unwrap(), t[(k + 2) % 3]]
}

/// Whether the hexahedron over a square of the wall, level `k`, has its middle well inside all its faces.
fn sound(front: &Front, l: &layers::Layers, own: &[u32], k: usize, count: usize) -> bool {
    let at = |c: usize, k: usize| l.columns[own[c % 4] as usize][k];
    let mut faces: Vec<Vec<u32>> = vec![(0..4).map(|c| at(c, k)).collect()];
    faces.extend((0..4).map(|c| vec![at(c + 1, k), at(c, k), at(c, k + 1), at(c + 1, k + 1)]));
    if k + 1 < count {
        faces.push((0..4).rev().map(|c| at(c, k + 1)).collect());
    } else {
        faces.push([0, 3, 1].map(|c| at(c, k + 1)).to_vec());
        faces.push([1, 3, 2].map(|c| at(c, k + 1)).to_vec());
    }
    let shape: Vec<(V3, V3)> = faces.iter().map(|f| face_geometry(&front.points, f)).collect();
    // A thin cell's middle is close to its large faces: against its height, not its size
    let high = (0..4).map(|c| dist(front.points[at(c, k) as usize], front.points[at(c, k + 1) as usize])).fold(f64::MAX, f64::min);
    let size = (norm(shape[0].1) * high).cbrt();
    high > 0.0 && dual::depth(&shape) * size > 0.25 * high && {
        let turn = dot(unit(shape[0].1), unit(mul(shape[5].1, -1.0)));
        turn > 0.7 && (k + 1 < count || dot(unit(shape[5].1), unit(shape[6].1)) > 0.9)
    }
}

/// Prisms, or hexahedra, in the layers and tetrahedra in the rest, with their faces towards the cubes.
pub fn tetrahedra(tets: &Tets, front: &Front, core: Option<&core::Core>, quads: bool) -> (Parts, usize) {
    let n = tets.corners.len();
    let count = front.layers.as_ref().map_or(0, |l| l.columns[0].len() - 1);
    let columns = front.layers.as_ref().map_or(vec![], |l| l.high());
    // Two triangles that make a square have one stack of cells
    let with = match &front.layers {
        Some(l) if quads => {
            let foot = |c: u32| l.columns[c as usize][0];
            let wall = Surface {
                points: front.points.clone(),
                triangles: l.triangles.iter().map(|t| t.map(foot)).collect(),
                solid: l.patch.clone(),
                names: vec![],
            };
            let mut with = crate::quads::pairs(&wall, 20.0, 0.3);
            let bad = par::map(with.len(), |j| {
                let own = with[j].filter(|o| *o as usize > j).map(|o| outline(l.triangles[j], Some(l.triangles[o as usize])));
                own.is_some_and(|own| {
                    let high = columns[own[0] as usize];
                    let even = own.iter().all(|c| columns[*c as usize] == high);
                    !(high > 0 && even && (0..high).all(|k| sound(front, l, &own, k, high)))
                })
            });
            for j in (0..bad.len()).filter(|j| bad[*j]) {
                let o = with[j].take().unwrap();
                with[o as usize] = None;
            }
            with
        }
        _ => vec![None; front.layers.as_ref().map_or(0, |l| l.triangles.len())],
    };
    let mut stack: Vec<usize> = vec![];
    let mut stacks = 0;
    for (j, o) in with.iter().enumerate() {
        stack.push(match o {
            Some(o) if (*o as usize) < j => stack[*o as usize],
            _ => {
                stacks += 1;
                stacks - 1
            }
        });
    }
    // Prisms over triangles whose corners all have fewer layers would have no height
    let most = |t: &[u32; 3]| t.iter().map(|c| columns[*c as usize]).max().unwrap();
    let high: Vec<usize> = front.layers.iter().flat_map(|l| &l.triangles).map(most).collect();
    let cubes = n + stacks * count;
    let prism = |j: usize, k: usize| (n + stack[j] * count + k) as u32;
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
                        From::Layer(j) => prism(j as usize, high[j as usize] - 1),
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
        let own = with[j].map(|o| l.triangles[o as usize]);
        for e in 0..3 {
            let (a, b) = (t[e], t[(e + 1) % 3]);
            // Inside a square there is no side
            if !own.is_some_and(|q| q.contains(&a) && q.contains(&b)) {
                sides.push((a.min(b), a.max(b), j as u32, a < b));
            }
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
            let outline = outline(t, with[j].map(|o| l.triangles[o as usize]));
            for k in 0..if with[j].is_some_and(|o| (o as usize) < j) { 0 } else { high[j] } {
                let into = if k == 0 { PATCH | l.patch[j] } else { prism(j, k - 1) };
                let at: Vec<u32> = outline.iter().map(|c| l.columns[*c as usize][k]).collect();
                parts.face(&at, prism(j, k), into);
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
    (parts, cubes)
}
