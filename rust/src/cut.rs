//! Cells cut along a plane, so that a thin plate, a porous face or a measuring plane lies exactly where it was drawn
//! and not on whichever cell faces are nearest.

use crate::build::{outward, reversed, Builder};
use crate::mesh::{face_geometry, Mesh, Result};
use crate::vec3::*;
use std::collections::{HashMap, HashSet};

/// A point this close to the plane, as a share of its shortest edge, is moved onto it instead of leaving a sliver.
const NEAR: f64 = 0.25;

pub struct Cut {
    pub mesh: Mesh,
    pub cells: usize,
    /// Cells the plane crosses that could not be cut in two.
    pub left: usize,
}

/// Which side of the plane every point is on, after moving those that are nearly on it.
fn sides(mesh: &mut Mesh, cells: &[Vec<(u32, bool)>], crossed: &[usize], point: V3, n: V3, fixed: &HashSet<u32>) -> Vec<i8> {
    let height = |p: V3| dot(sub(p, point), n);
    let mut shortest: HashMap<u32, f64> = HashMap::new();
    for c in crossed {
        for (f, _) in &cells[*c] {
            let f = &mesh.faces[*f as usize];
            for (i, a) in f.iter().enumerate() {
                let b = f[(i + 1) % f.len()];
                let l = norm(sub(mesh.points[*a as usize], mesh.points[b as usize]));
                for p in [*a, b] {
                    let s = shortest.entry(p).or_insert(l);
                    *s = s.min(l);
                }
            }
        }
    }
    // A point on the boundary may only slide along it
    let mut held = fixed.clone();
    for f in mesh.n_internal()..mesh.faces.len() {
        let f = &mesh.faces[f];
        if f.iter().any(|p| shortest.contains_key(p)) && dot(unit(face_geometry(&mesh.points, f).1), n).abs() > 1e-3 {
            held.extend(f);
        }
    }
    let mut side: Vec<i8> = mesh.points.iter().map(|p| if height(*p) >= 0.0 { 1 } else { -1 }).collect();
    for (p, s) in &shortest {
        let h = height(mesh.points[*p as usize]);
        if h.abs() < 1e-7 * s {
            side[*p as usize] = 0;
        } else if h.abs() < NEAR * s && !held.contains(p) {
            mesh.points[*p as usize] = sub(mesh.points[*p as usize], mul(n, h));
            side[*p as usize] = 0;
        }
    }
    side
}

/// Cut the cells that the plane crosses and whose middle is where `within` says.
///
/// A cell can fail to come apart cleanly once its points have been moved onto the plane: a face with three corners there
/// has no single line across it. Its points then stay where they were, and the plane is cut again.
pub fn cut(mesh: &Mesh, point: V3, n: V3, within: impl Fn(V3) -> bool) -> Result<Cut> {
    let mut fixed: HashSet<u32> = HashSet::new();
    let (mut best, mut stuck) = attempt(mesh, point, n, &within, &fixed)?;
    for _ in 0..6 {
        if stuck.is_empty() {
            break;
        }
        fixed.extend(&stuck);
        let (new, still) = attempt(mesh, point, n, &within, &fixed)?;
        if new.left < best.left {
            best = new;
        }
        stuck = still;
    }
    Ok(best)
}

/// The cut, and the points of the cells it left whole.
fn attempt(mesh: &Mesh, point: V3, n: V3, within: &impl Fn(V3) -> bool, fixed: &HashSet<u32>) -> Result<(Cut, Vec<u32>)> {
    let mut mesh = mesh.clone();
    let cells = mesh.cells();
    let middle = mesh.geometry().cell_centre;
    let height = |p: V3| dot(sub(p, point), n);
    let crossed: Vec<usize> = (0..cells.len())
        .filter(|c| {
            // The middle's foot on the plane, so that a plate's edge does not depend on which side a cell leans to
            if !within(sub(middle[*c], mul(n, height(middle[*c])))) {
                return false;
            }
            let (mut above, mut below) = (false, false);
            for (f, _) in &cells[*c] {
                for p in &mesh.faces[*f as usize] {
                    let h = height(mesh.points[*p as usize]);
                    above |= h > 0.0;
                    below |= h < 0.0;
                }
            }
            above && below
        })
        .collect();
    if crossed.is_empty() {
        return Ok((Cut { mesh, cells: 0, left: 0 }, vec![]));
    }
    let mut side = sides(&mut mesh, &cells, &crossed, point, n, fixed);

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
                        let (h, k) = (height(x), height(y));
                        b.point(add(x, mul(sub(y, x), h / (h - k))))
                    });
                }
            }
        }
    }
    side.resize(b.points.len(), 0);

    // Every face as one loop, or as two where a crossed cell has it
    let pieces = |f: &[u32], split: bool| -> Vec<Vec<u32>> {
        let mut whole = vec![];
        for (i, p) in f.iter().enumerate() {
            let q = f[(i + 1) % f.len()];
            whole.push(*p);
            if let Some(m) = on_edge.get(&(*p.min(&q), *p.max(&q))) {
                whole.push(*m);
            }
        }
        let on: Vec<usize> = (0..whole.len()).filter(|i| side[whole[*i] as usize] == 0).collect();
        let has = |s: i8| whole.iter().any(|p| side[*p as usize] == s);
        if !split || on.len() != 2 || !has(1) || !has(-1) {
            return vec![whole];
        }
        let one = whole[on[0]..=on[1]].to_vec();
        let mut two = whole[on[1]..].to_vec();
        two.extend(&whole[..=on[0]]);
        if one.len() < 3 || two.len() < 3 {
            return vec![whole];
        }
        vec![one, two]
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
    for (c, cell) in cells.iter().enumerate() {
        let mut faces = vec![];
        for ((f, _), loop_) in cell.iter().zip(outward(&mesh, cell)) {
            faces.extend(pieces(&loop_, to_split.contains(f)));
        }
        if is_crossed.contains(&c) {
            let of = |f: &Vec<u32>| f.iter().map(|p| side[*p as usize]).filter(|s| *s != 0).collect::<Vec<i8>>();
            let mixed = faces.iter().any(|f| {
                let s = of(f);
                s.is_empty() || (s.contains(&1) && s.contains(&-1))
            });
            let above: Vec<Vec<u32>> = faces.iter().filter(|f| of(f).first() == Some(&1)).cloned().collect();
            let below: Vec<Vec<u32>> = faces.iter().filter(|f| of(f).first() == Some(&-1)).cloned().collect();
            if above.is_empty() || below.is_empty() {
                // It only touched the plane once its points had moved
            } else if let Some(cap) = if mixed { None } else { rim(&above, &side) } {
                let mut upper = above;
                upper.push(reversed(&cap));
                let mut lower = below;
                lower.push(cap);
                new_cells.push(upper);
                added.push((c as u32, lower));
                continue;
            } else {
                left += 1;
                stuck.extend(cell.iter().flat_map(|(f, _)| mesh.faces[*f as usize].iter().copied()));
            }
        }
        new_cells.push(faces);
    }
    let cut = added.len();
    for (from, faces) in added {
        for zone in b.cell_zones.values_mut() {
            if zone.contains(&from) {
                zone.push(new_cells.len() as u32);
            }
        }
        new_cells.push(faces);
    }
    b.cells = new_cells;
    Ok((Cut { mesh: b.finish()?, cells: cut, left }, stuck))
}

/// The loop where one half of a cell ends on the plane, in the direction its own faces run along it.
fn rim(half: &[Vec<u32>], side: &[i8]) -> Option<Vec<u32>> {
    let mut next: HashMap<u32, u32> = HashMap::new();
    for f in half {
        for (i, p) in f.iter().enumerate() {
            let q = f[(i + 1) % f.len()];
            if side[*p as usize] == 0 && side[q as usize] == 0 && next.insert(*p, q).is_some() {
                return None;
            }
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
