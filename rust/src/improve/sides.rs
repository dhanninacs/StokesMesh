//! Faces between the same two cells made one. Where cells meet at the middle of a straight side, as they do along the sharp
//! edges of a part, the side is two halves, and seen from the middle of the cell both are off to one side. One whole face
//! is square to it.

use super::*;
use crate::mesh::Faces;

/// Two halves are one face if they look the same way to this.
const SAME: f64 = 0.94;
/// A side runs straight on through a point to this.
const STRAIGHT: f64 = 0.98;
/// Cells of this orthogonal quality may lose some of it, others not.
const GOOD: f64 = 0.4;
/// Net area of a joined face over that of its surface, at least.
const EVEN: f64 = 0.7;
/// So often are joins that did no good taken back.
const ROUNDS: usize = 8;

/// Both polygons as one, without the row of edges they share. None where they touch in more places than that.
fn one(f: &[u32], g: &[u32]) -> Option<Vec<u32>> {
    let (n, m) = (f.len(), g.len());
    let shared = |i: usize| g.iter().position(|q| *q == f[(i + 1) % n]).is_some_and(|k| g[(k + 1) % m] == f[i]);
    let start = (0..n).find(|i| shared(*i) && !shared((i + n - 1) % n))?;
    let count = (0..n).take_while(|k| shared((start + k) % n)).count();
    if count + 1 >= n.min(m) || (0..n).filter(|i| shared(*i)).count() != count {
        return None;
    }
    // From the end of the row round f to its start, and on round g
    let mut out: Vec<u32> = (0..=n - count).map(|k| f[(start + count + k) % n]).collect();
    let at = g.iter().position(|q| *q == f[start])?;
    out.extend((1..m - count).map(|k| g[(at + k) % m]));
    let mut seen = out.clone();
    seen.sort_unstable();
    seen.dedup();
    (seen.len() == out.len()).then_some(out)
}

/// The mesh with such faces joined, and how many are gone. Faces of patches that `held` says stay as they are, with their
/// points, and so do those of coupled patches.
pub fn join_halves(mesh: &Mesh, held: impl Fn(&Patch) -> bool) -> (Mesh, usize) {
    let g = mesh.geometry();
    let inside = mesh.n_internal();
    // Faces that may be joined to others stand by the same two numbers
    let mut by: Vec<(u32, u32, u32)> = (0..inside).map(|f| (mesh.owner[f], mesh.neighbour[f], f as u32)).collect();
    for (i, p) in mesh.patches.iter().enumerate().filter(|(_, p)| !p.coupled() && !held(p)) {
        by.extend((p.start..p.start + p.size).map(|f| (mesh.owner[f], u32::MAX - i as u32, f as u32)));
    }
    by.sort_unstable();
    let groups: Vec<&[(u32, u32, u32)]> = by.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)).filter(|s| s.len() > 1).collect();
    let up = |f: u32| unit(g.face_area[f as usize]);
    // Two flat halves can make a face that winds up and down round its middle, which is worse than both
    let even = |f: &[u32]| {
        let area = face_geometry(&mesh.points, f).1;
        let (whole, over) = folded(|| f.iter().map(|p| mesh.points[*p as usize]), area);
        norm(area) > EVEN * whole && over < FOLDED * whole
    };
    // A whole face, and the parts it is made of
    let made: Vec<Vec<(Vec<u32>, Vec<u32>)>> = par::map(groups.len(), |i| {
        let mut all: Vec<(Vec<u32>, Vec<u32>)> = groups[i].iter().map(|x| (mesh.faces[x.2 as usize].to_vec(), vec![x.2])).collect();
        'again: loop {
            for a in 0..all.len() {
                for b in a + 1..all.len() {
                    if all[a].1.iter().any(|f| all[b].1.iter().any(|k| dot(up(*f), up(*k)) < SAME)) {
                        continue;
                    }
                    if let Some(whole) = one(&all[a].0, &all[b].0).filter(|f| even(f)) {
                        let parts = all.remove(b).1;
                        all[a].0 = whole;
                        all[a].1.extend(parts);
                        continue 'again;
                    }
                }
            }
            break;
        }
        all.retain(|x| x.1.len() > 1);
        all
    });
    let mut made: Vec<(Vec<u32>, Vec<u32>)> = made.into_iter().flatten().collect();
    if made.is_empty() {
        return (mesh.clone(), 0);
    }
    let cells = mesh.cells();
    let before = square(mesh, &cells, true);
    let mut stays = vec![false; mesh.points.len()];
    for p in mesh.patches.iter().filter(|p| p.coupled() || held(p)) {
        (p.start..p.start + p.size).for_each(|f| mesh.faces[f].iter().for_each(|q| stays[*q as usize] = true));
    }
    for _ in 0..ROUNDS {
        let new = with(mesh, &made, &stays);
        let after = square(&new, &new.cells(), true);
        let mut spoilt: Vec<bool> = (0..cells.len()).map(|c| after[c] < GOOD && after[c] < before[c] - 1e-9).collect();
        if !spoilt.contains(&true) {
            let gone = mesh.faces.len() - new.faces.len();
            return (new, gone);
        }
        // Without those at such cells, or at a neighbour whose middle has moved
        let first = spoilt.clone();
        for (o, n) in mesh.owner.iter().zip(&mesh.neighbour).map(|(o, n)| (*o as usize, *n as usize)) {
            spoilt[o] |= first[n];
            spoilt[n] |= first[o];
        }
        made.retain(|x| {
            let f = x.1[0] as usize;
            !spoilt[mesh.owner[f] as usize] && !mesh.neighbour.get(f).is_some_and(|n| spoilt[*n as usize])
        });
        // Nor may these lose a point: then they are as they were
        for (c, _) in spoilt.iter().enumerate().filter(|x| *x.1) {
            cells[c].iter().for_each(|(f, _)| mesh.faces[*f as usize].iter().for_each(|p| stays[*p as usize] = true));
        }
    }
    (mesh.clone(), 0)
}

/// The orthogonal quality of every cell, less than any for one with too few faces: as solvers see it, or by the middles that
/// checkMesh uses.
pub fn square(mesh: &Mesh, cells: &[Vec<(u32, bool)>], solver: bool) -> Vec<f64> {
    let (shape, middle): (Vec<(V3, V3)>, Vec<(V3, f64)>) = if solver {
        let shape = solver_shapes(mesh);
        let middle = solver_middles(mesh, &shape, cells);
        (shape, middle)
    } else {
        let g = mesh.geometry();
        (g.face_centre.into_iter().zip(g.face_area).collect(), g.cell_centre.into_iter().zip(g.cell_volume).collect())
    };
    par::map(cells.len(), |c| {
        // Not a cell any more
        if cells[c].len() < 4 {
            return -1.0;
        }
        let m = middle[c].0;
        let mut least = 1.0f64;
        for (f, out) in &cells[c] {
            let f = *f as usize;
            let n = mul(unit(shape[f].1), if *out { 1.0 } else { -1.0 });
            least = least.min(dot(unit(sub(shape[f].0, m)), n));
            if f < mesh.n_internal() {
                let other = if *out { mesh.neighbour[f] } else { mesh.owner[f] };
                least = least.min(dot(unit(sub(middle[other as usize].0, m)), n));
            }
        }
        least
    })
}

/// The mesh with whole faces in place of their parts, and without the points that then only divide a straight side.
fn with(mesh: &Mesh, made: &[(Vec<u32>, Vec<u32>)], stays: &[bool]) -> Mesh {
    let mut whole: HashMap<u32, &Vec<u32>> = HashMap::new();
    let mut gone = vec![false; mesh.faces.len()];
    for (f, parts) in made {
        whole.insert(parts[0], f);
        parts[1..].iter().for_each(|p| gone[*p as usize] = true);
    }
    let face = |f: usize| whole.get(&(f as u32)).map_or(&mesh.faces[f], |w| &w[..]);
    // Only points of joined faces can have come to divide nothing
    let mut may = vec![false; mesh.points.len()];
    made.iter().flat_map(|x| &x.1).flat_map(|f| &mesh.faces[*f as usize]).for_each(|p| may[*p as usize] = !stays[*p as usize]);
    const NONE: (u32, u32) = (u32::MAX, u32::MAX);
    let mut beside = vec![NONE; mesh.points.len()];
    for f in (0..mesh.faces.len()).filter(|f| !gone[*f]) {
        let f = face(f);
        for k in 0..f.len() {
            let p = f[k] as usize;
            if may[p] {
                let (a, b) = (f[(k + f.len() - 1) % f.len()], f[(k + 1) % f.len()]);
                let pair = (a.min(b), a.max(b));
                may[p] = f.len() > 3 && (beside[p] == NONE || beside[p] == pair);
                beside[p] = pair;
            }
        }
    }
    let at = |p: u32| mesh.points[p as usize];
    let mut out = vec![false; mesh.points.len()];
    for p in 0..mesh.points.len() {
        let (a, b) = beside[p];
        if may[p] && a != u32::MAX && !out[a as usize] && !out[b as usize] {
            out[p] = dot(unit(sub(at(p as u32), at(a))), unit(sub(at(b), at(p as u32)))) > STRAIGHT;
        }
    }
    // A face keeps three corners
    for f in (0..mesh.faces.len()).filter(|f| !gone[*f]) {
        let f = face(f);
        if f.iter().any(|p| out[*p as usize]) && f.iter().filter(|p| !out[**p as usize]).count() < 3 {
            f.iter().for_each(|p| out[*p as usize] = false);
        }
    }
    let mut used = vec![false; mesh.points.len()];
    let mut new = Mesh { faces: Faces::new(), owner: vec![], neighbour: vec![], ..mesh.clone() };
    let mut number = vec![u32::MAX; mesh.faces.len()];
    let mut corners = vec![];
    for f in (0..mesh.faces.len()).filter(|f| !gone[*f]) {
        corners.clear();
        corners.extend(face(f).iter().copied().filter(|p| !out[*p as usize]));
        corners.iter().for_each(|p| used[*p as usize] = true);
        number[f] = new.faces.len() as u32;
        new.faces.push(&corners);
        new.owner.push(mesh.owner[f]);
        if f < mesh.n_internal() {
            new.neighbour.push(mesh.neighbour[f]);
        }
    }
    let mut to = vec![u32::MAX; mesh.points.len()];
    new.points.clear();
    for p in (0..mesh.points.len()).filter(|p| used[*p]) {
        to[p] = new.points.len() as u32;
        new.points.push(mesh.points[p]);
    }
    new.faces.points.iter_mut().for_each(|p| *p = to[*p as usize]);
    let mut start = new.neighbour.len();
    for (p, old) in new.patches.iter_mut().zip(&mesh.patches) {
        p.size = (old.start..old.start + old.size).filter(|f| !gone[*f]).count();
        p.start = start;
        start += p.size;
    }
    for zone in new.face_zones.values_mut() {
        zone.retain(|(f, _)| !gone[*f as usize]);
        zone.iter_mut().for_each(|x| x.0 = number[x.0 as usize]);
    }
    new
}
