//! Cells cut in two along three of their own edges. A cell that others went into can lie far to one side of a small face it
//! has on a wall, where no point can move. It needs no new point to become two again.

use super::{fault, middle_of, Limits, MOST};
use crate::fill::assemble::{Parts, PATCH};
use crate::mesh::*;
use crate::vec3::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// A face of a cell: its number, whether it points out of the cell, and its corners as seen from outside.
type Side = (u32, bool, Vec<u32>);

fn sides_of(mesh: &Mesh, cell: &[(u32, bool)]) -> Vec<Side> {
    let turned = |(f, out): &(u32, bool)| {
        let mut p = mesh.faces[*f as usize].to_vec();
        if !out {
            p.reverse();
        }
        (*f, *out, p)
    };
    cell.iter().map(turned).collect()
}

fn edges(f: &[u32]) -> impl Iterator<Item = (u32, u32)> + '_ {
    (0..f.len()).map(|i| (f[i], f[(i + 1) % f.len()]))
}

/// Three edges in a row that no face has to itself, each the way round it has in the first of the two parts they leave,
/// and which sides are in that part.
fn rings(sides: &[Side]) -> Vec<([u32; 3], Vec<bool>)> {
    // The side each edge belongs to, by the way round it goes there
    let of: HashMap<(u32, u32), usize> = sides.iter().enumerate().flat_map(|(i, s)| edges(&s.2).map(move |e| (e, i))).collect();
    let mut next: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
    of.keys().for_each(|(a, b)| {
        next.entry(*a).or_default().insert(*b);
    });
    let mut all = vec![];
    for (a, to) in &next {
        for b in to.range(a + 1..) {
            for c in to.range(b + 1..).filter(|c| next[b].contains(c)) {
                let ring = [*a, *b, *c];
                let on = |p: (u32, u32)| edges(&ring).any(|e| e == p || e == (p.1, p.0));
                let Some(first) = of.get(&(*a, *b)) else { continue };
                let mut part = vec![false; sides.len()];
                let mut todo = vec![*first];
                part[*first] = true;
                while let Some(i) = todo.pop() {
                    for e in edges(&sides[i].2).filter(|e| !on(*e)) {
                        if let Some(o) = of.get(&(e.1, e.0)).filter(|o| !part[**o]) {
                            part[*o] = true;
                            todo.push(*o);
                        }
                    }
                }
                // All three edges have to go the same way round in the part, or it is not one side of the ring
                let fits = edges(&ring).all(|e| of.get(&e).is_some_and(|i| part[*i]) && of.get(&(e.1, e.0)).is_some_and(|i| !part[*i]));
                let many = part.iter().filter(|x| **x).count();
                if fits && many > 1 && many + 1 < sides.len() {
                    all.push((ring, part));
                }
            }
        }
    }
    all
}

/// Those of these cells that are less over the limits as two, cut where that is least. None if there are none.
pub fn cut(mesh: &Mesh, which: &[u32], limits: Limits) -> Option<Mesh> {
    let cells = mesh.cells();
    let shape = |f: &[u32]| face_geometry(&mesh.points, f);
    let across = |f: u32, out: bool| mesh.neighbour.get(f as usize).map(|n| if out { *n } else { mesh.owner[f as usize] });
    let middle = |sides: &[Side], more: Option<&[u32]>| middle_of(sides.iter().map(|s| shape(&s.2)).chain(more.map(shape)).collect::<Vec<_>>().into_iter(), None);
    let mut now: HashMap<(u32, bool), u32> = HashMap::new();
    let mut parts = Parts::default();
    let mut count = mesh.n_cells() as u32;
    let mut used: BTreeSet<u32> = BTreeSet::new();
    for c in which.iter().copied().filter(|c| cells[*c as usize].len() <= MOST) {
        let sides = sides_of(mesh, &cells[c as usize]);
        let near: Vec<Option<(V3, f64)>> = sides
            .iter()
            .map(|(f, out, _)| across(*f, *out).map(|n| middle(&sides_of(mesh, &cells[n as usize]), None)))
            .collect();
        if used.contains(&c) || sides.iter().any(|(f, out, _)| across(*f, *out).is_some_and(|n| used.contains(&n))) {
            continue;
        }
        let over = |i: usize, own: (V3, f64)| {
            let f = &sides[i].2;
            fault(&limits, shape(f), own, near[i], || f.iter().map(|p| mesh.points[*p as usize]))
        };
        let own = middle(&sides, None);
        let whole: f64 = (0..sides.len()).map(|i| over(i, own)).sum();
        let halves = |(ring, part): &([u32; 3], Vec<bool>)| {
            let side = |first: bool| -> Vec<Side> { sides.iter().zip(part).filter(|x| *x.1 == first).map(|x| x.0.clone()).collect() };
            // The ring goes round the first part as its own faces do, so the face there looks into it
            let back = [ring[0], ring[2], ring[1]];
            let (a, b) = (middle(&side(true), Some(&back)), middle(&side(false), Some(ring)));
            let between = fault(&limits, shape(&back), a, Some(b), || back.iter().map(|p| mesh.points[*p as usize]));
            let sum: f64 = (0..sides.len()).map(|i| over(i, if part[i] { a } else { b })).sum();
            (a.1 > 0.0 && b.1 > 0.0).then_some(sum + between)
        };
        let best = rings(&sides).into_iter().filter_map(|r| halves(&r).map(|s| (s, r))).min_by(|a, b| a.0.total_cmp(&b.0));
        let Some((_, (ring, part))) = best.filter(|b| b.0 < whole) else { continue };
        for (s, _) in sides.iter().zip(&part).filter(|x| !x.1) {
            now.insert((s.0, s.1), count);
        }
        parts.face(&[ring[0], ring[2], ring[1]], c, count);
        count += 1;
        used.insert(c);
    }
    if used.is_empty() {
        return None;
    }
    for (f, own) in mesh.owner.iter().enumerate() {
        let at = |c: u32, out: bool| now.get(&(f as u32, out)).copied().unwrap_or(c);
        let other = mesh.neighbour.get(f).map_or_else(|| PATCH | mesh.patch_of(f) as u32, |n| at(*n, false));
        parts.face(&mesh.faces[f], at(*own, true), other);
    }
    Some(parts.finish(mesh.points.clone(), count as usize, mesh.patches.clone()))
}
