//! Delaunay tetrahedra know nothing of the surface. Where its triangles are not among their faces, the tetrahedra in the
//! way are taken out, and the pockets this leaves are filled from the triangles round them, which larger pockets make
//! easier. At the end the volumes have to add up exactly to what the surface encloses.

use super::exact::*;
use super::pocket::{self, Filled};
use crate::fill::par;
use crate::fill::tets::FACE;
use crate::mesh::Result;
use std::collections::{HashMap, HashSet};

const NONE: u32 = u32::MAX;
/// How often a pocket is made larger before it is given up.
const LARGER: usize = 10;

fn key(mut f: [u32; 3]) -> [u32; 3] {
    f.sort_unstable();
    f
}

/// Whether two triangles with the same corners point the same way.
fn same_way(a: [u32; 3], b: [u32; 3]) -> bool {
    (0..3).any(|k| b == [a[k], a[(k + 1) % 3], a[(k + 2) % 3]])
}

fn neighbours(cells: &[[u32; 4]]) -> Result<Vec<[u32; 4]>> {
    let mut faces: Vec<([u32; 3], u32)> = Vec::with_capacity(4 * cells.len());
    for part in par::ranges(cells.len(), 1024, |r| {
        r.flat_map(|i| [0, 1, 2, 3].map(|k| (key(FACE[k].map(|c| cells[i][c])), (4 * i + k) as u32))).collect::<Vec<_>>()
    }) {
        faces.extend(part);
    }
    par::sort(&mut faces);
    let mut near = vec![[NONE; 4]; cells.len()];
    for list in faces.chunk_by(|a, b| a.0 == b.0) {
        match list {
            [_] => {}
            [(_, a), (_, b)] => {
                near[*a as usize / 4][*a as usize % 4] = b / 4;
                near[*b as usize / 4][*b as usize % 4] = a / 4;
            }
            _ => return Err("tetrahedra overlap".into()),
        }
    }
    Ok(near)
}

/// A face of a pocket, pointing out of it, and the cell behind it if that can be given up.
#[derive(Clone, Copy)]
struct Side {
    corners: [u32; 3],
    cell: u32,
}

/// The cells inside `shell`, with all of its triangles among their faces. New points are added to `at`, which lie on `grid`.
pub fn inside(grid: &Grid, at: &mut Vec<P>, cells: &[[u32; 4]], shell: &[[u32; 3]], within: impl Fn([u32; 4]) -> bool + Sync) -> Result<Vec<[u32; 4]>> {
    let near = neighbours(cells)?;
    let mut number: HashMap<[u32; 3], u32> = HashMap::with_capacity(shell.len());
    for (i, t) in shell.iter().enumerate() {
        if number.insert(key(*t), i as u32).is_some() {
            return Err("the surface has the same triangle twice".into());
        }
    }
    let mut on = vec![false; at.len()];
    shell.iter().flatten().for_each(|p| on[*p as usize] = true);
    // For each face the triangle of the surface it is
    let wall: Vec<[u32; 4]> = par::map(cells.len(), |i| {
        [0, 1, 2, 3].map(|k| {
            let f = FACE[k].map(|c| cells[i][c]);
            if f.iter().all(|p| on[*p as usize]) { number.get(&key(f)).copied().unwrap_or(NONE) } else { NONE }
        })
    });
    let mut there = vec![false; shell.len()];
    wall.iter().flatten().filter(|w| **w != NONE).for_each(|w| there[*w as usize] = true);
    let missing: Vec<u32> = (0..shell.len() as u32).filter(|t| !there[*t as usize]).collect();
    // The cells at each point
    let mut first = vec![0u32; at.len() + 1];
    cells.iter().flatten().for_each(|p| first[*p as usize + 1] += 1);
    for i in 0..at.len() {
        first[i + 1] += first[i];
    }
    let mut next = first.clone();
    let mut star = vec![0u32; 4 * cells.len()];
    for (i, t) in cells.iter().enumerate() {
        for p in t {
            star[next[*p as usize] as usize] = i as u32;
            next[*p as usize] += 1;
        }
    }
    let round = |p: u32| &star[first[p as usize] as usize..first[p as usize + 1] as usize];
    let old: &Vec<P> = at;
    let crossed = par::map_each(missing.len(), |i| {
        let t = shell[missing[i] as usize];
        let places = t.map(|p| old[p as usize]);
        let mut todo: Vec<u32> = t.iter().flat_map(|p| round(*p)).copied().collect();
        let mut seen: HashSet<u32> = todo.iter().copied().collect();
        let mut out = vec![];
        while let Some(c) = todo.pop() {
            let p = cells[c as usize].map(|p| old[p as usize]);
            if meets(p, places) || FACE.iter().any(|f| overlap(f.map(|c| p[c]), places)) {
                out.push(c);
                todo.extend(cells[c as usize].iter().flat_map(|p| round(*p)).filter(|n| seen.insert(**n)));
            }
        }
        out
    });
    let mut gone = vec![false; cells.len()];
    crossed.iter().flatten().for_each(|c| gone[*c as usize] = true);
    // Parts that no triangle divides are inside or outside as a whole
    let mut keeps = vec![false; cells.len()];
    let mut seen = gone.clone();
    for c in 0..cells.len() {
        if std::mem::replace(&mut seen[c], true) {
            continue;
        }
        let mut part = vec![c as u32];
        let mut i = 0;
        let mut votes = [0usize; 2];
        while i < part.len() {
            let c = part[i] as usize;
            i += 1;
            for k in 0..4 {
                let (n, w) = (near[c][k], wall[c][k]);
                if w != NONE {
                    votes[same_way(FACE[k].map(|x| cells[c][x]), shell[w as usize]) as usize] += 1;
                } else if n != NONE && !std::mem::replace(&mut seen[n as usize], true) {
                    part.push(n);
                }
            }
        }
        let is = match votes {
            [0, 0] => within(cells[c]),
            [_, 0] => false,
            [0, _] => true,
            _ => return Err("one piece of the surface lies inside another and faces the same way; see surface-orient".into()),
        };
        part.iter().for_each(|c| keeps[*c as usize] = is);
    }
    // The pockets' faces: of cells that stay, and triangles without one behind them
    let mut sides: Vec<Side> = vec![];
    let mut served = vec![false; shell.len()];
    for c in (0..cells.len()).filter(|c| keeps[*c]) {
        for k in 0..4 {
            if wall[c][k] != NONE {
                served[wall[c][k] as usize] = true;
            } else if near[c][k] == NONE || !keeps[near[c][k] as usize] {
                let f = FACE[k].map(|x| cells[c][x]);
                sides.push(Side { corners: [f[0], f[2], f[1]], cell: c as u32 });
            }
        }
    }
    sides.extend((0..shell.len()).filter(|t| !served[*t]).map(|t| Side { corners: shell[t], cell: NONE }));
    let mut fresh: Vec<[u32; 4]> = vec![];
    for turn in 0..=LARGER {
        if sides.is_empty() {
            break;
        }
        let pockets = apart(&sides, at);
        let old: &Vec<P> = at;
        let done = par::map_each(pockets.len(), |i| {
            let faces: Vec<[u32; 3]> = pockets[i].iter().map(|s| s.corners).collect();
            pocket::fill(&faces, &|p| old[p as usize])
        });
        sides.clear();
        for (pocket, filled) in pockets.into_iter().zip(done) {
            match filled {
                Filled::With(list) => fresh.extend(list),
                Filled::Round(p) => {
                    at.push(p);
                    let new = at.len() as u32 - 1;
                    fresh.extend(pocket.iter().map(|s| [s.corners[0], s.corners[2], s.corners[1], new]));
                }
                Filled::No if turn == LARGER => {
                    let p = grid.back(at[pocket[0].corners[0] as usize].map(|x| x as f64));
                    return Err(format!("no way found to fill what is round ({:.6} {:.6} {:.6})", p[0], p[1], p[2]));
                }
                Filled::No => {
                    // The cells round it go as well
                    let mut all: HashMap<[u32; 3], Side> = pocket.iter().map(|s| (key(s.corners), *s)).collect();
                    for s in &pocket {
                        let c = s.cell;
                        if c == NONE || !std::mem::replace(&mut keeps[c as usize], false) {
                            continue;
                        }
                        for k in 0..4 {
                            let f = FACE[k].map(|x| cells[c as usize][x]);
                            if all.remove(&key(f)).is_none() {
                                let n = near[c as usize][k];
                                let cell = if wall[c as usize][k] == NONE && n != NONE && keeps[n as usize] { n } else { NONE };
                                all.insert(key(f), Side { corners: f, cell });
                            }
                        }
                    }
                    let mut all: Vec<Side> = all.into_values().collect();
                    all.sort_unstable_by_key(|s| key(s.corners));
                    sides.extend(all);
                }
            }
        }
        // Two that have grown into each other are one, and what is between them is no face any more
        sides.sort_by_key(|s| key(s.corners));
        let mut i = 0;
        let mut single = vec![];
        while i < sides.len() {
            if i + 1 < sides.len() && key(sides[i].corners) == key(sides[i + 1].corners) {
                i += 2;
                continue;
            }
            single.push(sides[i]);
            i += 1;
        }
        for s in &mut single {
            if s.cell != NONE && !keeps[s.cell as usize] {
                s.cell = NONE;
            }
        }
        sides = single;
    }
    let mut out: Vec<[u32; 4]> = (0..cells.len()).filter(|c| keeps[*c]).map(|c| cells[c]).collect();
    out.extend(fresh);
    let six = |t: [u32; 4]| volume(at[t[0] as usize], at[t[1] as usize], at[t[2] as usize], at[t[3] as usize]);
    if out.iter().any(|t| six(*t) <= 0) {
        return Err("a tetrahedron came out flat".into());
    }
    let around: i128 = shell.iter().map(|t| volume([0; 3], at[t[0] as usize], at[t[1] as usize], at[t[2] as usize])).sum();
    if around != out.iter().map(|t| six(*t)).sum::<i128>() {
        return Err("the tetrahedra do not add up to what the surface encloses".into());
    }
    Ok(out)
}

/// The pockets one by one. Two faces that meet in an edge belong to the same one if what lies between them is open, so
/// pockets that only touch in an edge are two.
fn apart(sides: &[Side], at: &[P]) -> Vec<Vec<Side>> {
    use crate::vec3::*;
    let mut up: Vec<u32> = (0..sides.len() as u32).collect();
    fn top(up: &mut [u32], mut i: u32) -> u32 {
        while up[i as usize] != i {
            up[i as usize] = up[up[i as usize] as usize];
            i = up[i as usize];
        }
        i
    }
    // The ends, whether the face has them the other way round, the face and its third corner
    let mut edges: Vec<(u32, u32, bool, u32, u32)> = vec![];
    for (i, s) in sides.iter().enumerate() {
        for k in 0..3 {
            let (a, b, c) = (s.corners[k], s.corners[(k + 1) % 3], s.corners[(k + 2) % 3]);
            edges.push((a.min(b), a.max(b), a > b, i as u32, c));
        }
    }
    edges.sort_unstable();
    for list in edges.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
        let mut join = |i: u32, j: u32| {
            let (a, b) = (top(&mut up, i), top(&mut up, j));
            up[a.max(b) as usize] = a.min(b);
        };
        if list.len() == 2 {
            join(list[0].3, list[1].3);
            continue;
        }
        // Round the edge: each face that has it backwards opens a space that the next one closes
        let from = at[list[0].0 as usize];
        let to = |p: u32| [0, 1, 2].map(|k| (at[p as usize][k] - from[k]) as f64);
        let axis = unit(to(list[0].1));
        let flat = |p: u32| {
            let d = to(p);
            unit(sub(d, mul(axis, dot(d, axis))))
        };
        let first = flat(list[0].4);
        let second = cross(axis, first);
        let mut round: Vec<(f64, bool, u32)> = list
            .iter()
            .map(|e| {
                let d = flat(e.4);
                (dot(d, second).atan2(dot(d, first)), e.2, e.3)
            })
            .collect();
        round.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
        for (i, f) in round.iter().enumerate() {
            let next = round[(i + 1) % round.len()];
            // Two of a kind are too close to call
            if f.1 || !next.1 {
                join(f.2, next.2);
            }
        }
    }
    let mut parts: std::collections::BTreeMap<u32, Vec<Side>> = Default::default();
    for i in 0..sides.len() as u32 {
        parts.entry(top(&mut up, i)).or_default().push(sides[i as usize]);
    }
    parts.into_values().collect()
}
