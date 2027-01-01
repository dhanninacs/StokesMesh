//! The Delaunay tetrahedra of many points, made in blocks side by side. Each block takes the points round it as well, and
//! a tetrahedron counts once the sphere through its corners lies within what the block has seen: no point anywhere can be
//! in it then. As the tetrahedra of a set of points are unique (see `exact`), all blocks agree where they meet, and the
//! number of threads makes no difference.
//! Bowyer (1981) and Watson (1981) for one block; the blocks as in Funke and Sanders, "Parallel d-D Delaunay
//! triangulations in shared and distributed memory" (2017).

use super::exact::*;
use crate::fill::par;
use crate::fill::tets::FACE;
use crate::mesh::Result;

const NONE: u32 = u32::MAX;
/// Points in one block. Small enough for all threads to have something to do, large enough for what is done twice not to
/// matter.
const BLOCK: usize = 12_000;

/// Tetrahedra of some of the points, the first four of which are the corners of one round them all.
struct Local {
    at: Vec<P>,
    id: Vec<u32>,
    cells: Vec<[u32; 4]>,
    near: Vec<[u32; 4]>,
    free: Vec<u32>,
    last: u32,
    mark: Vec<u32>,
    turn: u32,
}

impl Local {
    fn new(room: usize) -> Local {
        let f = FAR;
        let mut l = Local {
            at: Vec::with_capacity(room + 4),
            id: Vec::with_capacity(room + 4),
            cells: vec![[0, 1, 2, 3]],
            near: vec![[NONE; 4]],
            free: vec![],
            last: 0,
            mark: vec![0],
            turn: 0,
        };
        // Points lie within a quarter of FAR, and the ball with half of FAR fits into this one
        l.at.extend([[f, f, f], [f, -f, -f], [-f, f, -f], [-f, -f, f]]);
        l.id.extend((0..4).map(|k| NONE - k));
        if side(l.at[0], l.at[1], l.at[2], l.at[3]) < 0 {
            l.cells[0].swap(2, 3);
        }
        l
    }

    fn corner(&self, v: u32) -> (u32, P) {
        (self.id[v as usize], self.at[v as usize])
    }

    /// The cell with `p` in it or on its outside.
    fn find(&self, p: P) -> u32 {
        let (mut t, mut from, mut k0) = (self.last, NONE, 0usize);
        'walk: loop {
            // Starting with another face each time it cannot go round in a circle for ever
            k0 = (k0 * 5 + 1) % 4;
            for j in 0..4 {
                let k = (k0 + j) % 4;
                let n = self.near[t as usize][k];
                if n == NONE || n == from {
                    continue;
                }
                let f = FACE[k].map(|c| self.at[self.cells[t as usize][c] as usize]);
                if side(f[0], f[1], f[2], p) > 0 {
                    (from, t) = (t, n);
                    continue 'walk;
                }
            }
            return t;
        }
    }

    fn insert(&mut self, id: u32, p: P) -> std::result::Result<(), u32> {
        let first = self.find(p);
        if let Some(c) = self.cells[first as usize].iter().find(|c| self.at[**c as usize] == p) {
            return Err(self.id[*c as usize]);
        }
        let v = self.at.len() as u32;
        self.at.push(p);
        self.id.push(id);
        self.turn += 1;
        let turn = self.turn;
        // All cells with the point in their sphere, and the faces round them
        let mut inside = vec![first];
        self.mark[first as usize] = turn;
        let mut done = 0;
        let mut round: Vec<(u32, u32, u32)> = vec![];
        loop {
            while done < inside.len() {
                let t = inside[done];
                done += 1;
                for k in 0..4 {
                    let n = self.near[t as usize][k];
                    if n == NONE || self.mark[n as usize] == turn {
                        continue;
                    }
                    if in_sphere(self.cells[n as usize].map(|c| self.corner(c)), (id, p)) {
                        self.mark[n as usize] = turn;
                        inside.push(n);
                    }
                }
            }
            round.clear();
            let mut more = false;
            for t in inside.clone() {
                for k in 0..4 {
                    let n = self.near[t as usize][k];
                    if n != NONE && self.mark[n as usize] == turn {
                        continue;
                    }
                    let f = FACE[k].map(|c| self.at[self.cells[t as usize][c] as usize]);
                    if side(f[0], f[2], f[1], p) <= 0 && n != NONE {
                        // Nothing flat is made: what lies behind the face goes as well
                        self.mark[n as usize] = turn;
                        inside.push(n);
                        more = true;
                    }
                    round.push((t, k as u32, n));
                }
            }
            if !more {
                break;
            }
        }
        let mut edges: Vec<(u64, u32)> = Vec::with_capacity(3 * round.len());
        let mut made: Vec<u32> = Vec::with_capacity(round.len());
        let faces: Vec<([u32; 3], u32, u32)> =
            round.iter().map(|(t, k, n)| (FACE[*k as usize].map(|c| self.cells[*t as usize][c]), *t, *n)).collect();
        for (f, t, n) in faces {
            let new = match self.free.pop() {
                Some(i) => i,
                None => {
                    self.cells.push([0; 4]);
                    self.near.push([NONE; 4]);
                    self.mark.push(0);
                    self.cells.len() as u32 - 1
                }
            };
            self.cells[new as usize] = [f[0], f[2], f[1], v];
            self.near[new as usize] = [NONE, NONE, NONE, n];
            if n != NONE {
                let back = (0..4).find(|k| self.near[n as usize][*k] == t && self.same(n, *k, f)).unwrap();
                self.near[n as usize][back] = new;
            }
            // Opposite corner k is the edge of the other two and the new point
            for (k, (a, b)) in [(0, (f[2], f[1])), (1, (f[0], f[1])), (2, (f[0], f[2]))] {
                edges.push(((a.min(b) as u64) << 32 | a.max(b) as u64, 4 * new + k));
            }
            made.push(new);
        }
        edges.sort_unstable();
        for pair in edges.chunks_exact(2) {
            debug_assert_eq!(pair[0].0, pair[1].0);
            let (a, b) = (pair[0].1, pair[1].1);
            self.near[a as usize / 4][a as usize % 4] = b / 4;
            self.near[b as usize / 4][b as usize % 4] = a / 4;
        }
        for t in &inside {
            self.cells[*t as usize] = [NONE; 4];
        }
        self.free.extend(inside);
        self.last = made[0];
        Ok(())
    }

    fn same(&self, t: u32, k: usize, f: [u32; 3]) -> bool {
        FACE[k].iter().all(|c| f.contains(&self.cells[t as usize][*c]))
    }
}

/// Neighbours in space get numbers near each other.
fn curve(p: P) -> u64 {
    let spread = |x: i64| {
        let mut x = ((x + FAR / 2) >> 18) as u64 & 0x1f_ffff;
        for (by, with) in [(32, 0x1f00000000ffff), (16, 0x1f0000ff0000ff), (8, 0x100f00f00f00f00f), (4, 0x10c30c30c30c30c3), (2, 0x1249249249249249)] {
            x = (x | x << by) & with;
        }
        x
    };
    spread(p[0]) | spread(p[1]) << 1 | spread(p[2]) << 2
}

/// Centre and radius of the sphere through four points, from the first.
fn ball(t: [P; 4]) -> Option<([f64; 3], f64)> {
    let [u, v, w] = [1, 2, 3].map(|k| [0, 1, 2].map(|i| (t[k][i] - t[0][i]) as f64));
    let cross = crate::vec3::cross;
    let (vw, wu, uv) = (cross(v, w), cross(w, u), cross(u, v));
    let det = 2.0 * crate::vec3::dot(u, vw);
    let size = |a| crate::vec3::dot(a, a);
    let c = [0, 1, 2].map(|i| (size(u) * vw[i] + size(v) * wu[i] + size(w) * uv[i]) / det);
    let r = crate::vec3::norm(c);
    r.is_finite().then(|| ([0, 1, 2].map(|i| c[i] + t[0][i] as f64), r))
}

struct Block {
    points: Vec<u32>,
    low: P,
    high: P,
}

fn blocks(points: &[P], mut ids: Vec<u32>, most: usize) -> Vec<Block> {
    let mut out = vec![];
    let mut todo = vec![std::mem::take(&mut ids)];
    while let Some(mut ids) = todo.pop() {
        let low = [0, 1, 2].map(|k| ids.iter().map(|p| points[*p as usize][k]).min().unwrap());
        let high = [0, 1, 2].map(|k| ids.iter().map(|p| points[*p as usize][k]).max().unwrap());
        if ids.len() <= most {
            out.push(Block { points: ids, low, high });
            continue;
        }
        let k = (0..3).max_by_key(|k| high[*k] - low[*k]).unwrap();
        let middle = ids.len() / 2;
        ids.select_nth_unstable_by_key(middle, |p| (points[*p as usize][k], *p));
        todo.push(ids.split_off(middle));
        todo.push(ids);
    }
    out
}

/// The tetrahedra of `ids`, all of those for which `wanted` says yes of their corners and maybe some more.
pub fn tetrahedra(points: &[P], ids: &[u32], wanted: impl Fn([u32; 4]) -> bool + Sync, whole: bool) -> Result<Vec<[u32; 4]>> {
    let all = blocks(points, ids.to_vec(), if whole { usize::MAX } else { BLOCK });
    let mut home = vec![NONE; points.len()];
    for (b, block) in all.iter().enumerate() {
        block.points.iter().for_each(|p| home[*p as usize] = b as u32);
    }
    let done = par::map_each(all.len(), |b| -> std::result::Result<Vec<[u32; 4]>, (u32, u32)> {
        let block = &all[b];
        let long = (0..3).map(|k| (block.high[k] - block.low[k]) as f64).fold(1.0, f64::max);
        let mut reach = 6.0 * long / (block.points.len() as f64).cbrt().max(2.0);
        loop {
            let low = block.low.map(|x| x as f64 - reach);
            let high = block.high.map(|x| x as f64 + reach);
            let within = |p: P| (0..3).all(|k| p[k] as f64 >= low[k] && p[k] as f64 <= high[k]);
            let apart = |o: &Block| (0..3).any(|k| o.low[k] as f64 > high[k] || (o.high[k] as f64) < low[k]);
            let mut mine: Vec<(u64, u32)> = all
                .iter()
                .filter(|o| !apart(o))
                .flat_map(|o| o.points.iter().filter(|p| within(points[**p as usize])).map(|p| (curve(points[*p as usize]), *p)))
                .collect();
            mine.sort_unstable();
            let everything = mine.len() == ids.len();
            let mut local = Local::new(mine.len());
            for (_, p) in &mine {
                local.insert(*p, points[*p as usize]).map_err(|q| (*p, q))?;
            }
            let mut out = vec![];
            let mut lacking: f64 = 0.0;
            for t in &local.cells {
                if t[0] == NONE || t.iter().any(|c| *c < 4) {
                    continue;
                }
                let cell = t.map(|c| local.id[c as usize]);
                if home[*cell.iter().min().unwrap() as usize] != b as u32 {
                    continue;
                }
                if !everything {
                    let sphere = ball(t.map(|c| local.at[c as usize]));
                    let over = sphere.map_or(f64::MAX, |(c, r)| {
                        let r = 1.000001 * r + 2.0;
                        (0..3).map(|k| (low[k] - c[k] + r).max(c[k] + r - high[k])).fold(0.0, f64::max)
                    });
                    if over > 0.0 {
                        if wanted(cell) {
                            lacking = lacking.max(over);
                        }
                        continue;
                    }
                }
                out.push(cell);
            }
            if lacking == 0.0 {
                return Ok(out);
            }
            reach = if mine.len() > ids.len() / 2 { 4.0 * FAR as f64 } else { (reach + 1.01 * lacking).clamp(1.5 * reach, 4.0 * reach) };
        }
    });
    let mut out = vec![];
    for part in done {
        out.extend(part.map_err(|(p, q)| format!("points {p} and {q} are in the same place"))?);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cloud(n: u32, seed: u64) -> Vec<P> {
        let mut x = seed;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x % (1 << 36)) as i64 - (1 << 35)
        };
        (0..n).map(|_| [next(), next(), next()]).collect()
    }

    fn sorted(mut cells: Vec<[u32; 4]>) -> Vec<[u32; 4]> {
        cells.iter_mut().for_each(|t| t.sort_unstable());
        cells.sort_unstable();
        cells
    }

    #[test]
    fn no_point_is_in_the_sphere_of_a_cell() {
        let p = cloud(300, 7);
        let ids: Vec<u32> = (0..300).collect();
        let cells = tetrahedra(&p, &ids, |_| true, true).unwrap();
        assert!(cells.len() > 1000);
        for t in &cells {
            assert_eq!(side(p[t[0] as usize], p[t[1] as usize], p[t[2] as usize], p[t[3] as usize]), 1);
            let t = t.map(|c| (c, p[c as usize]));
            assert!(ids.iter().filter(|e| t.iter().all(|c| c.0 != **e)).all(|e| !in_sphere(t, (*e, p[*e as usize]))));
        }
    }

    #[test]
    fn a_grid_full_of_ties_is_filled() {
        let p: Vec<P> = (0..1000).map(|i| [i % 10, i / 10 % 10, i / 100].map(|x| x * 1000)).collect();
        let ids: Vec<u32> = (0..1000).collect();
        let cells = tetrahedra(&p, &ids, |_| true, true).unwrap();
        let all: i128 = cells.iter().map(|t| volume(p[t[0] as usize], p[t[1] as usize], p[t[2] as usize], p[t[3] as usize])).sum();
        assert_eq!(all, 6 * 9000i128.pow(3));
    }

    #[test]
    fn blocks_make_what_one_makes() {
        let p = cloud(40_000, 3);
        let ids: Vec<u32> = (0..40_000).collect();
        let inner = |t: [u32; 4]| t.iter().all(|c| p[*c as usize].iter().all(|x| x.abs() < 1 << 34));
        let keep = |cells: Vec<[u32; 4]>| sorted(cells.into_iter().filter(|t| inner(*t)).collect());
        let one = keep(tetrahedra(&p, &ids, inner, true).unwrap());
        let many = keep(tetrahedra(&p, &ids, inner, false).unwrap());
        assert!(one.len() > 20_000);
        assert!(one == many);
    }

    #[test]
    fn points_in_one_place_are_told() {
        let mut p = cloud(20, 5);
        p.push(p[4]);
        assert!(tetrahedra(&p, &(0..21).collect::<Vec<_>>(), |_| true, true).is_err());
    }
}
