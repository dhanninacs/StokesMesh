//! Flat and narrow tetrahedra made better: points inside are moved, edges and faces are replaced by others, and points
//! that are too near another are left out. After Freitag and Ollivier-Gooch, "Tetrahedral mesh improvement using swapping
//! and smoothing" (1997), and Klingner and Shewchuk, "Aggressive tetrahedral mesh improvement" (2007). In each turn the
//! worst cells propose what would help them most; those that do not get in each other's way are done at once.

use crate::fill::par;
use crate::fill::tets::FACE;
use crate::vec3::*;
use std::collections::HashSet;

/// Cells better than this are left alone.
const GOOD: f64 = 0.45;
const TURNS: usize = 40;

/// 1 for an even tetrahedron, 0 for a flat one, less for one that is turned over.
pub fn shape(p: [V3; 4]) -> f64 {
    let (a, b, c) = (sub(p[1], p[0]), sub(p[2], p[0]), sub(p[3], p[0]));
    let (d, e, f) = (sub(p[2], p[1]), sub(p[3], p[1]), sub(p[3], p[2]));
    let long: f64 = [a, b, c, d, e, f].iter().map(|x| dot(*x, *x)).sum();
    dot(cross(a, b), c) * 2f64.sqrt() / (long / 6.0).powf(1.5).max(1e-300)
}

struct Change {
    worst: f64,
    out: Vec<u32>,
    new: Vec<[u32; 4]>,
    moved: Option<(u32, V3)>,
}

struct Mesh<'a> {
    points: &'a mut Vec<V3>,
    cells: &'a mut Vec<[u32; 4]>,
    fixed: &'a [bool],
    walls: HashSet<[u32; 3]>,
    star: Vec<Vec<u32>>,
    shapes: Vec<f64>,
}

fn key(mut f: [u32; 3]) -> [u32; 3] {
    f.sort_unstable();
    f
}

impl Mesh<'_> {
    fn of(&self, t: [u32; 4]) -> f64 {
        shape(t.map(|p| self.points[p as usize]))
    }

    fn worst(&self, cells: &[u32]) -> f64 {
        cells.iter().map(|c| self.shapes[*c as usize]).fold(f64::MAX, f64::min)
    }

    fn is_wall(&self, f: [u32; 3]) -> bool {
        f.iter().all(|p| self.fixed[*p as usize]) && self.walls.contains(&key(f))
    }

    /// An edge with all cells round it replaced by triangles across it, joined to both its ends: the best of all ways to
    /// divide the ring into triangles.
    fn without_edge(&self, a: u32, b: u32) -> Option<Change> {
        let round: Vec<u32> = self.star[a as usize].iter().filter(|c| self.cells[**c as usize].contains(&b)).copied().collect();
        let n = round.len();
        if !(3..=8).contains(&n) {
            return None;
        }
        // In each cell the other two corners, in the order in which they turn from a to b
        let pairs: Vec<(u32, u32)> = round
            .iter()
            .map(|c| {
                let t = self.cells[*c as usize];
                let mut o = t.iter().filter(|p| **p != a && **p != b).copied();
                let (c, d) = (o.next().unwrap(), o.next().unwrap());
                if self.of([a, b, c, d]) > 0.0 { (c, d) } else { (d, c) }
            })
            .collect();
        let mut ring = vec![pairs[0].0];
        while ring.len() < n {
            let last = *ring.last().unwrap();
            ring.push(pairs.iter().find(|p| p.0 == last)?.1);
        }
        if pairs.iter().find(|p| p.0 == ring[n - 1])?.1 != ring[0] || ring.iter().any(|r| self.is_wall([a, b, *r])) {
            return None;
        }
        let old = self.worst(&round);
        let pair = |i: usize, j: usize, k: usize| {
            let (x, y, z) = (ring[i], ring[j], ring[k]);
            self.of([x, y, z, b]).min(self.of([x, z, y, a]))
        };
        let mut best = vec![vec![(f64::MAX, 0usize); n]; n];
        for long in 2..n {
            for i in 0..n - long {
                let j = i + long;
                best[i][j] = (i + 1..j)
                    .map(|k| (pair(i, k, j).min(best[i][k].0).min(best[k][j].0), k))
                    .max_by(|x, y| x.0.total_cmp(&y.0).then(y.1.cmp(&x.1)))?;
            }
        }
        let worst = best[0][n - 1].0;
        if worst <= old + 1e-3 {
            return None;
        }
        let mut new = vec![];
        let mut todo = vec![(0, n - 1)];
        while let Some((i, j)) = todo.pop() {
            if j < i + 2 {
                continue;
            }
            let k = best[i][j].1;
            new.push([ring[i], ring[k], ring[j], b]);
            new.push([ring[i], ring[j], ring[k], a]);
            todo.extend([(i, k), (k, j)]);
        }
        Some(Change { worst, out: round, new, moved: None })
    }

    /// Two cells and the face between them replaced by three round a new edge.
    fn without_face(&self, c: u32, k: usize) -> Option<Change> {
        let t = self.cells[c as usize];
        let f = FACE[k].map(|x| t[x]);
        if self.is_wall(f) {
            return None;
        }
        let other = *self.star[f[0] as usize].iter().find(|o| **o != c && f.iter().all(|p| self.cells[**o as usize].contains(p)))?;
        let (top, low) = (t[k], *self.cells[other as usize].iter().find(|p| !f.contains(p))?);
        let new: Vec<[u32; 4]> = (0..3).map(|i| [f[i], f[(i + 1) % 3], low, top]).collect();
        let worst = new.iter().map(|t| self.of(*t)).fold(f64::MAX, f64::min);
        (worst > self.worst(&[c, other]) + 1e-3).then(|| Change { worst, out: vec![c, other], new, moved: None })
    }

    /// A point moved to where the worst cell at it is best.
    fn moved(&self, p: u32) -> Option<Change> {
        let star = &self.star[p as usize];
        let cells: Vec<([V3; 4], usize)> = star
            .iter()
            .map(|c| {
                let t = self.cells[*c as usize];
                (t.map(|q| self.points[q as usize]), t.iter().position(|q| *q == p).unwrap())
            })
            .collect();
        let at = |x: V3, limit: f64| {
            let mut least = f64::MAX;
            for (t, k) in &cells {
                let mut t = *t;
                t[*k] = x;
                least = least.min(shape(t));
                if least <= limit {
                    break;
                }
            }
            least
        };
        let old = self.worst(star);
        let here = self.points[p as usize];
        let others = || cells.iter().flat_map(|(t, k)| (0..4).filter(move |j| j != k).map(move |j| t[j]));
        let mut best = (old, here);
        let middle = mean(others());
        for part in [1.0, 0.5] {
            let x = add(here, mul(sub(middle, here), part));
            let s = at(x, best.0);
            if s > best.0 {
                best = (s, x);
            }
        }
        let mut step = 0.25 * others().map(|q| dist(q, here)).sum::<f64>() / (3 * cells.len()) as f64;
        for _ in 0..7 {
            // Away from the faces of the worst cells, and along the axes
            let (worst, k) = cells.iter().min_by(|a, b| {
                let s = |(t, k): &([V3; 4], usize)| {
                    let mut t = *t;
                    t[*k] = best.1;
                    shape(t)
                };
                s(a).total_cmp(&s(b))
            })?;
            let f = FACE[*k].map(|c| worst[c]);
            let n = unit(cross(sub(f[2], f[0]), sub(f[1], f[0])));
            let ways = [n, [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, -1.0]];
            let mut any = false;
            for w in ways {
                let x = add(best.1, mul(w, step));
                let s = at(x, best.0);
                if s > best.0 {
                    best = (s, x);
                    any = true;
                    break;
                }
            }
            if !any {
                step *= 0.5;
            }
        }
        (best.0 > old + 1e-3).then(|| Change { worst: best.0, out: star.clone(), new: vec![], moved: Some((p, best.1)) })
    }

    /// A point inside put where a neighbour is, with the cells between them gone.
    fn joined(&self, p: u32) -> Option<Change> {
        let star = &self.star[p as usize];
        let mut others: Vec<u32> = star.iter().flat_map(|c| self.cells[*c as usize]).filter(|q| *q != p).collect();
        others.sort_unstable();
        others.dedup();
        let mut best: (f64, u32) = (self.worst(star) + 1e-3, u32::MAX);
        for q in others {
            let mut least = f64::MAX;
            for c in star {
                let t = self.cells[*c as usize];
                if !t.contains(&q) {
                    least = least.min(self.of(t.map(|x| if x == p { q } else { x })));
                    if least <= best.0 {
                        break;
                    }
                }
            }
            if least > best.0 && least < f64::MAX {
                best = (least, q);
            }
        }
        (best.1 != u32::MAX).then(|| {
            let left = star.iter().map(|c| self.cells[*c as usize]).filter(|t| !t.contains(&best.1));
            Change { worst: best.0, out: star.clone(), new: left.map(|t| t.map(|x| if x == p { best.1 } else { x })).collect(), moved: None }
        })
    }

    fn help(&self, c: u32) -> Option<Change> {
        let t = self.cells[c as usize];
        let mut best: Option<Change> = None;
        let mut take = |x: Option<Change>| {
            if let Some(x) = x {
                if best.as_ref().is_none_or(|b| x.worst > b.worst + 1e-9) {
                    best = Some(x);
                }
            }
        };
        for i in 0..4 {
            for j in i + 1..4 {
                take(self.without_edge(t[i], t[j]));
            }
            take(self.without_face(c, i));
        }
        for p in t.iter().filter(|p| !self.fixed[**p as usize]) {
            take(self.moved(*p));
            take(self.joined(*p));
        }
        best
    }
}

pub fn improve(points: &mut Vec<V3>, cells: &mut Vec<[u32; 4]>, fixed: &[bool], walls: &[[u32; 3]]) {
    let mut star = vec![vec![]; points.len()];
    for (i, t) in cells.iter().enumerate() {
        t.iter().for_each(|p| star[*p as usize].push(i as u32));
    }
    let shapes = par::map(cells.len(), |i| shape(cells[i].map(|p| points[p as usize])));
    let mut m = Mesh { points, cells, fixed, walls: walls.iter().map(|t| key(*t)).collect(), star, shapes };
    // Cells for which nothing helps are not asked again before something near them has changed
    let mut tired = vec![false; m.cells.len()];
    for _ in 0..TURNS {
        let mut bad: Vec<(f64, u32)> = (0..m.cells.len()).filter(|c| m.shapes[*c] < GOOD && !tired[*c]).map(|c| (m.shapes[c], c as u32)).collect();
        bad.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        if bad.is_empty() {
            break;
        }
        let found = par::ranges(bad.len(), 16, |r| r.map(|i| m.help(bad[i].1)).collect::<Vec<_>>());
        let mut taken: HashSet<u32> = HashSet::new();
        for (change, (_, c)) in found.into_iter().flatten().zip(&bad) {
            let Some(change) = change else {
                tired[*c as usize] = true;
                continue;
            };
            let own: Vec<u32> = change.out.iter().flat_map(|c| m.cells[*c as usize]).collect();
            if own.iter().any(|p| taken.contains(p)) {
                continue;
            }
            taken.extend(own.iter().copied());
            own.iter().for_each(|p| m.star[*p as usize].iter().for_each(|c| tired[*c as usize] = false));
            if let Some((p, x)) = change.moved {
                m.points[p as usize] = x;
                for c in &change.out {
                    m.shapes[*c as usize] = m.of(m.cells[*c as usize]);
                }
                continue;
            }
            for c in &change.out {
                for p in m.cells[*c as usize] {
                    m.star[p as usize].retain(|x| x != c);
                }
                m.shapes[*c as usize] = f64::MAX;
            }
            let mut free = change.out.into_iter();
            for t in change.new {
                let i = free.next().unwrap_or_else(|| {
                    m.cells.push(t);
                    m.shapes.push(0.0);
                    tired.push(false);
                    m.cells.len() as u32 - 1
                });
                m.cells[i as usize] = t;
                m.shapes[i as usize] = m.of(t);
                tired[i as usize] = false;
                t.iter().for_each(|p| m.star[*p as usize].push(i));
            }
        }
        if taken.is_empty() {
            break;
        }
    }
    let Mesh { shapes, cells, .. } = m;
    let mut i = 0;
    cells.retain(|_| {
        i += 1;
        shapes[i - 1] < f64::MAX
    });
}
