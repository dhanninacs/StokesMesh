//! Shrink-wrapping: a closed surface around, or inside, whatever triangles there are, with small gaps covered.
//!
//! The distance to the triangles is worked out on a grid. Everything that can be reached from the side the fluid is on,
//! by a ball that does not fit through the gaps to be covered, is fluid; the wrap is the border of what the ball can
//! touch. Its points are put on the triangles, and on their edges and corners, by dual contouring (Ju and others, ACM
//! Transactions on Graphics 21, 2002).

use crate::mesh::Result;
use crate::surface::*;
use crate::vec3::*;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, VecDeque};

pub struct Grid {
    low: V3,
    pub size: f64,
    n: [usize; 3],
    /// Distance to the nearest triangle, no more than the band it was worked out in.
    distance: Vec<f32>,
}

fn point(low: V3, size: f64, n: [usize; 3], i: usize) -> V3 {
    [
        low[0] + size * (i / (n[1] * n[2])) as f64,
        low[1] + size * (i / n[2] % n[1]) as f64,
        low[2] + size * (i % n[2]) as f64,
    ]
}

impl Grid {
    pub fn new(surface: &Surface, tree: &Tree, size: f64, band: f64) -> Result<Grid> {
        let (low, high) = bounds(surface.points.iter().copied());
        let margin = band + 2.0 * size;
        // Off the round numbers drawings are made of, so that no grid point lies exactly on a wall
        let low = [0, 1, 2].map(|k| low[k] - margin - size * [0.317, 0.411, 0.273][k]);
        let wide = [0, 1, 2].map(|k| ((high[k] + margin - low[k]) / size).ceil() + 1.0);
        let total = wide.iter().product::<f64>();
        if size <= 0.0 || !total.is_finite() || total > 1.5e8 {
            return Err(format!("A size of {size} needs {total:.0} grid points, more than 150 million. Use a larger size"));
        }
        let n = wide.map(|x| x as usize);
        let mut distance = vec![band as f32; n.iter().product()];
        // Rows of grid points that no triangle is near keep the largest distance
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        let rows = std::sync::Mutex::new(distance.chunks_mut(n[2]).enumerate());
        std::thread::scope(|scope| {
            for _ in 0..threads {
                scope.spawn(|| loop {
                    let batch: Vec<(usize, &mut [f32])> = rows.lock().unwrap().by_ref().take(64).collect();
                    if batch.is_empty() {
                        break;
                    }
                    for (r, row) in batch {
                        let mut j = 0;
                        while j < row.len() {
                            let p = point(low, size, n, r * n[2] + j);
                            match tree.nearest(p, 4.0 * band) {
                                Some((_, _, d)) if d < band => row[j] = d as f32,
                                // The next points cannot be nearer than this allows
                                Some((_, _, d)) => {
                                    j += ((d - band) / size) as usize;
                                }
                                None => j += (3.0 * band / size) as usize,
                            }
                            j += 1;
                        }
                    }
                });
            }
        });
        Ok(Grid { low, size, n, distance })
    }

    pub fn at(&self, i: usize) -> V3 {
        point(self.low, self.size, self.n, i)
    }

    fn step(&self, i: usize, d: [isize; 3]) -> Option<usize> {
        let at = [i / (self.n[1] * self.n[2]), i / self.n[2] % self.n[1], i % self.n[2]];
        let mut to = 0;
        for k in 0..3 {
            let x = at[k] as isize + d[k];
            if x < 0 || x >= self.n[k] as isize {
                return None;
            }
            to = to * self.n[k] + x as usize;
        }
        Some(to)
    }

    fn nearest_to(&self, p: V3) -> Result<usize> {
        let mut i = 0;
        for k in 0..3 {
            let x = ((p[k] - self.low[k]) / self.size).round();
            if x < 0.0 || x >= self.n[k] as f64 {
                return Err(format!("The point ({} {} {}) is outside the box around the surface", p[0], p[1], p[2]));
            }
            i = i * self.n[k] + x as usize;
        }
        Ok(i)
    }
}

const SIDES: [[isize; 3]; 6] = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];

pub struct Leak {
    /// Width of the narrowest place on the widest way out.
    pub width: f64,
    pub narrowest: V3,
    pub way: Vec<V3>,
}

/// The widest way from a point inside to the outside. None when there is none wider than the grid can tell.
pub fn leak(grid: &Grid, inside: V3) -> Result<Option<Leak>> {
    let start = grid.nearest_to(inside)?;
    // Always go on from the place with the most room: a widest-path search
    let rank = |i: usize| ((grid.distance[i] * 1e6 / grid.size as f32) as u32, Reverse(i));
    let mut heap = BinaryHeap::from([(rank(start), start)]);
    let mut from: HashMap<usize, usize> = HashMap::from([(start, start)]);
    let threshold = 0.51 * grid.size;
    while let Some((_, i)) = heap.pop() {
        if SIDES.iter().any(|d| grid.step(i, *d).is_none()) {
            let mut way = vec![i];
            while *way.last().unwrap() != start {
                way.push(from[way.last().unwrap()]);
            }
            way.reverse();
            let tight = *way.iter().min_by(|a, b| grid.distance[**a].total_cmp(&grid.distance[**b])).unwrap();
            return Ok(Some(Leak {
                width: 2.0 * grid.distance[tight] as f64,
                narrowest: grid.at(tight),
                way: way.into_iter().map(|i| grid.at(i)).collect(),
            }));
        }
        for d in SIDES {
            if let Some(j) = grid.step(i, d) {
                if grid.distance[j] as f64 > threshold && !from.contains_key(&j) {
                    from.insert(j, i);
                    heap.push((rank(j), j));
                }
            }
        }
    }
    Ok(None)
}

/// Which grid points are fluid.
fn fluid(grid: &Grid, tree: &Tree, inside: Option<V3>, gap: f64, only: Option<(V3, V3)>) -> Result<Vec<bool>> {
    let least = 0.51 * grid.size;
    let room = |i: usize| {
        let p = grid.at(i);
        let here = only.map_or(true, |(low, high)| (0..3).all(|k| p[k] >= low[k] && p[k] <= high[k]));
        if here { (0.5 * gap).max(least) } else { least }
    };
    let mut wet = vec![false; grid.distance.len()];
    let start = match inside {
        Some(p) => grid.nearest_to(p)?,
        None => 0,
    };
    if grid.distance[start] as f64 <= room(start) {
        return Err("The point given is too close to a wall for gaps this wide to be covered".into());
    }
    wet[start] = true;
    let mut front = VecDeque::from([start]);
    let mut rim = vec![];
    while let Some(i) = front.pop_front() {
        let mut edge = false;
        for d in SIDES {
            match grid.step(i, d) {
                Some(j) if !wet[j] && grid.distance[j] as f64 > room(j) => {
                    wet[j] = true;
                    front.push_back(j);
                }
                Some(j) => edge |= !wet[j],
                None if inside.is_some() => {
                    return Err("The inside is open to the outside. Cover wider gaps with --gap; leak shows where the \
                                opening is and how wide"
                        .into());
                }
                None => {}
            }
        }
        if edge {
            rim.push(i);
        }
    }
    // What the ball touches: up to its own radius further, but never through a triangle
    let mut centre: HashMap<usize, usize> = rim.iter().map(|i| (*i, *i)).collect();
    let rank = |d: f64, i: usize| (Reverse((d * 1e9 / grid.size) as u64), Reverse(i));
    let mut heap: BinaryHeap<_> = rim.into_iter().map(|i| (rank(0.0, i), i)).collect();
    while let Some((_, i)) = heap.pop() {
        let c = centre[&i];
        for d in SIDES {
            let Some(j) = grid.step(i, d) else { continue };
            if wet[j] || centre.contains_key(&j) {
                continue;
            }
            let away = dist(grid.at(j), grid.at(c));
            // The ball's middle can lie anywhere, up to a grid step from this point
            if away <= room(c).max(room(j)) + grid.size && tree.first_between(grid.at(i), grid.at(j)).is_none() {
                centre.insert(j, c);
                heap.push((rank(away, j), j));
            }
        }
    }
    let mut skin: Vec<usize> = centre.into_keys().collect();
    skin.sort_unstable();
    for i in &skin {
        wet[*i] = true;
    }
    // A ball leaves the corners of a room dry. Dry places behind no triangle belong to the fluid when they go no
    // deeper than such a corner; deeper ones lie behind a gap that is to be covered
    let mut seen: HashMap<usize, bool> = HashMap::new();
    for i in skin {
        for d in SIDES {
            let Some(j) = grid.step(i, d) else { continue };
            if wet[j] || seen.contains_key(&j) || tree.first_between(grid.at(i), grid.at(j)).is_some() {
                continue;
            }
            let mut pocket = vec![(j, i)];
            seen.insert(j, false);
            let mut deep = false;
            let mut k = 0;
            while k < pocket.len() && !deep {
                let (a, from) = pocket[k];
                k += 1;
                deep = dist(grid.at(a), grid.at(from)) > 0.8 * room(from) + grid.size;
                for d in SIDES {
                    let Some(b) = grid.step(a, d) else { continue };
                    if wet[b] || tree.first_between(grid.at(a), grid.at(b)).is_some() {
                        continue;
                    }
                    match seen.get(&b) {
                        Some(true) => deep = true,
                        Some(false) => {}
                        None => {
                            // Depth is counted from the nearest fluid beside it, where there is some
                            let beside = SIDES.iter().filter_map(|d| grid.step(b, *d)).find(|c| wet[*c]);
                            seen.insert(b, false);
                            pocket.push((b, beside.unwrap_or(from)));
                        }
                    }
                }
            }
            for (a, _) in pocket {
                if deep {
                    seen.insert(a, true);
                } else {
                    wet[a] = true;
                }
            }
        }
    }
    Ok(wet)
}

/// Wrap a surface. With `inside` the wrap is that of the space around that point, else the outside of everything.
/// Either way its triangles face out of the volume it encloses.
/// With `only` gaps wider than a grid step are covered in that box alone.
pub fn wrap(surface: &Surface, size: f64, gap: f64, inside: Option<V3>, only: Option<(V3, V3)>) -> Result<Surface> {
    let tree = Tree::new(surface);
    let grid = Grid::new(surface, &tree, size, (0.5 * gap).max(0.51 * size) + 2.0 * size)?;
    let wet = fluid(&grid, &tree, inside, gap, only)?;
    let mut out = contour(&grid, &wet, &tree);
    if inside.is_some() {
        // They were made to face the fluid
        for t in &mut out.triangles {
            t.swap(1, 2);
        }
    }
    if out.triangles.is_empty() {
        return Err("Nothing is left to wrap at this size".into());
    }
    Ok(out)
}

/// Solve a symmetric 3 x 3 system in the directions that matter, leaving the others alone.
fn solve(mut a: [[f64; 3]; 3], b: V3) -> V3 {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..12 {
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if a[p][q].abs() < 1e-15 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let t = if theta == 0.0 { 1.0 } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            for k in 0..3 {
                let (x, y) = (a[k][p], a[k][q]);
                (a[k][p], a[k][q]) = (c * x - s * y, s * x + c * y);
            }
            for k in 0..3 {
                let (x, y) = (a[p][k], a[q][k]);
                (a[p][k], a[q][k]) = (c * x - s * y, s * x + c * y);
                let (x, y) = (v[k][p], v[k][q]);
                (v[k][p], v[k][q]) = (c * x - s * y, s * x + c * y);
            }
        }
    }
    let top = a[0][0].abs().max(a[1][1].abs()).max(a[2][2].abs());
    let mut x = [0.0; 3];
    for i in 0..3 {
        if a[i][i].abs() > 0.05 * top {
            let e = [v[0][i], v[1][i], v[2][i]];
            x = add(x, mul(e, dot(e, b) / a[i][i]));
        }
    }
    x
}

// Corner c of a box is at (c & 1, c >> 1 & 1, c >> 2)
const EDGES: [(usize, usize); 12] =
    [(0, 1), (2, 3), (4, 5), (6, 7), (0, 2), (1, 3), (4, 6), (5, 7), (0, 4), (1, 5), (2, 6), (3, 7)];
const FACES: [[usize; 4]; 6] = [[0, 2, 6, 4], [1, 3, 7, 5], [0, 1, 5, 4], [2, 3, 7, 6], [0, 1, 3, 2], [4, 5, 7, 6]];

fn edge_of(a: usize, b: usize) -> usize {
    EDGES.iter().position(|e| *e == (a.min(b), a.max(b))).unwrap()
}

/// The crossed edges of a box, sorted into the sheets of surface that pass through it. Where a face of the box has
/// two sheets in it, each wet corner is cut off on its own; the box on the other side does the same.
fn sheets(wet: &[bool; 8]) -> Vec<Vec<usize>> {
    let mut group: [usize; 12] = std::array::from_fn(|e| e);
    fn root(g: &[usize; 12], mut e: usize) -> usize {
        while g[e] != e {
            e = g[e];
        }
        e
    }
    for f in FACES {
        let crossed: Vec<usize> = (0..4).filter(|k| wet[f[*k]] != wet[f[(*k + 1) % 4]]).collect();
        let edge = |k: usize| edge_of(f[k % 4], f[(k + 1) % 4]);
        let pairs = match crossed.len() {
            2 => vec![(edge(crossed[0]), edge(crossed[1]))],
            4 => {
                let w = if wet[f[0]] { 0 } else { 1 };
                vec![(edge(w + 3), edge(w)), (edge(w + 1), edge(w + 2))]
            }
            _ => vec![],
        };
        for (a, b) in pairs {
            let (a, b) = (root(&group, a), root(&group, b));
            group[a.max(b)] = a.min(b);
        }
    }
    let mut out: Vec<Vec<usize>> = vec![vec![]; 12];
    for (e, (a, b)) in EDGES.iter().enumerate() {
        if wet[*a] != wet[*b] {
            out[root(&group, e)].push(e);
        }
    }
    out.retain(|s| !s.is_empty());
    out
}

fn contour(grid: &Grid, wet: &[bool], tree: &Tree) -> Surface {
    let surface = tree.surface;
    let n = grid.n;
    let mut names = surface.names.clone();
    names.push("cover".into());
    let cover = names.len() as u32 - 1;
    let mut out = Surface { names, ..Default::default() };
    let offset = |c: usize| (((c & 1) * n[1]) + (c >> 1 & 1)) * n[2] + (c >> 2);
    // The vertex for each crossed edge of each box
    let mut vertex: HashMap<(usize, usize), u32> = HashMap::new();
    let mut held: Vec<bool> = vec![];
    for x in 0..n[0] - 1 {
        for y in 0..n[1] - 1 {
            for z in 0..n[2] - 1 {
                let base = (x * n[1] + y) * n[2] + z;
                let sign: [bool; 8] = std::array::from_fn(|c| wet[base + offset(c)]);
                if sign.iter().all(|s| *s == sign[0]) {
                    continue;
                }
                for list in sheets(&sign) {
                    // Where the surface passes each edge, and which way it faces there
                    let hits: Vec<(V3, Option<V3>)> = list
                        .iter()
                        .map(|e| {
                            let (a, b) = EDGES[*e];
                            let (i, j) = if sign[a] { (a, b) } else { (b, a) };
                            let (i, j) = (base + offset(i), base + offset(j));
                            let (a, b) = (grid.at(i), grid.at(j));
                            match tree.first_between(a, b) {
                                Some((s, t)) => (add(a, mul(sub(b, a), s)), Some(unit(surface.area(t as usize)))),
                                None => {
                                    let (x, y) = (grid.distance[i] as f64, grid.distance[j] as f64);
                                    (add(a, mul(sub(b, a), x / (x + y).max(1e-300))), None)
                                }
                            }
                        })
                        .collect();
                    let centre = mean(hits.iter().map(|h| h.0));
                    let whole = hits.iter().all(|h| h.1.is_some());
                    let mut p = centre;
                    if whole {
                        let (mut m, mut r) = ([[0.0; 3]; 3], [0.0; 3]);
                        for (q, normal) in hits.iter().filter_map(|h| h.1.map(|n| (h.0, n))) {
                            for i in 0..3 {
                                for j in 0..3 {
                                    m[i][j] += normal[i] * normal[j];
                                }
                            }
                            r = add(r, mul(normal, dot(normal, sub(q, centre))));
                        }
                        let q = add(centre, solve(m, r));
                        if dist(q, centre) < 1.2 * grid.size {
                            p = q;
                        }
                    }
                    let mut on = false;
                    if let Some((_, q, d)) = tree.nearest(p, 0.9 * grid.size) {
                        if whole || d < 0.3 * grid.size {
                            (p, on) = (q, true);
                        }
                    }
                    let id = out.points.len() as u32;
                    out.points.push(p);
                    held.push(on);
                    vertex.extend(list.into_iter().map(|e| ((base, e), id)));
                }
            }
        }
    }
    // Four boxes meet at every crossed edge of the grid: a square between their vertices
    for i in 0..wet.len() {
        let at = [i / (n[1] * n[2]), i / n[2] % n[1], i % n[2]];
        for axis in 0..3 {
            let mut d = [0isize; 3];
            d[axis] = 1;
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            let Some(j) = grid.step(i, d) else { continue };
            if wet[i] == wet[j] || at[u] == 0 || at[v] == 0 {
                continue;
            }
            let mut q = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(a, b)| {
                let mut c = at;
                c[u] -= a;
                c[v] -= b;
                let mut from = [0; 3];
                (from[u], from[v]) = (a, b);
                let corner = from[0] | from[1] << 1 | from[2] << 2;
                vertex[&((c[0] * n[1] + c[1]) * n[2] + c[2], edge_of(corner, corner | 1 << axis))]
            });
            // These four go round the axis against the clock, seen from its far end
            if wet[i] {
                q.reverse();
            }
            let p = q.map(|k| out.points[k as usize]);
            let two = if dist(p[0], p[2]) <= dist(p[1], p[3]) {
                [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]
            } else {
                [[q[1], q[2], q[3]], [q[1], q[3], q[0]]]
            };
            for t in two {
                let m = mean(t.map(|k| out.points[k as usize]));
                let on = t.iter().filter(|k| held[**k as usize]).count();
                let solid = match tree.nearest(m, 0.7 * grid.size) {
                    Some((s, _, _)) if on >= 2 => surface.solid[s as usize],
                    _ => cover,
                };
                out.triangles.push(t);
                out.solid.push(solid);
            }
        }
    }
    // Even out the covers, which have no surface of their own to follow
    let mut next: Vec<Vec<u32>> = vec![vec![]; out.points.len()];
    for t in &out.triangles {
        for k in 0..3 {
            next[t[k] as usize].push(t[(k + 1) % 3]);
        }
    }
    for _ in 0..10 {
        let old = out.points.clone();
        for (i, p) in out.points.iter_mut().enumerate() {
            if !held[i] && !next[i].is_empty() {
                *p = mean(next[i].iter().map(|j| old[*j as usize]));
            }
        }
    }
    out
}
