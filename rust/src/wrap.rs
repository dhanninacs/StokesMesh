//! Shrink-wrapping: a closed surface around, or inside, whatever triangles there are, with small gaps covered.
//!
//! The distance to the triangles is worked out on a grid. Everything that can be reached from the side the fluid is on,
//! by a ball that does not fit through the gaps to be covered, is fluid; the wrap is the border of what the ball can
//! touch. Its points are put on the triangles, and on their edges and corners, by dual contouring (Ju and others, ACM
//! Transactions on Graphics 21, 2002).

use crate::mesh::Result;
use crate::fill::par;
use crate::surface::*;
use crate::vec3::*;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, HashSet, VecDeque};

pub struct Grid {
    /// Where the planes of points are along each axis.
    lines: [Vec<f64>; 3],
    /// The wider of the two steps beside each of those.
    steps: [Vec<f64>; 3],
    /// The shortest step.
    pub size: f64,
    n: [usize; 3],
    /// Distance to the nearest triangle, no more than the band it was worked out in.
    distance: Vec<f32>,
}

/// Finer steps wherever these solids are, along each axis. The steps grow by `growth` of the distance from them.
#[derive(Default)]
pub struct Finer {
    pub on: Vec<(u32, f64)>,
    pub growth: f64,
}

/// The most grid points, about 1 GB of them.
const MOST: f64 = 1.5e8;

impl Grid {
    pub fn new(surface: &Surface, tree: &Tree, size: f64, band: f64) -> Result<Grid> {
        Grid::finer(surface, tree, size, &Finer::default(), |_| band)
    }

    /// `band` is how far from the triangles distances are wanted, by the length of the steps there.
    pub fn finer(surface: &Surface, tree: &Tree, size: f64, finer: &Finer, band: impl Fn(f64) -> f64 + Sync) -> Result<Grid> {
        let (low, high) = bounds(surface.points.iter().copied());
        if !(size > 0.0 && finer.on.iter().all(|x| x.1 > 0.0)) {
            return Err("The size has to be above zero".into());
        }
        let margin = band(size) + 2.0 * size;
        // Off the round numbers drawings are made of, so that no grid point lies exactly on a wall
        let low = [0, 1, 2].map(|k| low[k] - margin - size * [0.317, 0.411, 0.273][k]);
        let high = high.map(|x| x + margin);
        let near: Vec<(V3, V3, f64)> = finer
            .on
            .iter()
            .filter(|x| x.1 < size)
            .map(|(s, h)| {
                let own = (0..surface.triangles.len()).filter(|t| surface.solid[*t] == *s).flat_map(|t| surface.corners(t));
                let (a, b) = bounds(own);
                (a.map(|x| x - 4.0 * h), b.map(|x| x + 4.0 * h), *h)
            })
            .collect();
        let step = |k: usize, x: f64| {
            let far = |(a, b, h): &(V3, V3, f64)| h + finer.growth.max(0.05) * (a[k] - x).max(x - b[k]).max(0.0);
            near.iter().map(far).fold(size, f64::min)
        };
        let mut lines: [Vec<f64>; 3] = Default::default();
        for k in 0..3 {
            if near.is_empty() {
                let n = ((high[k] - low[k]) / size).ceil() + 1.0;
                if n < MOST {
                    lines[k] = (0..n as usize).map(|i| low[k] + size * i as f64).collect();
                    continue;
                }
            }
            let mut x = low[k];
            while x < high[k] && !near.is_empty() && (lines[k].len() as f64) < MOST {
                lines[k].push(x);
                x += step(k, x).min(step(k, x + step(k, x)));
            }
            lines[k].push(x);
        }
        let n = [0, 1, 2].map(|k| lines[k].len());
        let total = n.iter().map(|n| *n as f64).product::<f64>();
        if total > MOST || (near.is_empty() && (0..3).any(|k| n[k] == 1)) {
            let least = near.iter().map(|x| x.2).fold(size, f64::min);
            let total = [0, 1, 2].map(|k| ((high[k] - low[k]) / size).ceil() + 1.0).iter().product::<f64>().max(total);
            let help = if near.is_empty() {
                "Use a larger --size, and --on name size for the parts that have to be finer"
            } else {
                "Use a larger size, or --on for a smaller part"
            };
            return Err(format!("A size of {least} needs {total:.0} grid points, more than 150 million. {help}"));
        }
        let steps = [0, 1, 2].map(|k| {
            let l = &lines[k];
            let wide = |i: usize| if near.is_empty() { size } else { l[i + 1] - l[i] };
            (0..l.len()).map(|i| wide(i.max(1) - 1).max(wide(i.min(l.len() - 2)))).collect::<Vec<f64>>()
        });
        let grid = Grid { size: near.iter().map(|x| x.2).fold(size, f64::min), lines, steps, n, distance: vec![] };
        let (grid, band) = (&grid, &band);
        let mut distance = vec![0f32; n.iter().product()];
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
                            let p = grid.at(r * n[2] + j);
                            let own = band(grid.local(r * n[2] + j));
                            let d = tree.nearest(p, 4.0 * own).map_or(4.0 * own, |x| x.2);
                            row[j] = d.min(own) as f32;
                            j += 1;
                            // The next points cannot be nearer than this allows
                            while d > own && j < row.len() {
                                let other = band(grid.local(r * n[2] + j));
                                if d - (grid.lines[2][j] - p[2]) < other {
                                    break;
                                }
                                row[j] = other as f32;
                                j += 1;
                            }
                        }
                    }
                });
            }
        });
        let Grid { lines, steps, size, .. } = grid;
        Ok(Grid { lines: lines.clone(), steps: steps.clone(), size: *size, n, distance })
    }

    fn place(&self, i: usize) -> [usize; 3] {
        [i / (self.n[1] * self.n[2]), i / self.n[2] % self.n[1], i % self.n[2]]
    }

    pub fn at(&self, i: usize) -> V3 {
        let at = self.place(i);
        [0, 1, 2].map(|k| self.lines[k][at[k]])
    }

    /// The longest step from this point.
    fn local(&self, i: usize) -> f64 {
        let at = self.place(i);
        (0..3).map(|k| self.steps[k][at[k]]).fold(0.0, f64::max)
    }

    fn step(&self, i: usize, d: [isize; 3]) -> Option<usize> {
        let at = self.place(i);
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
            let l = &self.lines[k];
            if !(p[k] >= l[0] && p[k] <= l[l.len() - 1]) {
                return Err(format!("The point ({} {} {}) is outside the box around the surface", p[0], p[1], p[2]));
            }
            let x = l.partition_point(|x| *x < p[k]).max(1);
            i = i * self.n[k] + if p[k] - l[x - 1] < l[x] - p[k] { x - 1 } else { x };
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
    let room = |i: usize| {
        let (p, least) = (grid.at(i), 0.51 * grid.local(i));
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
            if away <= room(c).max(room(j)) + grid.local(j) && tree.first_between(grid.at(i), grid.at(j)).is_none() {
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
                deep = dist(grid.at(a), grid.at(from)) > 0.8 * room(from) + grid.local(a);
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
pub fn wrap(
    surface: &Surface,
    size: f64,
    finer: &Finer,
    gap: f64,
    inside: Option<V3>,
    only: Option<(V3, V3)>,
) -> Result<Surface> {
    let tree = Tree::new(surface);
    let grid = Grid::finer(surface, &tree, size, finer, |h| (0.5 * gap).max(0.51 * h) + 2.0 * h)?;
    let mut wet = fluid(&grid, &tree, inside, gap, only)?;
    single(&grid, &mut wet);
    let mut out = contour(&grid, &wet, &tree, gap > 0.0);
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

/// How much of each solid's area the wrap follows, 0 to 1. A solid can be out of its reach: behind a gap that was
/// covered, or inside another one.
pub fn followed(surface: &Surface, wrapped: &Surface, size: f64, finer: &Finer) -> Vec<f64> {
    const SAMPLES: usize = 2000;
    let tree = Tree::new(wrapped);
    let mut of: Vec<Vec<u32>> = vec![vec![]; surface.names.len()];
    for (t, s) in surface.solid.iter().enumerate() {
        of[*s as usize].push(t as u32);
    }
    let share = |(solid, list): (usize, &Vec<u32>)| {
        let area: Vec<f64> = list.iter().map(|t| norm(surface.area(*t as usize))).collect();
        let step = area.iter().sum::<f64>() / SAMPLES as f64;
        if step <= 0.0 {
            return 1.0;
        }
        // Points spread evenly over the area, in the order of the triangles
        let (mut at, mut done) = (vec![], 0.0);
        for (t, a) in list.iter().zip(&area) {
            let [p, q, r] = surface.corners(*t as usize);
            while (at.len() as f64 + 0.5) * step < done + a {
                let k = at.len() as f64;
                let (u, v) = ((0.754_877_666 * k).fract().sqrt(), (0.569_840_291 * k).fract());
                at.push(add(mul(p, 1.0 - u), add(mul(q, u * (1.0 - v)), mul(r, u * v))));
            }
            done += a;
        }
        let h = finer.on.iter().find(|x| x.0 as usize == solid).map_or(size, |x| x.1.min(size));
        let near = par::map(at.len(), |i| tree.any_within(at[i], 1.5 * h));
        near.iter().filter(|x| **x).count() as f64 / at.len().max(1) as f64
    };
    of.iter().enumerate().map(share).collect()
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

/// Two boxes side by side can both join the two sheets that pass through the face between them. Their points would then
/// have one edge for four triangles, so one wet corner of such a face is made dry.
fn single(grid: &Grid, wet: &mut [bool]) {
    let n = grid.n;
    let ahead = [n[1] * n[2], n[2], 1];
    let corners = |wet: &[bool], base: usize| -> [bool; 8] {
        std::array::from_fn(|c| wet[base + (c & 1) * ahead[0] + (c >> 1 & 1) * ahead[1] + (c >> 2)])
    };
    // Whether the face's four crossed edges are all in one sheet of the box
    let joined = |sign: &[bool; 8], face: usize| {
        let f = FACES[face];
        let edges: [usize; 4] = std::array::from_fn(|k| edge_of(f[k], f[(k + 1) % 4]));
        sheets(sign).iter().any(|s| edges.iter().all(|e| s.contains(e)))
    };
    for _ in 0..50 {
        let mut dry = vec![];
        for base in 0..wet.len() {
            let at = grid.place(base);
            for axis in 0..3 {
                let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                if at[axis] == 0 || (0..3).any(|k| at[k] + 1 >= n[k]) {
                    continue;
                }
                let q = [base, base + ahead[u], base + ahead[u] + ahead[v], base + ahead[v]];
                let w = q.map(|i| wet[i]);
                if w[0] == w[1] || w[0] != w[2] || w[1] != w[3] {
                    continue;
                }
                if joined(&corners(wet, base), 2 * axis) && joined(&corners(wet, base - ahead[axis]), 2 * axis + 1) {
                    let two = if w[0] { [q[0], q[2]] } else { [q[1], q[3]] };
                    dry.push(if grid.distance[two[0]] <= grid.distance[two[1]] { two[0] } else { two[1] });
                }
            }
        }
        if dry.is_empty() {
            return;
        }
        for i in dry {
            wet[i] = false;
        }
    }
}

/// Points that make triangles pass through each other, or fold them onto each other, moved back towards the middle of
/// their boxes: with all of them there the sheets are apart.
/// Where the surface that is wrapped has edges as sharp as a fold.
struct Sharp {
    size: f64,
    near: HashSet<[i64; 3]>,
}

impl Sharp {
    fn new(surface: &Surface, size: f64) -> Sharp {
        let mut out = Sharp { size: 2.0 * size, near: HashSet::new() };
        for l in surface.sides().chunk_by(same_edge) {
            let [(a, b, s, _), (_, _, t, _)] = l[..] else { continue };
            let (p, q) = (surface.points[a as usize], surface.points[b as usize]);
            let long = dist(p, q);
            let n = [s, t].map(|t| surface.area(t as usize));
            // The way a needle faces means nothing
            if n.iter().any(|n| norm(*n) < 1e-3 * long * long) || dot(unit(n[0]), unit(n[1])) > -0.8 {
                continue;
            }
            let steps = (long / size).ceil().clamp(1.0, 1e5) as usize;
            for k in 0..=steps {
                out.near.insert(out.bin(add(p, mul(sub(q, p), k as f64 / steps as f64))));
            }
        }
        out
    }
    fn bin(&self, p: V3) -> [i64; 3] {
        p.map(|x| (x / self.size).floor() as i64)
    }
    fn at(&self, p: V3) -> bool {
        let c = self.bin(p);
        (0..27).any(|k| self.near.contains(&[c[0] + k % 3 - 1, c[1] + k / 3 % 3 - 1, c[2] + k / 9 - 1]))
    }
    /// Triangles that lie almost flat on their neighbour, where there is no such edge in what is wrapped.
    fn flaps(&self, out: &Surface) -> Vec<(u32, u32)> {
        let sides = out.sides();
        let of = |l: &[Side]| match l[..] {
            [(a, b, s, _), (_, _, t, _)] => {
                let n = [s, t].map(|t| unit(out.area(t as usize)));
                let at = mul(add(out.points[a as usize], out.points[b as usize]), 0.5);
                (dot(n[0], n[1]) < -0.9 && !self.at(at)).then_some((s, t))
            }
            _ => None,
        };
        sides.chunk_by(same_edge).filter_map(of).collect()
    }
}

/// Give the open pieces of these solids a thickness: a sheet is no wall to what is round it on both sides.
pub fn thickened(surface: &Surface, sheets: &[(u32, f64)]) -> Surface {
    let mut out = surface.clone();
    for (solid, by) in sheets {
        let mine: Vec<usize> = (0..out.triangles.len()).filter(|t| out.solid[*t] == *solid).collect();
        let own = Surface {
            points: out.points.clone(),
            triangles: mine.iter().map(|t| out.triangles[*t]).collect(),
            solid: vec![*solid; mine.len()],
            names: out.names.clone(),
        };
        let (n, piece) = own.pieces();
        let mut open = vec![false; n];
        for l in own.sides().chunk_by(same_edge).filter(|l| l.len() == 1) {
            open[piece[l[0].2 as usize] as usize] = true;
        }
        let mut sheet = Surface { points: own.points.clone(), names: own.names.clone(), ..Default::default() };
        let mut gone = vec![false; out.triangles.len()];
        for (i, t) in mine.iter().enumerate().filter(|(i, _)| open[piece[*i] as usize]) {
            sheet.triangles.push(own.triangles[i]);
            sheet.solid.push(*solid);
            gone[*t] = true;
        }
        let sheet = thicken(&sheet, *by);
        let shift = out.points.len() as u32;
        let mut left = gone.iter().map(|g| !g);
        out.triangles.retain(|_| left.next().unwrap());
        let mut left = gone.iter().map(|g| !g);
        out.solid.retain(|_| left.next().unwrap());
        out.points.extend(&sheet.points);
        out.triangles.extend(sheet.triangles.iter().map(|t| t.map(|p| p + shift)));
        out.solid.extend(&sheet.solid);
    }
    out
}

fn untangle(out: &mut Surface, middle: &[V3], sharp: &Sharp) {
    let mut back = vec![0u8; out.points.len()];
    let made = out.points.clone();
    for round in 0..12 {
        // Which way a needle faces is only rounding
        let real = |t: u32| {
            let p = out.corners(t as usize);
            let long = (0..3).map(|k| dist(p[k], p[(k + 1) % 3])).fold(0.0, f64::max);
            norm(out.area(t as usize)) > 0.01 * long * long
        };
        let folded = crate::skin::folds(out).into_iter().chain(sharp.flaps(out)).filter(|x| real(x.0) && real(x.1));
        let wrong = crossing(out).into_iter().chain(folded);
        let mut points: Vec<u32> = wrong.flat_map(|(a, b)| [a, b]).flat_map(|t| out.triangles[t as usize]).collect();
        if points.is_empty() {
            return;
        }
        points.sort_unstable();
        points.dedup();
        if round > 3 {
            // Those beside them hold on to a place that is no good
            let mut near = vec![false; out.points.len()];
            points.iter().for_each(|p| near[*p as usize] = true);
            let more: Vec<u32> = out.triangles.iter().filter(|t| t.iter().any(|p| near[*p as usize])).flatten().copied().collect();
            points.extend(more);
            points.sort_unstable();
            points.dedup();
        }
        for p in points {
            let p = p as usize;
            back[p] = (back[p] + 1).min(3);
            out.points[p] = add(made[p], mul(sub(middle[p], made[p]), back[p] as f64 / 3.0));
        }
    }
}

fn contour(grid: &Grid, wet: &[bool], tree: &Tree, covers: bool) -> Surface {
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
    let mut middle: Vec<V3> = vec![];
    for x in 0..n[0] - 1 {
        for y in 0..n[1] - 1 {
            for z in 0..n[2] - 1 {
                let base = (x * n[1] + y) * n[2] + z;
                let sign: [bool; 8] = std::array::from_fn(|c| wet[base + offset(c)]);
                if sign.iter().all(|s| *s == sign[0]) {
                    continue;
                }
                let size = [(0, x), (1, y), (2, z)].map(|(k, i)| grid.lines[k][i + 1] - grid.lines[k][i]).into_iter().fold(0.0, f64::max);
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
                        if dist(q, centre) < 1.2 * size {
                            p = q;
                        }
                    }
                    let mut on = false;
                    if let Some((_, q, d)) = tree.nearest(p, 0.9 * size) {
                        if whole || d < 0.3 * size {
                            (p, on) = (q, true);
                        }
                    } else if let Some((_, q, _)) = tree.nearest(centre, 0.9 * size).filter(|_| whole) {
                        // Walls that meet at a flat angle can have their corner far away
                        (p, on) = (q, true);
                    }
                    let id = out.points.len() as u32;
                    out.points.push(p);
                    held.push(on);
                    let half = list.iter().map(|e| EDGES[*e]).map(|(a, b)| mean([grid.at(base + offset(a)), grid.at(base + offset(b))]));
                    middle.push(mean(half));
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
                // Without gaps to cover it is all wall, where a cleft too narrow for the grid was passed by as well
                let solid = match tree.nearest(m, if covers { 0.7 } else { 5.0 } * grid.local(i)) {
                    Some((s, _, _)) if on >= 2 || !covers => surface.solid[s as usize],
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
    untangle(&mut out, &middle, &Sharp::new(surface, grid.steps.iter().flatten().copied().fold(f64::MAX, f64::min)));
    let mut out = crate::skin::without_needles(&out);
    crate::tidy::single(&mut out);
    out
}
