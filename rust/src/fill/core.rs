//! Cubes for the inside of a volume: an octree whose cells grow with the distance from the surface, kept a few rows
//! away from it. Neighbours differ by one halving at most, and the outside of the cubes is a surface without pinches,
//! so that something else can fill the space between.

use super::assemble::Parts;
use super::par;
use crate::surface::*;
use crate::vec3::*;
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

/// Places are packed into one number, for which a multiplication spreads well enough.
#[derive(Default)]
pub struct Quick(u64);
impl Hasher for Quick {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for b in bytes {
            self.write_u64(*b as u64);
        }
    }
    fn write_u64(&mut self, x: u64) {
        let y = (self.0 ^ x).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        self.0 = y ^ (y >> 29);
    }
}
type Places<T> = HashMap<u64, T, BuildHasherDefault<Quick>>;

pub struct Wish {
    /// Largest cube.
    pub largest: f64,
    /// How much longer edges get per length away from the surface.
    pub growth: f64,
    /// Rows of other cells left between the surface and the cubes.
    pub rows: f64,
}

pub struct Core {
    pub cells: usize,
    /// Faces between cubes.
    pub inner: Parts,
    /// The outside of the cubes, pointing into them, with the points of finer neighbours on their edges.
    pub polygons: Vec<Vec<u32>>,
    pub cell: Vec<u32>,
    pub centres: Vec<V3>,
    /// Edges of the cubes, and the cubes round each against the clock as its second point is looked at from the
    /// first. True when they go all the way round; otherwise the first follows the gap.
    pub edges: Vec<([u32; 2], Vec<u32>, bool)>,
    /// The polygons in triangles.
    pub triangles: Vec<[u32; 3]>,
    pub polygon: Vec<u32>,
}

type P = [i64; 3];
fn pack(p: P) -> u64 {
    // One step of room below zero
    ((p[0] + 1) as u64) | ((p[1] + 1) as u64) << 21 | ((p[2] + 1) as u64) << 42
}
fn unpack(k: u64) -> P {
    [0, 21, 42].map(|s| (k >> s & 0x1f_ffff) as i64 - 1)
}

struct Leaves(Places<u32>);

impl Leaves {
    /// The cube that covers the unit at `p`, if it is at least as large as `least`.
    fn over(&self, p: P, least: i64, most: i64) -> Option<(P, i64)> {
        let mut c = least;
        while c <= most {
            let q = p.map(|x| x.div_euclid(c) * c);
            if q.iter().all(|x| *x >= -1) && self.0.get(&pack(q)) == Some(&(c as u32)) {
                return Some((q, c));
            }
            c *= 2;
        }
        None
    }
}

/// Cubes inside `front`, which points out of the volume. Points are added to `points`.
pub fn fill(front: &Surface, wish: &Wish, points: &mut Vec<V3>) -> Option<Core> {
    let tree = Tree::new(front);
    let length: Vec<f64> = par::map(front.triangles.len(), |t| {
        let [a, b, c] = front.corners(t);
        (dist(a, b) + dist(b, c) + dist(c, a)) / 3.0
    });
    let mut sorted = length.clone();
    sorted.sort_unstable_by(f64::total_cmp);
    let small = sorted[sorted.len() / 50];
    let (low, high) = bounds(front.triangles.iter().flatten().map(|p| front.points[*p as usize]));
    let largest = wish.largest.max(small);
    let mut most = 1i64;
    while largest / most as f64 > 1.1 * small && most < 1 << 12 {
        most *= 2;
    }
    let unit_size = largest / most as f64;
    // The grid's middle is the volume's
    let count = [0, 1, 2].map(|k| ((high[k] - low[k]) / largest).ceil().max(1.0) as i64);
    let origin = [0, 1, 2].map(|k| 0.5 * (low[k] + high[k]) - 0.5 * count[k] as f64 * largest);
    if count.iter().any(|n| n * most >= 0x1f_fff0) {
        return None;
    }
    let place = |p: [f64; 3]| [0, 1, 2].map(|k| origin[k] + unit_size * p[k]);

    fn visit(
        at: P,
        c: i64,
        inside: bool,
        of: &(Tree, &[f64], &Wish, f64, f64, &(dyn Fn(V3) -> V3 + Sync)),
        out: &mut Vec<(u64, u32)>,
    ) {
        let (tree, length, wish, unit_size, largest, place) = of;
        let size = c as f64 * unit_size;
        let half = 0.8661 * size;
        let p = place(at.map(|x| x as f64 + 0.5 * c as f64));
        let Some((t, _, d)) = tree.nearest(p, f64::MAX) else { return };
        let mut inside = inside;
        if d > half && !inside {
            if tree.winding(p) < 0.5 {
                return;
            }
            inside = true;
        }
        let l = length[t as usize];
        if inside {
            let wanted = (l + wish.growth * d).min(*largest);
            // As far as the nearest of its corners, in rows of what lies between
            // Cubes finer than the surface would only add cells
            if size >= 0.7 * l && size <= 1.05 * wanted && d - half >= 0.8 * wish.rows * l.max(0.5 * size) {
                out.push((pack(at), c as u32));
                return;
            }
        }
        if c > 1 {
            let h = c / 2;
            for i in 0..8i64 {
                visit([at[0] + h * (i & 1), at[1] + h * (i >> 1 & 1), at[2] + h * (i >> 2)], h, inside, of, out);
            }
        }
    }
    let of = (tree, &length[..], wish, unit_size, largest, &place as &(dyn Fn(V3) -> V3 + Sync));
    let roots = (count[0] * count[1] * count[2]) as usize;
    let found = par::map_each(roots, |i| {
        let i = i as i64;
        let at = [i % count[0], i / count[0] % count[1], i / count[0] / count[1]].map(|x| x * most);
        let mut out = vec![];
        visit(at, most, false, &of, &mut out);
        out
    });
    let mut leaves = Leaves(found.into_iter().flatten().collect());
    halve(&mut leaves, most);
    while unpinch(&mut leaves, most) {}
    if leaves.0.is_empty() {
        return None;
    }
    let mut list: Vec<(u64, u32)> = leaves.0.iter().map(|(k, c)| (*k, *c)).collect();
    list.sort_unstable();

    // Sides that meet finer cubes are in four pieces
    const SIDES: [(usize, bool); 6] = [(0, false), (0, true), (1, false), (1, true), (2, false), (2, true)];
    // The two directions across a side, so that first x second points out of the cube
    let across = |axis: usize, up: bool| if up { ((axis + 1) % 3, (axis + 2) % 3) } else { ((axis + 2) % 3, (axis + 1) % 3) };
    let step = |p: P, axis: usize, by: i64| {
        let mut q = p;
        q[axis] += by;
        q
    };
    let has = |p: P, c: i64| p.iter().all(|x| *x >= -1) && leaves.0.get(&pack(p)) == Some(&(c as u32));
    let finer = |at: P, c: i64, axis: usize, up: bool| -> [bool; 4] {
        if c < 2 {
            return [false; 4];
        }
        let h = c / 2;
        let (u, v) = across(axis, up);
        let base = step(at, axis, if up { c } else { -h });
        [0, 1, 2, 3].map(|i| has(step(step(base, u, h * (i & 1)), v, h * (i >> 1)), h))
    };
    let mut corners: HashSet<u64, BuildHasherDefault<Quick>> = Default::default();
    for part in par::ranges(list.len(), 1024, |r| {
        let mut out = vec![];
        for (k, c) in &list[r] {
            let (at, c) = (unpack(*k), *c as i64);
            for i in 0..8i64 {
                out.push(pack([at[0] + c * (i & 1), at[1] + c * (i >> 1 & 1), at[2] + c * (i >> 2)]));
            }
            for (axis, up) in SIDES {
                if finer(at, c, axis, up).contains(&true) {
                    let (u, v) = across(axis, up);
                    let base = step(at, axis, if up { c } else { 0 });
                    for i in 0..9i64 {
                        out.push(pack(step(step(base, u, c / 2 * (i % 3)), v, c / 2 * (i / 3))));
                    }
                }
            }
        }
        out
    }) {
        corners.extend(part);
    }
    // Faces as places on the grid: corners, cube, and the cube behind or none
    type Face = (Vec<u64>, u32, Option<u32>);
    let number: Places<u32> = list.iter().enumerate().map(|(i, (k, _))| (*k, i as u32)).collect();
    let faces: Vec<Face> = par::ranges(list.len(), 512, |r| {
        let mut out: Vec<Face> = vec![];
        for i in r {
            let (at, c) = (unpack(list[i].0), list[i].1 as i64);
            for (axis, up) in SIDES {
                let (u, v) = across(axis, up);
                let base = step(at, axis, if up { c } else { 0 });
                let square = |from: P, c: i64| -> Vec<u64> {
                    let ring = [from, step(from, u, c), step(step(from, u, c), v, c), step(from, v, c)];
                    let mut f = vec![];
                    for k in 0..4 {
                        let (a, b) = (ring[k], ring[(k + 1) % 4]);
                        f.push(pack(a));
                        if c > 1 {
                            let m = pack([0, 1, 2].map(|j| (a[j] + b[j]) / 2));
                            if corners.contains(&m) {
                                f.push(m);
                            }
                        }
                    }
                    f
                };
                let split = finer(at, c, axis, up);
                if split.contains(&true) {
                    let h = c / 2;
                    for (q, there) in split.into_iter().enumerate() {
                        if !there {
                            let q = q as i64;
                            out.push((square(step(step(base, u, h * (q & 1)), v, h * (q >> 1)), h), i as u32, None));
                        }
                    }
                    continue;
                }
                let behind = step(at, axis, if up { c } else { -1 });
                match leaves.over(behind, c, most) {
                    // One of two alike has the face, and the finer of two that differ
                    Some((q, s)) => {
                        let j = number[&pack(q)];
                        if s > c || j > i as u32 {
                            out.push((square(base, c), i as u32, Some(j)));
                        }
                    }
                    None => out.push((square(base, c), i as u32, None)),
                }
            }
        }
        out
    })
    .into_iter()
    .flatten()
    .collect();

    let mut core = Core {
        cells: list.len(),
        inner: Parts::default(),
        polygons: vec![],
        cell: vec![],
        centres: list.iter().map(|(k, c)| place(unpack(*k).map(|x| x as f64 + 0.5 * *c as f64))).collect(),
        edges: vec![],
        triangles: vec![],
        polygon: vec![],
    };
    let mut known: Places<u32> = Default::default();
    for (f, i, j) in faces {
        let mut ids: Vec<u32> = f
            .iter()
            .map(|k| {
                *known.entry(*k).or_insert_with(|| {
                    points.push(place(unpack(*k).map(|x| x as f64)));
                    points.len() as u32 - 1
                })
            })
            .collect();
        match j {
            Some(j) => core.inner.face(&ids, i, j),
            None => {
                ids.reverse();
                let q = core.polygons.len() as u32;
                for t in cut(&ids, points, unpack(f[0]).iter().sum::<i64>() & 1 == 0) {
                    core.triangles.push(t);
                    core.polygon.push(q);
                }
                core.polygons.push(ids);
                core.cell.push(i);
            }
        }
    }
    // Edges, in two where a finer cube has a corner on them
    let mut lines: Vec<(u64, u64)> = par::ranges(list.len(), 1024, |r| {
        let mut out = vec![];
        for (k, c) in &list[r] {
            let (at, c) = (unpack(*k), *c as i64);
            for axis in 0..3 {
                for i in 0..4i64 {
                    let from = step(step(at, (axis + 1) % 3, c * (i & 1)), (axis + 2) % 3, c * (i >> 1));
                    let (a, m, b) = (pack(from), pack(step(from, axis, c / 2)), pack(step(from, axis, c)));
                    if c > 1 && corners.contains(&m) {
                        out.extend([(a, m), (m, b)]);
                    } else {
                        out.push((a, b));
                    }
                }
            }
        }
        out
    })
    .into_iter()
    .flatten()
    .collect();
    lines.sort_unstable();
    lines.dedup();
    core.edges = par::map(lines.len(), |i| {
        let (a, b) = (unpack(lines[i].0), unpack(lines[i].1));
        let axis = (0..3).find(|k| a[*k] != b[*k]).unwrap();
        // The four places round it, against the clock
        let round = [(0, 0), (-1, 0), (-1, -1), (0, -1)].map(|(u, v)| {
            leaves.over(step(step(a, (axis + 1) % 3, u), (axis + 2) % 3, v), 1, most).map(|q| number[&pack(q.0)])
        });
        let gap = (0..4).find(|k| round[*k].is_none() && round[(*k + 1) % 4].is_some());
        let from = gap.map_or(0, |k| k + 1);
        let mut cubes: Vec<u32> = (0..4).filter_map(|k| round[(from + k) % 4]).collect();
        cubes.dedup();
        if gap.is_none() && cubes.len() > 1 && cubes[0] == *cubes.last().unwrap() {
            cubes.pop();
        }
        ([known[&lines[i].0], known[&lines[i].1]], cubes, gap.is_none())
    });
    Some(core)
}

/// Halve cubes until those that share a face or an edge differ by one halving at most.
fn halve(leaves: &mut Leaves, most: i64) {
    let mut todo: Vec<(u64, u32)> = leaves.0.iter().map(|(k, c)| (*k, *c)).collect();
    // The finest first, so that what they force is seen by the rest
    todo.sort_unstable_by_key(|x| (std::cmp::Reverse(x.1), x.0));
    while let Some((k, c)) = todo.pop() {
        if leaves.0.get(&k) != Some(&c) {
            continue;
        }
        let (at, c) = (unpack(k), c as i64);
        for i in 0..27i64 {
            let d = [i % 3 - 1, i / 3 % 3 - 1, i / 9 - 1];
            if !(1..=2).contains(&d.iter().filter(|x| **x != 0).count()) {
                continue;
            }
            let p = [0, 1, 2].map(|j| at[j] + if d[j] > 0 { c } else { d[j] });
            while let Some((q, s)) = leaves.over(p, 4 * c, most) {
                leaves.0.remove(&pack(q));
                let h = s / 2;
                for i in 0..8i64 {
                    let child = pack([q[0] + h * (i & 1), q[1] + h * (i >> 1 & 1), q[2] + h * (i >> 2)]);
                    leaves.0.insert(child, h as u32);
                    todo.push((child, h as u32));
                }
            }
        }
    }
}

/// Take cubes away where the outside touches itself in an edge or a point. Says whether there were any.
fn unpinch(leaves: &mut Leaves, most: i64) -> bool {
    let list: Vec<(u64, u32)> = leaves.0.iter().map(|(k, c)| (*k, *c)).collect();
    let one = |set: u8| -> bool {
        // The eight places round a point in one piece, going through faces
        if set == 0 {
            return true;
        }
        let mut seen = 1u8 << set.trailing_zeros();
        loop {
            let mut next = seen;
            for i in 0..8 {
                if seen >> i & 1 == 1 {
                    for b in [1, 2, 4] {
                        next |= 1 << (i ^ b) & set;
                    }
                }
            }
            if next == seen {
                return seen == set;
            }
            seen = next;
        }
    };
    let mut gone: Vec<u64> = par::ranges(list.len(), 512, |r| {
        let mut out = vec![];
        for (k, c) in &list[r] {
            let (at, c) = (unpack(*k), *c as i64);
            for i in 0..8i64 {
                let corner = [at[0] + c * (i & 1), at[1] + c * (i >> 1 & 1), at[2] + c * (i >> 2)];
                let mut set = 0u8;
                let mut round = vec![];
                for j in 0..8i64 {
                    let unit = [corner[0] - 1 + (j & 1), corner[1] - 1 + (j >> 1 & 1), corner[2] - 1 + (j >> 2)];
                    if let Some((q, s)) = leaves.over(unit, 1, most) {
                        set |= 1 << j;
                        round.push((s, pack(q)));
                    }
                }
                if !(one(set) && one(!set)) {
                    round.sort_unstable();
                    // The finest of them; taking all would eat into large cubes
                    out.extend(round.iter().filter(|x| x.0 == round[0].0).map(|x| x.1));
                }
            }
        }
        out
    })
    .into_iter()
    .flatten()
    .collect();
    gone.sort_unstable();
    gone.dedup();
    for k in &gone {
        leaves.0.remove(k);
    }
    !gone.is_empty()
}

/// A flat polygon in triangles, none of them flat although corners may lie on straight sides.
fn cut(polygon: &[u32], points: &[V3], turn: bool) -> Vec<[u32; 3]> {
    if let [a, b, c, d] = *polygon {
        return if turn { vec![[a, b, c], [a, c, d]] } else { vec![[b, c, d], [b, d, a]] };
    }
    let mut ring = polygon.to_vec();
    let mut out = vec![];
    while ring.len() > 3 {
        let n = ring.len();
        let worth = |i: usize| {
            // How far from flat the triangle at a corner is, and what is left without it
            let t = |a: usize, b: usize, c: usize| {
                let [a, b, c] = [a, b, c].map(|k| points[ring[k % n] as usize]);
                norm(cross(sub(b, a), sub(c, a))) / (dist(a, b).max(dist(b, c)).max(dist(c, a))).powi(2)
            };
            let own = t(i + n - 1, i, i + 1);
            // The neighbours may not become flat corners of a last triangle
            let after = if n == 4 { t(i + 1, i + 2, i + 3) } else { 1.0 };
            own.min(after)
        };
        let i = (0..n).max_by(|a, b| worth(*a).total_cmp(&worth(*b))).unwrap();
        out.push([ring[(i + n - 1) % n], ring[i], ring[(i + 1) % n]]);
        ring.remove(i);
    }
    out.push([ring[0], ring[1], ring[2]]);
    out
}
