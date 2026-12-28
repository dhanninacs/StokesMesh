//! Triangulated surfaces: reading and writing STL, finding what is near or in the way, and what is wrong with them.

use crate::fill::par;
use crate::mesh::Result;
use crate::vec3::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

#[derive(Clone, Default, Debug)]
pub struct Surface {
    pub points: Vec<V3>,
    pub triangles: Vec<[u32; 3]>,
    /// For each triangle the number of its solid.
    pub solid: Vec<u32>,
    pub names: Vec<String>,
}

impl Surface {
    pub fn read(path: &Path) -> Result<Surface> {
        let bytes = std::fs::read(path).map_err(|e| format!("Cannot read {}: {e}", path.display()))?;
        let mut corners: Vec<(V3, u32)> = vec![];
        let mut names = vec![];
        let count = bytes.get(80..84).map_or(0, |b| u32::from_le_bytes(b.try_into().unwrap()) as usize);
        if bytes.len() == 84 + 50 * count && count > 0 {
            names.push(path.file_stem().map_or("surface".into(), |s| s.to_string_lossy().replace(' ', "_")));
            for t in bytes[84..].chunks_exact(50) {
                for v in 0..3 {
                    let x = |k: usize| {
                        let i = 12 + 12 * v + 4 * k;
                        f32::from_le_bytes(t[i..i + 4].try_into().unwrap()) as f64
                    };
                    corners.push(([x(0), x(1), x(2)], 0));
                }
            }
        } else {
            for line in String::from_utf8_lossy(&bytes).lines() {
                let mut w = line.split_whitespace();
                match w.next() {
                    Some("solid") => names.push(w.next().unwrap_or("surface").to_string()),
                    Some("vertex") => {
                        let v: Vec<f64> = w.filter_map(|x| x.parse().ok()).collect();
                        let v = v.try_into().map_err(|_| format!("{}: a vertex is not three numbers", path.display()))?;
                        corners.push((v, names.len().saturating_sub(1) as u32));
                    }
                    _ => {}
                }
            }
        }
        if corners.is_empty() || corners.len() % 3 != 0 {
            return Err(format!("{} is not an STL file with triangles", path.display()));
        }
        // The same name twice is one solid
        let mut number: BTreeMap<String, u32> = BTreeMap::new();
        let mut unique = vec![];
        let to: Vec<u32> = names
            .iter()
            .map(|n| {
                *number.entry(n.clone()).or_insert_with(|| {
                    unique.push(n.clone());
                    unique.len() as u32 - 1
                })
            })
            .collect();
        let (low, high) = bounds(corners.iter().map(|c| c.0));
        let near = 1e-7 * dist(low, high).max(1e-300);
        let mut s = Surface { names: unique, ..Default::default() };
        let mut at: HashMap<[i64; 3], u32> = HashMap::new();
        let ids: Vec<u32> = corners
            .iter()
            .map(|(p, _)| {
                *at.entry(p.map(|x| (x / near).round() as i64)).or_insert_with(|| {
                    s.points.push(*p);
                    s.points.len() as u32 - 1
                })
            })
            .collect();
        for (i, t) in ids.chunks_exact(3).enumerate() {
            if t[0] != t[1] && t[1] != t[2] && t[2] != t[0] {
                s.triangles.push([t[0], t[1], t[2]]);
                s.solid.push(to.get(corners[3 * i].1 as usize).copied().unwrap_or(0));
            }
        }
        if s.names.is_empty() {
            s.names.push("surface".into());
        }
        Ok(s)
    }

    pub fn write(&self, path: &Path) -> Result<()> {
        use std::fmt::Write as _;
        let mut out = String::with_capacity(self.triangles.len() * 260);
        for (n, name) in self.names.iter().enumerate() {
            if !self.solid.contains(&(n as u32)) {
                continue;
            }
            let _ = writeln!(out, "solid {name}");
            for (t, _) in self.triangles.iter().zip(&self.solid).filter(|x| *x.1 == n as u32) {
                let p = t.map(|i| self.points[i as usize]);
                let m = unit(cross(sub(p[1], p[0]), sub(p[2], p[0])));
                let _ = writeln!(out, " facet normal {:.6} {:.6} {:.6}\n  outer loop", m[0], m[1], m[2]);
                for q in p {
                    let _ = writeln!(out, "   vertex {:.12e} {:.12e} {:.12e}", q[0], q[1], q[2]);
                }
                out.push_str("  endloop\n endfacet\n");
            }
            let _ = writeln!(out, "endsolid {name}");
        }
        std::fs::write(path, out).map_err(|e| format!("Cannot write {}: {e}", path.display()))
    }

    pub fn corners(&self, t: usize) -> [V3; 3] {
        self.triangles[t].map(|i| self.points[i as usize])
    }

    /// Area times the unit normal.
    pub fn area(&self, t: usize) -> V3 {
        let [a, b, c] = self.corners(t);
        mul(cross(sub(b, a), sub(c, a)), 0.5)
    }

    pub fn volume(&self) -> f64 {
        (0..self.triangles.len())
            .map(|t| {
                let [a, b, c] = self.corners(t);
                dot(a, cross(b, c)) / 6.0
            })
            .sum()
    }

    /// Every edge with the triangles on it, and whether each runs along it from the lower to the higher point.
    pub fn edges(&self) -> BTreeMap<(u32, u32), Vec<(u32, bool)>> {
        let sides = self.sides();
        sides.chunk_by(same_edge).map(|l| ((l[0].0, l[0].1), l.iter().map(|s| (s.2, s.3)).collect())).collect()
    }

    /// The same as one sorted list, which takes much less time: lower point, higher point, triangle, way.
    pub fn sides(&self) -> Vec<Side> {
        let mut out: Vec<Side> = Vec::with_capacity(3 * self.triangles.len());
        for (i, t) in self.triangles.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                out.push((a.min(b), a.max(b), i as u32, a < b));
            }
        }
        par::sort(&mut out);
        out
    }

    /// Pieces joined along edges, by triangle.
    pub fn pieces(&self) -> (usize, Vec<u32>) {
        // Each triangle points to one with a lower number in its piece, the lowest to itself
        let mut up: Vec<u32> = (0..self.triangles.len() as u32).collect();
        let first = |up: &mut Vec<u32>, mut t: u32| {
            while up[t as usize] != t {
                up[t as usize] = up[up[t as usize] as usize];
                t = up[t as usize];
            }
            t
        };
        for w in self.sides().windows(2).filter(|w| same_edge(&w[0], &w[1])) {
            let (a, b) = (first(&mut up, w[0].2), first(&mut up, w[1].2));
            up[a.max(b) as usize] = a.min(b);
        }
        let mut piece = vec![u32::MAX; up.len()];
        let mut n = 0;
        for t in 0..up.len() {
            let lowest = first(&mut up, t as u32) as usize;
            if lowest == t {
                piece[t] = n;
                n += 1;
            }
            piece[t] = piece[lowest];
        }
        (n as usize, piece)
    }
}

/// A triangle's side: its lower and its higher point, the triangle, and whether it runs from the lower to the higher.
pub type Side = (u32, u32, u32, bool);

pub fn same_edge(a: &Side, b: &Side) -> bool {
    (a.0, a.1) == (b.0, b.1)
}

pub fn bounds(points: impl Iterator<Item = V3>) -> (V3, V3) {
    points.fold(([f64::MAX; 3], [f64::MIN; 3]), |(l, h), p| {
        ([l[0].min(p[0]), l[1].min(p[1]), l[2].min(p[2])], [h[0].max(p[0]), h[1].max(p[1]), h[2].max(p[2])])
    })
}

/// The triangles in a tree of boxes.
pub struct Tree<'a> {
    pub surface: &'a Surface,
    order: Vec<u32>,
    /// The triangles' corners in the same order.
    corners: Vec<[V3; 3]>,
    nodes: Vec<Node>,
}

/// More than a tree of any number of triangles is deep.
const DEEP: usize = 64;

struct Node {
    low: V3,
    high: V3,
    /// First triangle, or the second child. The first child is always the next node.
    first: u32,
    /// Number of triangles, zero for a node with children.
    size: u32,
    /// Area vector and middle of all its triangles, for the winding number.
    area: V3,
    middle: V3,
    reach: f64,
}

/// The node for the triangles in `list`, which starts at `from` in the order of all, and those below it.
fn split(surface: &Surface, centres: &[V3], list: &mut [u32], from: usize, nodes: &mut Vec<Node>, threads: usize) {
    let size = list.len();
    let (low, high) = bounds(list.iter().flat_map(|t| surface.corners(*t as usize)));
    let (mut area, mut middle, mut total) = ([0.0; 3], [0.0; 3], 0.0);
    for t in list.iter() {
        let a = surface.area(*t as usize);
        area = add(area, a);
        middle = add(middle, mul(centres[*t as usize], norm(a)));
        total += norm(a);
    }
    let middle = if total > 0.0 { mul(middle, 1.0 / total) } else { mul(add(low, high), 0.5) };
    let reach = (0..8)
        .map(|k| dist(middle, [[low[0], high[0]][k & 1], [low[1], high[1]][k >> 1 & 1], [low[2], high[2]][k >> 2]]))
        .fold(0.0, f64::max);
    let me = nodes.len();
    let (a, b) = bounds(list.iter().map(|t| centres[*t as usize]));
    nodes.push(Node { low, high, first: from as u32, size: size as u32, area, middle, reach });
    let d = sub(b, a);
    let axis = if d[0] >= d[1] && d[0] >= d[2] { 0 } else if d[1] >= d[2] { 1 } else { 2 };
    if size <= 6 || d[axis] <= 0.0 {
        return;
    }
    let half = size / 2;
    list.select_nth_unstable_by(half, |a, b| {
        centres[*a as usize][axis].total_cmp(&centres[*b as usize][axis]).then(a.cmp(b))
    });
    let (left, right) = list.split_at_mut(half);
    nodes[me].size = 0;
    if threads < 2 || size < 4096 {
        split(surface, centres, left, from, nodes, 1);
        nodes[me].first = nodes.len() as u32;
        split(surface, centres, right, from + half, nodes, 1);
        return;
    }
    let below = |list: &mut [u32], from: usize, threads: usize| {
        let mut nodes = vec![];
        split(surface, centres, list, from, &mut nodes, threads);
        nodes
    };
    let (left, right) = par::both(|| below(left, from, threads / 2), || below(right, from + half, threads.div_ceil(2)));
    for part in [left, right] {
        let shift = nodes.len() as u32;
        nodes[me].first = shift;
        nodes.extend(part.into_iter().map(|n| if n.size == 0 { Node { first: n.first + shift, ..n } } else { n }));
    }
}

impl<'a> Tree<'a> {
    pub fn new(surface: &'a Surface) -> Tree<'a> {
        let centres: Vec<V3> = par::map(surface.triangles.len(), |t| mean(surface.corners(t)));
        let mut order: Vec<u32> = (0..centres.len() as u32).collect();
        let mut nodes = vec![];
        split(surface, &centres, &mut order, 0, &mut nodes, par::threads());
        let corners = par::map(order.len(), |i| surface.corners(order[i] as usize));
        Tree { surface, order, corners, nodes }
    }

    fn list(&self, n: &Node) -> impl Iterator<Item = (&u32, &[V3; 3])> {
        let r = n.first as usize..(n.first + n.size) as usize;
        self.order[r.clone()].iter().zip(&self.corners[r])
    }

    /// The nearest point on the surface within a distance: triangle, point, distance.
    pub fn nearest(&self, p: V3, within: f64) -> Option<(u32, V3, f64)> {
        self.nearest_of(p, within, |_| true)
    }

    /// The same, on what faces the way of `normal`: where two walls are close, the other one may be nearer.
    pub fn nearest_facing(&self, p: V3, normal: V3) -> Option<(u32, V3, f64)> {
        self.nearest_of(p, f64::MAX, |c| dot(cross(sub(c[1], c[0]), sub(c[2], c[0])), normal) > 0.0)
    }

    fn nearest_of(&self, p: V3, within: f64, ok: impl Fn(&[V3; 3]) -> bool) -> Option<(u32, V3, f64)> {
        let mut best: Option<(u32, V3, f64)> = None;
        let mut limit = within;
        let away = |n: &Node| norm([0, 1, 2].map(|k| (n.low[k] - p[k]).max(p[k] - n.high[k]).max(0.0)));
        // Nodes to look at, and how far away they are
        let mut todo = [(0u32, 0.0f64); DEEP];
        todo[0].1 = away(&self.nodes[0]);
        let mut left = 1;
        while left > 0 {
            left -= 1;
            let (i, far) = todo[left];
            if far > limit {
                continue;
            }
            let n = &self.nodes[i as usize];
            if n.size == 0 {
                let [a, b] = [i + 1, n.first].map(|i| (i, away(&self.nodes[i as usize])));
                let next = if a.1 < b.1 { [b, a] } else { [a, b] };
                for x in next.into_iter().filter(|x| x.1 <= limit) {
                    todo[left] = x;
                    left += 1;
                }
                continue;
            }
            for (t, corners) in self.list(n) {
                let q = crate::improve::nearest_on(corners, p);
                let d = dist(p, q);
                if (d < limit || (d <= limit && best.map_or(true, |b| *t < b.0))) && ok(corners) {
                    limit = d;
                    best = Some((*t, q, d));
                }
            }
        }
        best
    }

    /// Whether anything of the surface is as near as this.
    pub fn any_within(&self, p: V3, within: f64) -> bool {
        let mut todo = [0u32; DEEP];
        let mut left = 1;
        while left > 0 {
            left -= 1;
            let i = todo[left];
            let n = &self.nodes[i as usize];
            if norm([0, 1, 2].map(|k| (n.low[k] - p[k]).max(p[k] - n.high[k]).max(0.0))) > within {
                continue;
            }
            if n.size == 0 {
                todo[left..left + 2].copy_from_slice(&[n.first, i + 1]);
                left += 2;
            } else if self.list(n).any(|(_, c)| dist(p, crate::improve::nearest_on(c, p)) <= within) {
                return true;
            }
        }
        false
    }

    /// Triangles whose boxes meet a box, in order.
    pub fn in_box(&self, low: V3, high: V3) -> Vec<u32> {
        let mut out = vec![];
        let mut todo = vec![0u32];
        while let Some(i) = todo.pop() {
            let n = &self.nodes[i as usize];
            if (0..3).any(|k| n.low[k] > high[k] || n.high[k] < low[k]) {
                continue;
            }
            if n.size == 0 {
                todo.extend([i + 1, n.first]);
                continue;
            }
            for (t, corners) in self.list(n) {
                let (l, h) = bounds(corners.iter().copied());
                if (0..3).all(|k| l[k] <= high[k] && h[k] >= low[k]) {
                    out.push(*t);
                }
            }
        }
        out.sort_unstable();
        out
    }

    /// The first triangle on the straight line between two points, and where along it.
    pub fn first_between(&self, a: V3, b: V3) -> Option<(f64, u32)> {
        let (low, high) = bounds([a, b].into_iter());
        let mut best: Option<(f64, u32)> = None;
        for t in self.in_box(low, high) {
            if let Some(s) = crosses(a, b, &self.surface.corners(t as usize), 0.0) {
                if best.map_or(true, |x| (s, t) < x) {
                    best = Some((s, t));
                }
            }
        }
        best
    }

    /// How often the surface goes round a point: one inside a closed surface, two inside both of two that overlap.
    /// Far groups of triangles count as one (Barill and others, ACM Transactions on Graphics 37, 2018).
    pub fn winding(&self, p: V3) -> f64 {
        let mut sum = 0.0;
        let mut todo = [0u32; DEEP];
        let mut left = 1;
        while left > 0 {
            left -= 1;
            let i = todo[left];
            let n = &self.nodes[i as usize];
            let r = sub(n.middle, p);
            let d = norm(r);
            if d > 2.5 * n.reach {
                sum += dot(n.area, r) / (d * d * d);
            } else if n.size == 0 {
                todo[left..left + 2].copy_from_slice(&[i + 1, n.first]);
                left += 2;
            } else {
                for (_, corners) in self.list(n) {
                    let [a, b, c] = corners.map(|q| sub(q, p));
                    let (x, y, z) = (norm(a), norm(b), norm(c));
                    let below = x * y * z + dot(a, b) * z + dot(b, c) * x + dot(c, a) * y;
                    sum += 2.0 * dot(a, cross(b, c)).atan2(below);
                }
            }
        }
        sum / (4.0 * std::f64::consts::PI)
    }
}

/// Where a line from a to b passes through a triangle, as a part of its length. `inset` keeps clear of the rims.
pub fn crosses(a: V3, b: V3, t: &[V3; 3], inset: f64) -> Option<f64> {
    let d = sub(b, a);
    let (e, f) = (sub(t[1], t[0]), sub(t[2], t[0]));
    let h = cross(d, f);
    let det = dot(e, h);
    if det.abs() <= 1e-14 * norm(d) * norm(e) * norm(f) {
        return None;
    }
    let s = mul(sub(a, t[0]), 1.0 / det);
    let u = dot(s, h);
    let q = cross(s, e);
    let v = dot(d, q);
    let along = dot(f, q);
    (u >= inset && v >= inset && u + v <= 1.0 - inset && along >= inset && along <= 1.0 - inset).then_some(along)
}

/// Pairs of triangles that pass through each other.
pub fn crossing(surface: &Surface) -> Vec<(u32, u32)> {
    let tree = Tree::new(surface);
    let some = |range: std::ops::Range<usize>| {
        let mut out = vec![];
        for t in range {
            let p = surface.corners(t);
            let (low, high) = bounds(p.into_iter());
            for u in tree.in_box(low, high) {
                if u as usize <= t {
                    continue;
                }
                let q = surface.corners(u as usize);
                let (own, other) = (surface.triangles[t], surface.triangles[u as usize]);
                let shared = own.iter().filter(|i| other.contains(i)).count();
                if shared > 0 {
                    // With one corner the same, the edge across from it can still go through the other triangle
                    let across = |a: &[V3; 3], i: &[u32; 3], b: &[V3; 3], j: &[u32; 3]| {
                        let k = (0..3).find(|k| j.contains(&i[*k])).unwrap();
                        crosses(a[(k + 1) % 3], a[(k + 2) % 3], b, 1e-6).is_some()
                    };
                    if shared == 1 && (across(&p, &own, &q, &other) || across(&q, &other, &p, &own)) {
                        out.push((t as u32, u));
                    }
                    continue;
                }
                let through =
                    |a: &[V3; 3], b: &[V3; 3]| (0..3).any(|k| crosses(a[k], a[(k + 1) % 3], b, 1e-9).is_some());
                if through(&p, &q) || through(&q, &p) {
                    out.push((t as u32, u));
                }
            }
        }
        out
    };
    par::ranges(surface.triangles.len(), 256, some).into_iter().flatten().collect()
}

pub struct Check {
    pub open_edges: usize,
    pub crowded_edges: usize,
    pub turned_edges: usize,
    pub doubled: usize,
    pub crossings: Vec<(u32, u32)>,
    pub pieces: usize,
}

pub fn check(surface: &Surface) -> Check {
    let sides = surface.sides();
    let edges: Vec<&[Side]> = sides.chunk_by(same_edge).collect();
    let mut seen = HashSet::new();
    let doubled = surface.triangles.iter().filter(|t| {
        let mut k = **t;
        k.sort_unstable();
        !seen.insert(k)
    });
    Check {
        open_edges: edges.iter().filter(|e| e.len() == 1).count(),
        crowded_edges: edges.iter().filter(|e| e.len() > 2).count(),
        turned_edges: edges.iter().filter(|e| e.len() == 2 && e[0].3 == e[1].3).count(),
        doubled: doubled.count(),
        crossings: crossing(surface),
        pieces: surface.pieces().0,
    }
}

/// Give an open sheet a thickness: the sheet moved to both sides, and a rim between them.
pub fn thicken(surface: &Surface, by: f64) -> Surface {
    let n = surface.points.len() as u32;
    let mut normals = vec![vec![]; n as usize];
    for (t, corners) in surface.triangles.iter().enumerate() {
        let a = surface.area(t);
        for p in corners {
            normals[*p as usize].push(a);
        }
    }
    let way: Vec<V3> = normals
        .iter()
        .map(|list| {
            let m = unit(list.iter().fold([0.0; 3], |s, a| add(s, *a)));
            let least = list.iter().map(|a| dot(unit(*a), m)).fold(1.0, f64::min);
            mul(m, 0.5 * by / least.max(0.3))
        })
        .collect();
    let mut out = surface.clone();
    out.points = surface.points.iter().zip(&way).map(|(p, w)| add(*p, *w)).collect();
    out.points.extend(surface.points.iter().zip(&way).map(|(p, w)| sub(*p, *w)));
    for (t, s) in surface.triangles.iter().zip(&surface.solid) {
        out.triangles.push([t[0] + n, t[2] + n, t[1] + n]);
        out.solid.push(*s);
    }
    for ((a, b), list) in surface.edges() {
        if let [(t, up)] = list[..] {
            let (a, b) = if up { (a, b) } else { (b, a) };
            out.triangles.extend([[b, a, a + n], [b, a + n, b + n]]);
            out.solid.extend([surface.solid[t as usize]; 2]);
        }
    }
    out
}

/// Turn triangles round so that neighbours agree and every closed piece faces outwards; a piece inside another one
/// faces into it, as the wall of a hole does. Returns how many were turned.
pub fn orient(s: &mut Surface) -> usize {
    let before = s.triangles.clone();
    let (n, piece) = s.pieces();
    let mut next: Vec<Vec<(u32, bool)>> = vec![vec![]; s.triangles.len()];
    for list in s.sides().chunk_by(same_edge) {
        if let [(_, _, a, x), (_, _, b, y)] = list[..] {
            next[a as usize].push((b, x == y));
            next[b as usize].push((a, x == y));
        }
    }
    let mut flip: Vec<Option<bool>> = vec![None; s.triangles.len()];
    for seed in 0..flip.len() {
        if flip[seed].is_some() {
            continue;
        }
        flip[seed] = Some(false);
        let mut front = vec![seed];
        while let Some(t) = front.pop() {
            for (u, turned) in &next[t] {
                if flip[*u as usize].is_none() {
                    flip[*u as usize] = Some(flip[t].unwrap() != *turned);
                    front.push(*u as usize);
                }
            }
        }
    }
    for (t, f) in s.triangles.iter_mut().zip(&flip) {
        if *f == Some(true) {
            t.swap(1, 2);
        }
    }
    let part = |s: &Surface, keep: &dyn Fn(u32) -> bool| {
        let mut one = Surface { points: s.points.clone(), names: s.names.clone(), ..Default::default() };
        for (t, p) in s.triangles.iter().zip(&piece) {
            if keep(*p) {
                one.triangles.push(*t);
                one.solid.push(0);
            }
        }
        one
    };
    for k in 0..n as u32 {
        let one = part(s, &|p| p == k);
        let mut wrong = one.volume() < 0.0;
        if n > 1 && n < 1000 {
            let others = part(s, &|p| p != k);
            let around = Tree::new(&others).winding(one.points[one.triangles[0][0] as usize]);
            wrong ^= around.abs().round() as i64 % 2 == 1;
        }
        if wrong {
            for (t, p) in s.triangles.iter_mut().zip(&piece) {
                if *p == k {
                    t.swap(1, 2);
                }
            }
        }
    }
    s.triangles.iter().zip(&before).filter(|(a, b)| a != b).count()
}
