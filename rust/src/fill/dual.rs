//! Polyhedra: one cell round every point of the tetrahedra, with corners in their middles. In the layers every wall
//! point has a column of cells, with a polygon for a foot. Edges between patches and sharp edges keep their shape: cells
//! are cut along them. Cubes take part like tetrahedra do, so where they are even the cells are cubes again.

use super::assemble::{Parts, PATCH};
use super::core::Core;
use super::layers::{From, Front};
use super::par;
use super::tets::Tets;
use crate::vec3::*;
use std::collections::HashMap;

/// Triangles round the points of a surface.
struct Fans<'a> {
    triangles: &'a [[u32; 3]],
    /// Across the edge from corner k to the next one: triangle, or none.
    near: Vec<[u32; 3]>,
    start: Vec<u32>,
    list: Vec<u32>,
}

/// Part of the triangles round a point, between two cut edges, or all of them.
struct Sector {
    triangles: Vec<u32>,
    /// The first and last edge, each a triangle and the corner it starts from, when they are cut.
    ends: Option<[(u32, usize); 2]>,
}

impl<'a> Fans<'a> {
    fn new(triangles: &'a [[u32; 3]], points: usize) -> Fans<'a> {
        let mut edge: Vec<(u32, u32, u32)> = Vec::with_capacity(3 * triangles.len());
        let mut start = vec![0u32; points + 1];
        for (i, t) in triangles.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                edge.push((a.min(b), a.max(b), (3 * i + k) as u32));
                start[t[k] as usize + 1] += 1;
            }
        }
        edge.sort_unstable();
        let mut near = vec![[u32::MAX; 3]; triangles.len()];
        for w in edge.windows(2) {
            if (w[0].0, w[0].1) == (w[1].0, w[1].1) {
                for (e, f) in [(w[0].2, w[1].2), (w[1].2, w[0].2)] {
                    near[e as usize / 3][e as usize % 3] = f / 3;
                }
            }
        }
        for i in 0..points {
            start[i + 1] += start[i];
        }
        let mut next = start.clone();
        let mut list = vec![0; 3 * triangles.len()];
        for (i, t) in triangles.iter().enumerate() {
            for p in t {
                list[next[*p as usize] as usize] = i as u32;
                next[*p as usize] += 1;
            }
        }
        Fans { triangles, near, start, list }
    }

    fn corner(&self, t: u32, p: u32) -> usize {
        self.triangles[t as usize].iter().position(|q| *q == p).unwrap()
    }

    /// The sectors round `p`, their triangles one after the other as seen from outside, against the clock. Every edge
    /// without a triangle behind it counts as cut.
    fn round(&self, p: u32, cut: &[[bool; 3]]) -> Vec<Sector> {
        let own = &self.list[self.start[p as usize] as usize..self.start[p as usize + 1] as usize];
        let is_cut = |t: u32, k: usize| cut[t as usize][k] || self.near[t as usize][k] == u32::MAX;
        let mut left: Vec<u32> = own.to_vec();
        let mut out = vec![];
        // Those that begin at a cut edge first, then what closes on itself
        while !left.is_empty() {
            let i = left.iter().position(|t| is_cut(*t, self.corner(*t, p)));
            let first = left[i.unwrap_or(0)];
            let mut s = Sector { triangles: vec![], ends: None };
            let mut t = first;
            loop {
                s.triangles.push(t);
                left.retain(|x| *x != t);
                // The edge that ends in p
                let k = (self.corner(t, p) + 2) % 3;
                if is_cut(t, k) {
                    s.ends = Some([(first, self.corner(first, p)), (t, k)]);
                    break;
                }
                t = self.near[t as usize][k];
                if t == first || !left.contains(&t) {
                    break;
                }
            }
            out.push(s);
        }
        out
    }
}

/// Middles of the triangles and cut edges of a surface, as points of the new mesh.
struct Middles {
    centre: Vec<u32>,
    edge: Vec<[u32; 3]>,
}

impl Middles {
    fn new(fans: &Fans, cut: &[[bool; 3]], at: impl Fn(u32) -> V3, points: &mut Vec<V3>) -> Middles {
        let mut m = Middles { centre: vec![], edge: vec![[u32::MAX; 3]; fans.triangles.len()] };
        for t in fans.triangles {
            m.centre.push(points.len() as u32);
            points.push(mean(t.map(&at)));
        }
        for (i, t) in fans.triangles.iter().enumerate() {
            for k in 0..3 {
                let o = fans.near[i][k];
                if (cut[i][k] || o == u32::MAX) && m.edge[i][k] == u32::MAX {
                    let id = points.len() as u32;
                    points.push(mul(add(at(t[k]), at(t[(k + 1) % 3])), 0.5));
                    m.edge[i][k] = id;
                    if o != u32::MAX {
                        let j = fans.triangles[o as usize].iter().position(|p| *p == t[(k + 1) % 3]).unwrap();
                        m.edge[o as usize][j] = id;
                    }
                }
            }
        }
        m
    }
    /// The polygon of a sector, `p` being the point it is round.
    fn polygon(&self, s: &Sector, p: u32) -> Vec<u32> {
        let mut out = vec![];
        if let Some([(t, k), _]) = s.ends {
            out.extend([p, self.edge[t as usize][k]]);
        }
        out.extend(s.triangles.iter().map(|t| self.centre[*t as usize]));
        if let Some([_, (t, k)]) = s.ends {
            out.push(self.edge[t as usize][k]);
        }
        out
    }
}

/// Edges that keep their shape: between patches and where the surface turns by more than `angle`.
fn cuts(fans: &Fans, normal: impl Fn(usize) -> V3, group: impl Fn(usize) -> u64, angle: f64) -> Vec<[bool; 3]> {
    let least = angle.to_radians().cos();
    (0..fans.triangles.len())
        .map(|t| {
            fans.near[t].map(|o| {
                o == u32::MAX || group(t) != group(o as usize) || dot(unit(normal(t)), unit(normal(o as usize))) < least
            })
        })
        .collect()
}

/// The faces of all cells, the new points added to `points`, and how many cells there are.
pub fn polyhedra(tets: &Tets, front: &Front, core: Option<&Core>, points: &mut Vec<V3>, angle: f64) -> (Parts, usize) {
    let old = points.len();
    let n = tets.corners.len();
    let count = front.layers.as_ref().map_or(0, |l| l.columns[0].len() - 1);
    let columns = front.layers.as_ref().map_or(0, |l| l.columns.len());
    // Cells: round the points, in the layers, cubes
    let under = |c: u32, k: usize| (old + c as usize * count + k) as u32;
    let all = old + columns * count;

    let fans = Fans::new(&front.triangles, old);
    let wall = front.layers.as_ref().map(|l| Fans::new(&l.triangles, columns));
    let flat = |p: [V3; 3]| cross(sub(p[1], p[0]), sub(p[2], p[0]));
    // Sharp edges are those of the wall itself, all the way through the layers
    let wall_cut = front.layers.as_ref().zip(wall.as_ref()).map(|(l, w)| {
        let foot = |t: usize| flat(l.triangles[t].map(|c| points[l.columns[c as usize][0] as usize]));
        cuts(w, foot, |t| l.patch[t] as u64, angle)
    });
    let group = |t: usize| match front.from[t] {
        From::Patch(p) => p as u64,
        From::Layer(_) => 1 << 40,
        From::Core(_) => 1 << 41,
    };
    let mut cut = cuts(&fans, |t| flat(front.triangles[t].map(|p| points[p as usize])), group, angle);
    for (t, f) in front.from.iter().enumerate() {
        if let From::Layer(j) = f {
            cut[t] = wall_cut.as_ref().unwrap()[*j as usize];
        } else if let From::Core(_) = f {
            cut[t] = [false; 3];
        }
    }
    let at: Vec<V3> = points.clone();
    let middles = Middles::new(&fans, &cut, |p| at[p as usize], points);
    let cubes = points.len() as u32;
    let mut on_cubes: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    if let Some(core) = core {
        points.extend(&core.centres);
        for ([a, b], list, whole) in &core.edges {
            if !whole {
                let ids: Vec<u32> = list.iter().map(|c| cubes + c).collect();
                on_cubes.insert((*b, *a), ids.iter().rev().copied().collect());
                on_cubes.insert((*a, *b), ids);
            }
        }
    }
    let inside = points.len() as u32;
    points.extend(par::map(n, |i| mean(tets.corners[i].map(|p| at[p as usize]))));

    let mut parts = Parts::default();
    // Between two points that share an edge: through all tetrahedra round it
    const AROUND: [[usize; 4]; 6] = [[0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2], [1, 2, 0, 3], [1, 3, 2, 0], [2, 3, 0, 1]];
    let end = |t: u32, a: u32, b: u32| -> (u32, Option<u32>) {
        let tri = front.triangles[t as usize];
        let k = (0..3).find(|k| (tri[*k] == a && tri[(k + 1) % 3] == b) || (tri[*k] == b && tri[(k + 1) % 3] == a)).unwrap();
        let m = middles.edge[t as usize][k];
        (middles.centre[t as usize], (m != u32::MAX).then_some(m))
    };
    for part in par::ranges(n, 1024, |r| {
        let mut parts = Parts::default();
        let mut ring: Vec<u32> = vec![];
        for i in r {
            'edge: for e in AROUND {
                let v = tets.corners[i];
                let (a, b) = (v[e[0]], v[e[1]]);
                // On from the face opposite `leave`, which is the third point; `turn` goes the other way round
                let walk = |leave: u32, other: u32, ring: &mut Vec<u32>| -> Option<Option<u32>> {
                    let (mut t, mut out, mut stay) = (i, leave, other);
                    loop {
                        let k = tets.corners[t].iter().position(|p| *p == out).unwrap();
                        let next = tets.near[t][k];
                        if next & PATCH != 0 {
                            return Some(Some(next & !PATCH));
                        }
                        if next as usize == i {
                            return Some(None);
                        }
                        if (next as usize) < i {
                            return None;
                        }
                        t = next as usize;
                        ring.push(inside + next);
                        let new = *tets.corners[t].iter().find(|p| **p != a && **p != b && **p != stay).unwrap();
                        out = stay;
                        stay = new;
                    }
                };
                ring.clear();
                ring.push(inside + i as u32);
                let Some(stop) = walk(v[e[2]], v[e[3]], &mut ring) else { continue 'edge };
                if let Some(t) = stop {
                    if let From::Core(q) = front.from[t as usize] {
                        // On through the cubes, or only the one that two triangles of its side belong to
                        let mut back = vec![];
                        if walk(v[e[3]], v[e[2]], &mut back).is_none() {
                            continue 'edge;
                        }
                        match on_cubes.get(&(a, b)) {
                            Some(list) => ring.extend(list),
                            None => ring.push(cubes + core.unwrap().cell[q as usize]),
                        }
                        ring.extend(back.iter().rev());
                        parts.face(&ring, a, b);
                        continue 'edge;
                    }
                    let (m, half) = end(t, a, b);
                    let mut back = vec![];
                    let Some(Some(s)) = walk(v[e[3]], v[e[2]], &mut back) else { continue 'edge };
                    ring.push(m);
                    ring.extend(half);
                    ring.push(end(s, a, b).0);
                    ring.extend(back.iter().rev());
                }
                parts.face(&ring, a, b);
            }
        }
        parts
    }) {
        parts.append(part);
    }
    for ([a, b], list, whole) in core.iter().flat_map(|c| &c.edges) {
        if *whole {
            parts.face(&list.iter().map(|c| cubes + c).collect::<Vec<u32>>(), *a, *b);
        }
    }
    // On the boundary and towards layers
    let mut edge_points: Vec<u32> = front.triangles.iter().flatten().copied().collect();
    edge_points.sort_unstable();
    edge_points.dedup();
    for p in edge_points {
        for s in fans.round(p, &cut) {
            let into = match front.from[s.triangles[0] as usize] {
                From::Patch(q) => PATCH | q,
                From::Core(_) => continue,
                From::Layer(j) => {
                    let l = front.layers.as_ref().unwrap();
                    let c = l.triangles[j as usize].iter().find(|c| *l.columns[**c as usize].last().unwrap() == p).unwrap();
                    under(*c, count - 1)
                }
            };
            parts.face(&middles.polygon(&s, p), p, into);
        }
    }
    let (Some(l), Some(w), Some(wall_cut)) = (&front.layers, &wall, &wall_cut) else { return (parts, all) };

    // The layers' own middles; those of the front are there already
    let mut levels: Vec<Middles> = (0..count)
        .map(|k| Middles::new(w, wall_cut, |c| at[l.columns[c as usize][k] as usize], points))
        .collect();
    let mut top = Middles { centre: vec![0; w.triangles.len()], edge: vec![[u32::MAX; 3]; w.triangles.len()] };
    let shift: HashMap<u32, usize> = front
        .from
        .iter()
        .enumerate()
        .filter_map(|(t, f)| if let From::Layer(j) = f { Some((*j, t)) } else { None })
        .collect();
    for j in 0..w.triangles.len() {
        let t = shift[&(j as u32)];
        top.centre[j] = middles.centre[t];
        top.edge[j] = middles.edge[t];
    }
    levels.push(top);
    for c in 0..columns as u32 {
        let sectors = w.round(c, wall_cut);
        for (k, level) in levels.iter().enumerate().take(count) {
            for s in &sectors {
                let into = if k == 0 { PATCH | l.patch[s.triangles[0] as usize] } else { under(c, k - 1) };
                parts.face(&level.polygon(s, l.columns[c as usize][k]), under(c, k), into);
            }
        }
        // Where the layers end on an opening: half an edge to either side
        for s in &sectors {
            let Some([(t0, k0), (t1, k1)]) = s.ends else { continue };
            let rim = |t: u32, k: usize| (w.near[t as usize][k] == u32::MAX).then(|| {
                let q = w.triangles[t as usize];
                let [a, b] = [q[k], q[(k + 1) % 3]].map(|c| *l.columns[c as usize].last().unwrap());
                front.rim(a, b)
            });
            let own = &l.columns[c as usize];
            let (first, last) = (rim(t0, k0), rim(t1, k1));
            for k in 0..count {
                let m0 = |k: usize| levels[k].edge[t0 as usize][k0];
                let m1 = |k: usize| levels[k].edge[t1 as usize][k1];
                match (first, last) {
                    (Some(p), Some(q)) if p == q => parts.face(
                        &[m1(k + 1), own[k + 1], m0(k + 1), m0(k), own[k], m1(k)],
                        under(c, k),
                        PATCH | p,
                    ),
                    _ => {
                        if let Some(p) = first {
                            parts.face(&[own[k + 1], m0(k + 1), m0(k), own[k]], under(c, k), PATCH | p);
                        }
                        if let Some(p) = last {
                            parts.face(&[m1(k + 1), own[k + 1], own[k], m1(k)], under(c, k), PATCH | p);
                        }
                    }
                }
            }
        }
    }
    for (j, t) in w.triangles.iter().enumerate() {
        for e in 0..3 {
            let (a, b) = (t[e], t[(e + 1) % 3]);
            let o = w.near[j][e];
            if o != u32::MAX && a > b {
                continue;
            }
            for k in 0..count {
                let line = |k: usize| {
                    let m = levels[k].edge[j][e];
                    let far = (o != u32::MAX).then(|| levels[k].centre[o as usize]);
                    (far, (m != u32::MAX).then_some(m), levels[k].centre[j])
                };
                let (f, m, c) = line(k + 1);
                let mut face: Vec<u32> = f.into_iter().chain(m).chain([c]).collect();
                let (f, m, c) = line(k);
                face.push(c);
                face.extend(m.into_iter().chain(f));
                parts.face(&face, under(a, k), under(b, k));
            }
        }
    }
    (parts, all)
}
