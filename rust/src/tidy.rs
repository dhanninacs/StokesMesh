//! What is small, sharp or loose on a surface, with its size and its place, and taking it away by size.
//!
//! Holes are measured by how wide they are, not by how long: four times the area over the length of the rim, which is
//! the diameter of a round one and twice the width of a slit. A long crack is a small hole.

use crate::fill::par;
use crate::surface::{bounds, same_edge, Surface, Tree};
use crate::vec3::*;
use std::collections::{HashMap, HashSet};

/// One small thing: how large, in metres or degrees, and where.
#[derive(Clone, Debug, PartialEq)]
pub struct Detail {
    pub size: f64,
    pub at: V3,
}

pub struct Found {
    pub kind: &'static str,
    /// What `size` measures, and what takes it away.
    pub means: &'static str,
    pub cure: &'static str,
    /// The smallest first.
    pub list: Vec<Detail>,
}

pub struct Limits {
    /// Walls, gaps and edges narrower than this are listed.
    pub size: f64,
    /// Edges sharper than this, in degrees.
    pub angle: f64,
}

/// The rims of the openings: points in the order in which the triangles run along them, and whether each rim closes.
pub fn rims(s: &Surface) -> Vec<(Vec<u32>, bool)> {
    let mut next: HashMap<u32, Vec<u32>> = HashMap::new();
    let mut starts = vec![];
    for side in s.sides().chunk_by(same_edge).filter(|l| l.len() == 1).map(|l| l[0]) {
        let (a, b) = if side.3 { (side.0, side.1) } else { (side.1, side.0) };
        next.entry(a).or_default().push(b);
        starts.push(a);
    }
    let mut out = vec![];
    for start in starts {
        while let Some(mut at) = next.get_mut(&start).and_then(Vec::pop) {
            let mut rim = vec![start];
            while at != start {
                // Two rims that touch at a point are two rims
                if let Some(i) = rim.iter().position(|p| *p == at) {
                    out.push((rim.split_off(i), true));
                }
                rim.push(at);
                match next.get_mut(&at).and_then(Vec::pop) {
                    Some(b) => at = b,
                    None => break,
                }
            }
            let closes = at == start;
            out.push((rim, closes));
        }
    }
    out.retain(|(rim, _)| rim.len() > 1);
    out
}

/// Twice the area vector of a rim, by Newell's rule.
fn turned(s: &Surface, rim: &[u32]) -> V3 {
    let at = |i: usize| s.points[rim[i % rim.len()] as usize];
    let c = mean(rim.iter().map(|p| s.points[*p as usize]));
    (0..rim.len()).fold([0.0; 3], |sum, i| add(sum, cross(sub(at(i), c), sub(at(i + 1), c))))
}

/// How wide an opening is: the diameter of a round one.
fn width(s: &Surface, rim: &[u32]) -> f64 {
    let at = |i: usize| s.points[rim[i % rim.len()] as usize];
    let length: f64 = (0..rim.len()).map(|i| dist(at(i), at(i + 1))).sum();
    2.0 * norm(turned(s, rim)) / length.max(1e-300)
}

/// The size of each piece from corner to corner of its box, its volume, and one of its triangles.
fn sizes(s: &Surface, n: usize, piece: &[u32]) -> Vec<(f64, f64, usize)> {
    let mut boxes = vec![([f64::MAX; 3], [f64::MIN; 3], 0.0, 0usize, 0.0); n];
    for (t, p) in piece.iter().enumerate() {
        let c = s.corners(t);
        let b = &mut boxes[*p as usize];
        let (l, h) = bounds(c.into_iter().chain([b.0, b.1].into_iter().filter(|x| x[0].abs() < f64::MAX)));
        (b.0, b.1) = (l, h);
        b.2 += dot(c[0], cross(c[1], c[2])) / 6.0;
        let area = norm(s.area(t));
        if area > b.4 {
            (b.3, b.4) = (t, area);
        }
    }
    boxes.into_iter().map(|b| (dist(b.0, b.1), b.2, b.3)).collect()
}

/// Everything small, sharp or loose, kind by kind.
pub fn details(s: &Surface, limits: &Limits) -> Vec<Found> {
    let mut holes: Vec<Detail> = rims(s)
        .iter()
        .map(|(rim, _)| Detail { size: width(s, rim), at: mean(rim.iter().map(|p| s.points[*p as usize])) })
        .collect();
    let (n, piece) = s.pieces();
    let mut loose: Vec<Detail> = sizes(s, n, &piece).iter().map(|x| Detail { size: x.0, at: mean(s.corners(x.2)) }).collect();
    loose.sort_by(|a, b| a.size.total_cmp(&b.size));
    loose.pop(); // the largest is the part
    let mut short = vec![];
    let (mut knives, mut cracks) = (vec![], vec![]);
    for l in s.sides().chunk_by(same_edge) {
        let (a, b) = (s.points[l[0].0 as usize], s.points[l[0].1 as usize]);
        let at = mul(add(a, b), 0.5);
        if dist(a, b) < limits.size {
            short.push(Detail { size: dist(a, b), at });
        }
        let [x, y] = l else { continue };
        if x.3 == y.3 {
            continue; // one of them faces the wrong way: no angle to speak of
        }
        let (m, k) = (unit(s.area(x.2 as usize)), unit(s.area(y.2 as usize)));
        if norm(m) < 0.5 || norm(k) < 0.5 {
            continue;
        }
        let between = 180.0 - dot(m, k).clamp(-1.0, 1.0).acos().to_degrees();
        if between < limits.angle {
            let other = s.triangles[y.2 as usize].iter().find(|p| **p != l[0].0 && **p != l[0].1);
            let outwards = other.is_some_and(|p| dot(m, sub(s.points[*p as usize], a)) < 0.0);
            if outwards { &mut knives } else { &mut cracks }.push(Detail { size: between, at });
        }
    }
    let tree = Tree::new(s);
    let normals: Vec<V3> = par::map(s.triangles.len(), |t| unit(s.area(t)));
    let near = |way: f64| -> Vec<Detail> {
        let all = par::map(s.triangles.len(), |t| {
            let from = add(mean(s.corners(t)), mul(normals[t], way * 1e-4 * limits.size));
            let hit = tree.first_between(from, add(from, mul(normals[t], way * limits.size)));
            // Only what faces it: the side of a corner is no wall
            hit.filter(|(_, u)| dot(normals[*u as usize], normals[t]) < -0.7)
                .map(|(x, _)| Detail { size: x * limits.size, at: from })
        });
        all.into_iter().flatten().collect()
    };
    let (mut walls, mut gaps) = if limits.size > 0.0 { (near(-1.0), near(1.0)) } else { (vec![], vec![]) };
    for list in [&mut holes, &mut short, &mut knives, &mut cracks, &mut walls, &mut gaps] {
        list.sort_by(|a, b| a.size.total_cmp(&b.size).then(a.at.partial_cmp(&b.at).unwrap()));
    }
    let found = |kind, means, cure, list| Found { kind, means, cure, list };
    vec![
        found("open_holes", "how wide", "surface-clean --holes, or surface-wrap --gap", holes),
        found("loose_pieces", "how large", "surface-clean --pieces", loose),
        found("short_edges", "how long", "surface-pinch --size", short),
        found("knife_edges", "degrees of solid between two faces", "layers end there: a blunt edge in the CAD", knives),
        found("cracks", "degrees of space between two faces", "surface-wrap --gap with a --box", cracks),
        found("thin_walls", "how thick", "cells smaller than half of it, or surface-thicken for a sheet", walls),
        found("narrow_gaps", "how wide", "cells smaller than a third of it, or surface-wrap --gap", gaps),
    ]
}

/// The first few that are not beside one listed before.
pub fn apart(list: &[Detail], most: usize, by: f64) -> Vec<&Detail> {
    let mut out: Vec<&Detail> = vec![];
    for d in list {
        if out.len() == most {
            break;
        }
        if out.iter().all(|o| dist(o.at, d.at) > by) {
            out.push(d);
        }
    }
    out
}

#[derive(Default)]
pub struct Wish {
    /// Points nearer than this become one.
    pub merge: f64,
    /// Openings up to this width are closed.
    pub holes: f64,
    /// Pieces up to this size go.
    pub pieces: f64,
    /// Pieces inside others go, and the walls of hollows.
    pub outer_only: bool,
}

#[derive(Default, Debug, PartialEq)]
pub struct Said {
    pub merged: usize,
    pub doubled: usize,
    pub pieces: usize,
    pub inner: usize,
    pub seams: usize,
    pub closed: usize,
    pub open: usize,
}

pub fn clean(s: &Surface, wish: &Wish) -> (Surface, Said) {
    let mut said = Said::default();
    let mut out = s.clone();
    if wish.merge > 0.0 {
        said.merged = weld(&mut out, wish.merge);
    }
    let before = out.triangles.len();
    single(&mut out);
    said.doubled = before - out.triangles.len();
    let (n, piece) = out.pieces();
    let all = sizes(&out, n, &piece);
    let largest = all.iter().map(|x| x.0).fold(0.0, f64::max);
    let small: Vec<bool> = all.iter().map(|x| x.0 <= wish.pieces && x.0 < largest).collect();
    let inner: Vec<bool> = if wish.outer_only {
        let tree = Tree::new(&out);
        all.iter()
            .map(|(size, volume, t)| {
                let way = mul(unit(out.area(*t)), 1e-5 * size);
                *size < largest && (*volume < 0.0 || tree.winding(add(mean(out.corners(*t)), way)) > 0.5)
            })
            .collect()
    } else {
        vec![false; n]
    };
    said.pieces = small.iter().filter(|x| **x).count();
    said.inner = (0..n).filter(|i| inner[*i] && !small[*i]).count();
    keep(&mut out, |t| !small[piece[t] as usize] && !inner[piece[t] as usize]);
    let (low, high) = bounds(out.points.iter().copied());
    said.seams = stitch(&mut out, wish.merge.max(1e-6 * dist(low, high)));
    for (rim, closes) in rims(&out) {
        if closes && rim.len() > 2 && width(&out, &rim) <= wish.holes {
            close(&mut out, &rim);
            said.closed += 1;
        } else {
            said.open += 1;
        }
    }
    drop_unused(&mut out);
    (out, said)
}

fn keep(s: &mut Surface, which: impl Fn(usize) -> bool) {
    let mut t = 0..s.triangles.len();
    s.triangles.retain(|_| which(t.next().unwrap()));
    let mut t = 0..s.solid.len();
    s.solid.retain(|_| which(t.next().unwrap()));
}

/// Points within a distance of one before them become that one.
fn weld(s: &mut Surface, within: f64) -> usize {
    let cell = |p: V3| p.map(|x| (x / within).floor() as i64);
    let mut held: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    let mut merged = 0;
    let to: Vec<u32> = (0..s.points.len() as u32)
        .map(|i| {
            let p = s.points[i as usize];
            let c = cell(p);
            let mut best: Option<(f64, u32)> = None;
            for k in 0..27 {
                let n = [c[0] + k % 3 - 1, c[1] + k / 3 % 3 - 1, c[2] + k / 9 - 1];
                for q in held.get(&n).into_iter().flatten() {
                    let d = dist(p, s.points[*q as usize]);
                    if d <= within && best.is_none_or(|b| (d, *q) < b) {
                        best = Some((d, *q));
                    }
                }
            }
            match best {
                Some((_, q)) => {
                    merged += 1;
                    q
                }
                None => {
                    held.entry(c).or_default().push(i);
                    i
                }
            }
        })
        .collect();
    for t in &mut s.triangles {
        *t = t.map(|p| to[p as usize]);
    }
    let flat: Vec<bool> = s.triangles.iter().map(|t| t[0] == t[1] || t[1] == t[2] || t[2] == t[0]).collect();
    keep(s, |t| !flat[t]);
    merged
}

/// Of triangles with the same corners one stays, or none when two of them face each other: a sheet folded flat.
pub fn single(s: &mut Surface) {
    let mut seen: HashMap<[u32; 3], Vec<(usize, bool)>> = HashMap::new();
    for (i, t) in s.triangles.iter().enumerate() {
        let mut key = *t;
        key.sort_unstable();
        let even = (0..3).any(|k| [t[k], t[(k + 1) % 3], t[(k + 2) % 3]] == key);
        seen.entry(key).or_default().push((i, even));
    }
    let mut gone = HashSet::new();
    for list in seen.values().filter(|l| l.len() > 1) {
        let even = list.iter().filter(|x| x.1).count();
        let stays = if 2 * even == list.len() { None } else { list.iter().find(|x| x.1 == (2 * even > list.len())) };
        gone.extend(list.iter().map(|x| x.0).filter(|i| Some(*i) != stays.map(|x| x.0)));
    }
    keep(s, |t| !gone.contains(&t));
}

/// Seams where one long edge meets several short ones: the triangle at the long one is cut at the points on it, so that
/// both sides have the same edges. Closing such a slit would leave triangles without width. Says how many were cut.
fn stitch(s: &mut Surface, within: f64) -> usize {
    // The open edges as their triangles run along them
    let open: Vec<(u32, u32)> =
        s.sides().chunk_by(same_edge).filter(|l| l.len() == 1).map(|l| if l[0].3 { (l[0].0, l[0].1) } else { (l[0].1, l[0].0) }).collect();
    if open.is_empty() {
        return 0;
    }
    let long = |e: &(u32, u32)| dist(s.points[e.0 as usize], s.points[e.1 as usize]);
    let h = (open.iter().map(long).sum::<f64>() / open.len() as f64).max(4.0 * within);
    let cell = |p: V3| p.map(|x| (x / h).floor() as i64);
    let mut held: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    let on: HashSet<u32> = open.iter().flat_map(|e| [e.0, e.1]).collect();
    for p in &on {
        held.entry(cell(s.points[*p as usize])).or_default().push(*p);
    }
    let mut at: HashMap<(u32, u32), usize> = HashMap::new();
    for (i, t) in s.triangles.iter().enumerate().filter(|x| x.1.iter().any(|p| on.contains(p))) {
        at.extend((0..3).map(|k| ((t[k], t[(k + 1) % 3]), i)));
    }
    let mut cut = 0;
    for (a, b) in open {
        let (p, along) = (s.points[a as usize], sub(s.points[b as usize], s.points[a as usize]));
        let steps = (norm(along) / h).ceil().max(1.0) as usize;
        let near: HashSet<u32> = (0..=steps)
            .flat_map(|i| {
                let c = cell(add(p, mul(along, i as f64 / steps as f64)));
                (0..27).map(move |k| [c[0] + k % 3 - 1, c[1] + k / 3 % 3 - 1, c[2] + k / 9 - 1])
            })
            .filter_map(|c| held.get(&c))
            .flatten()
            .copied()
            .filter(|c| *c != a && *c != b)
            .collect();
        let mut between: Vec<(f64, u32)> = near
            .into_iter()
            .filter_map(|c| {
                let r = sub(s.points[c as usize], p);
                let x = dot(r, along) / dot(along, along).max(1e-300);
                (x > 0.0 && x < 1.0 && norm(sub(r, mul(along, x))) <= within).then_some((x, c))
            })
            .collect();
        between.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let Some(t) = at.get(&(a, b)).copied().filter(|_| !between.is_empty()) else { continue };
        let far = *s.triangles[t].iter().find(|c| **c != a && **c != b).unwrap();
        if between.iter().any(|x| x.1 == far) {
            continue; // the triangle itself is a sliver along the edge
        }
        let line: Vec<u32> = [a].into_iter().chain(between.iter().map(|x| x.1)).chain([b]).collect();
        let solid = s.solid[t];
        at.remove(&(a, b));
        for (k, w) in line.windows(2).enumerate() {
            let new = [w[0], w[1], far];
            let number = if k == 0 { t } else { s.triangles.len() };
            if k == 0 {
                s.triangles[t] = new;
            } else {
                s.triangles.push(new);
                s.solid.push(solid);
            }
            at.extend((0..3).map(|k| ((new[k], new[(k + 1) % 3]), number)));
        }
        cut += 1;
    }
    cut
}

/// Close a rim with triangles between its own points, the best-shaped ears first.
fn close(s: &mut Surface, rim: &[u32]) {
    // The triangles there run along the rim, so the new ones run against it
    let mut left: Vec<u32> = rim.iter().rev().copied().collect();
    let up = unit(turned(s, &left));
    let solid = {
        let on: HashSet<u32> = rim.iter().copied().collect();
        let mut votes: HashMap<u32, usize> = HashMap::new();
        for (t, k) in s.triangles.iter().zip(&s.solid) {
            if t.iter().filter(|p| on.contains(p)).count() > 1 {
                *votes.entry(*k).or_default() += 1;
            }
        }
        votes.into_iter().max_by_key(|(k, n)| (*n, u32::MAX - k)).map_or(0, |x| x.0)
    };
    let add_one = |s: &mut Surface, t: [u32; 3]| {
        s.triangles.push(t);
        s.solid.push(solid);
    };
    while left.len() > 3 {
        let n = left.len();
        let at = |i: usize| s.points[left[i % n] as usize];
        let score = |i: usize| -> f64 {
            let (a, b, c) = (at(i + n - 1), at(i), at(i + 1));
            let area = dot(cross(sub(b, a), sub(c, a)), up);
            let long = dist(a, b).max(dist(b, c)).max(dist(c, a));
            if area <= 1e-9 * long * long {
                return -1.0 + area / (long * long).max(1e-300);
            }
            let inside = |p: V3| [(a, b), (b, c), (c, a)].iter().all(|(u, v)| dot(cross(sub(*v, *u), sub(p, *u)), up) >= 0.0);
            let free = (0..n).filter(|j| ![(i + n - 1) % n, i % n, (i + 1) % n].contains(j)).all(|j| !inside(at(j)));
            if free { area / (long * long) } else { -0.5 }
        };
        let best = (0..n).map(|i| (score(i), i)).max_by(|a, b| a.0.total_cmp(&b.0).then(b.1.cmp(&a.1))).unwrap().1;
        let t = [left[(best + n - 1) % n], left[best], left[(best + 1) % n]];
        left.remove(best);
        add_one(s, t);
    }
    add_one(s, [left[0], left[1], left[2]]);
}

fn drop_unused(s: &mut Surface) {
    let mut to = vec![u32::MAX; s.points.len()];
    let mut points = vec![];
    for t in &mut s.triangles {
        for p in t {
            if to[*p as usize] == u32::MAX {
                to[*p as usize] = points.len() as u32;
                points.push(s.points[*p as usize]);
            }
            *p = to[*p as usize];
        }
    }
    s.points = points;
}
