//! Even triangles on a surface, by splitting long edges, removing short ones, swapping and smoothing (Botsch and
//! Kobbelt, Symposium on Geometry Processing, 2004). Sharp edges, open rims and borders between solids are kept.

use crate::surface::*;
use crate::vec3::*;
use std::collections::{BTreeSet, HashMap};

#[derive(Clone, Copy, PartialEq, PartialOrd, Debug)]
pub enum Hold {
    Free,
    /// On a kept edge: may move along it.
    Edge,
    Corner,
}

pub struct Work {
    pub points: Vec<V3>,
    pub triangles: Vec<[u32; 3]>,
    pub solid: Vec<u32>,
    pub alive: Vec<bool>,
    pub around: Vec<BTreeSet<u32>>,
    pub hold: Vec<Hold>,
    /// Kept edges, lower point first.
    pub kept: BTreeSet<(u32, u32)>,
}

fn pair(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

impl Work {
    pub fn new(surface: &Surface, angle: f64) -> Work {
        Work::with_bends(surface, angle).0
    }
    /// The surface to be changed, its edges sharper than `angle` kept, and how much it bends at each point.
    fn with_bends(surface: &Surface, angle: f64) -> (Work, Vec<f64>) {
        let mut w = Work {
            points: surface.points.clone(),
            triangles: surface.triangles.clone(),
            solid: surface.solid.clone(),
            alive: vec![true; surface.triangles.len()],
            around: vec![BTreeSet::new(); surface.points.len()],
            hold: vec![Hold::Free; surface.points.len()],
            kept: BTreeSet::new(),
        };
        for (i, t) in surface.triangles.iter().enumerate() {
            for p in t {
                w.around[*p as usize].insert(i as u32);
            }
        }
        let sharp = angle.to_radians().cos();
        let mut bend = vec![0.0f64; surface.points.len()];
        let mut ends: HashMap<u32, Vec<u32>> = HashMap::new();
        for ((a, b), list) in surface.edges() {
            let smooth = match list[..] {
                [(s, x), (t, y)] => {
                    let (s, t) = (s as usize, t as usize);
                    let c = dot(unit(surface.area(s)), unit(surface.area(t))).clamp(-1.0, 1.0);
                    let apart = (norm(surface.area(s)) + norm(surface.area(t)))
                        / dist(surface.points[a as usize], surface.points[b as usize]).max(1e-300);
                    if x != y && c >= sharp && apart > 0.0 {
                        for p in [a, b] {
                            bend[p as usize] = bend[p as usize].max(c.acos() / apart);
                        }
                    }
                    x != y && c >= sharp && surface.solid[s] == surface.solid[t]
                }
                _ => false,
            };
            if !smooth {
                w.kept.insert((a, b));
                ends.entry(a).or_default().push(b);
                ends.entry(b).or_default().push(a);
            }
        }
        for (p, others) in &ends {
            let at = |q: u32| surface.points[q as usize];
            w.hold[*p as usize] = match others[..] {
                // A kept edge that turns a corner has a corner there
                [a, b] if dot(unit(sub(at(a), at(*p))), unit(sub(at(b), at(*p)))) < -0.7 => Hold::Edge,
                _ => Hold::Corner,
            };
        }
        (w, bend)
    }
    pub fn on_edge(&self, a: u32, b: u32) -> Vec<u32> {
        self.around[a as usize].intersection(&self.around[b as usize]).copied().collect()
    }
    pub fn normal(&self, t: [u32; 3]) -> V3 {
        let [a, b, c] = t.map(|i| self.points[i as usize]);
        cross(sub(b, a), sub(c, a))
    }
    /// What is left, with the solids' names of the surface it was made from.
    pub fn surface(&self, from: &Surface) -> Surface {
        let w = self;
        let mut out = Surface { names: from.names.clone(), ..Default::default() };
        let mut number = vec![u32::MAX; w.points.len()];
        for (t, tri) in w.triangles.iter().enumerate() {
            if !w.alive[t] {
                continue;
            }
            out.triangles.push(tri.map(|p| {
                if number[p as usize] == u32::MAX {
                    number[p as usize] = out.points.len() as u32;
                    out.points.push(w.points[p as usize]);
                }
                number[p as usize]
            }));
            out.solid.push(w.solid[t]);
        }
        out
    }
    /// A new point `at` on the edge (a, b), its triangles cut in two there.
    pub fn split(&mut self, a: u32, b: u32, at: V3) -> u32 {
        let sides = self.on_edge(a, b);
        let m = self.points.len() as u32;
        self.points.push(at);
        self.around.push(BTreeSet::new());
        let on = self.kept.remove(&pair(a, b));
        self.hold.push(if on { Hold::Edge } else { Hold::Free });
        if on {
            self.kept.extend([pair(a, m), pair(b, m)]);
        }
        for t in sides {
            let old = self.triangles[t as usize];
            let new = self.triangles.len() as u32;
            self.triangles.push([m; 3]);
            self.solid.push(self.solid[t as usize]);
            self.alive.push(true);
            self.place(t, old.map(|p| if p == b { m } else { p }));
            self.place(new, old.map(|p| if p == a { m } else { p }));
        }
        m
    }
    /// `go` taken away and its triangles given to `stay`; `sides` are those between the two.
    pub fn merge(&mut self, stay: u32, go: u32, sides: &[u32]) {
        for t in sides {
            self.alive[*t as usize] = false;
            for p in self.triangles[*t as usize] {
                self.around[p as usize].remove(t);
            }
        }
        for t in self.around[go as usize].clone() {
            let old = self.triangles[t as usize];
            self.place(t, old.map(|p| if p == go { stay } else { p }));
        }
        let moved: Vec<(u32, u32)> = self.kept.iter().filter(|e| e.0 == go || e.1 == go).copied().collect();
        for e in moved {
            self.kept.remove(&e);
            let other = if e.0 == go { e.1 } else { e.0 };
            if other != stay {
                self.kept.insert(pair(stay, other));
            }
        }
    }
    pub fn place(&mut self, t: u32, corners: [u32; 3]) {
        for p in self.triangles[t as usize] {
            self.around[p as usize].remove(&t);
        }
        self.triangles[t as usize] = corners;
        for p in corners {
            self.around[p as usize].insert(t);
        }
    }
    pub fn edges(&self) -> BTreeSet<(u32, u32)> {
        self.triangles
            .iter()
            .zip(&self.alive)
            .filter(|x| *x.1)
            .flat_map(|(t, _)| [pair(t[0], t[1]), pair(t[1], t[2]), pair(t[2], t[0])])
            .collect()
    }
    pub fn neighbours(&self, p: u32) -> BTreeSet<u32> {
        self.around[p as usize].iter().flat_map(|t| self.triangles[*t as usize]).filter(|q| *q != p).collect()
    }
}

#[derive(Clone)]
pub struct Wish {
    /// Length wanted for the edges.
    pub length: f64,
    /// Edges where the surface turns by more than this many degrees are kept.
    pub angle: f64,
    /// Shorter edges where the surface bends: degrees it may turn along one. Zero to have one length everywhere.
    pub turn: f64,
    pub shortest: f64,
    pub passes: usize,
    /// Another length on these solids, by number, growing by `growth` times the distance away from them.
    pub on: Vec<(u32, f64)>,
    pub growth: f64,
}

/// What a surface that is being changed has to follow: the one it was made from, its kept edges and the lengths wanted.
pub struct Guide<'a> {
    tree: &'a Tree<'a>,
    to_line: Box<dyn Fn(V3) -> V3 + 'a>,
    length_at: Box<dyn Fn(V3) -> f64 + Sync + 'a>,
}

/// The nearest place on a set of lines, from places not much further away than `reach`.
fn along<'a>(lines: Vec<[V3; 2]>, reach: f64) -> Box<dyn Fn(V3) -> V3 + 'a> {
    let mut line_box: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let cell = 2.0 * reach;
    let at = move |p: V3| p.map(|x| (x / cell).floor() as i64);
    for (i, [a, b]) in lines.iter().enumerate() {
        let steps = (dist(*a, *b) / (0.5 * cell)).ceil().max(1.0) as usize;
        for k in 0..=steps {
            let list = line_box.entry(at(add(*a, mul(sub(*b, *a), k as f64 / steps as f64)))).or_default();
            if list.last() != Some(&i) {
                list.push(i);
            }
        }
    }
    Box::new(move |p: V3| -> V3 {
        let c = at(p);
        let mut best = (f64::MAX, p);
        for x in -1..=1 {
            for y in -1..=1 {
                for z in -1..=1 {
                    for i in line_box.get(&[c[0] + x, c[1] + y, c[2] + z]).into_iter().flatten() {
                        let [a, b] = lines[*i];
                        let d = sub(b, a);
                        let s = (dot(sub(p, a), d) / dot(d, d).max(1e-300)).clamp(0.0, 1.0);
                        let q = add(a, mul(d, s));
                        if dist(p, q) < best.0 {
                            best = (dist(p, q), q);
                        }
                    }
                }
            }
        }
        best.1
    })
}

pub fn remesh(surface: &Surface, wish: &Wish) -> Surface {
    let tree = Tree::new(surface);
    let (mut w, bend) = Work::with_bends(surface, wish.angle);
    // Kept edges as they were, to slide along
    let lines: Vec<[V3; 2]> = w.kept.iter().map(|(a, b)| [*a, *b].map(|p| surface.points[p as usize])).collect();
    let apart: Vec<(Surface, f64)> = wish
        .on
        .iter()
        .map(|(s, length)| {
            let mut part = surface.clone();
            part.triangles = (0..surface.triangles.len())
                .filter(|t| surface.solid[*t] == *s)
                .map(|t| surface.triangles[t])
                .collect();
            part.solid = vec![0; part.triangles.len()];
            (part, *length)
        })
        .collect();
    let near: Vec<(Tree, f64)> = apart.iter().map(|(s, l)| (Tree::new(s), *l)).collect();
    // Length wanted at a place, from how the surface bends there, growing slowly away from tight bends
    let bends: Vec<(V3, f64)> = if wish.turn > 0.0 {
        surface
            .points
            .iter()
            .zip(&bend)
            .filter(|(_, b)| **b * wish.length > wish.turn.to_radians())
            .map(|(p, b)| (*p, (wish.turn.to_radians() / b).max(wish.shortest)))
            .collect()
    } else {
        vec![]
    };
    let mut bend_box: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let wide = 4.0 * wish.length;
    let bin = |p: V3| p.map(|x| (x / wide).floor() as i64);
    for (i, (p, _)) in bends.iter().enumerate() {
        bend_box.entry(bin(*p)).or_default().push(i);
    }
    let length_at = |p: V3| -> f64 {
        let c = bin(p);
        let mut l = wish.length;
        for (tree, on) in &near {
            if *on < l {
                let reach = (l - on) / wish.growth.max(1e-3);
                l = tree.nearest(p, reach).map_or(l, |x| l.min(on + wish.growth * x.2));
            } else if tree.nearest(p, 1e-6 * on).is_some() {
                // Longer than elsewhere, but only on the solid itself
                l = *on;
            }
        }
        for x in -1..=1 {
            for y in -1..=1 {
                for z in -1..=1 {
                    for i in bend_box.get(&[c[0] + x, c[1] + y, c[2] + z]).into_iter().flatten() {
                        l = l.min(bends[*i].1 + 0.3 * dist(p, bends[*i].0));
                    }
                }
            }
        }
        l
    };
    let longest = wish.on.iter().map(|x| x.1).fold(wish.length, f64::max);
    let guide = Guide { tree: &tree, to_line: along(lines, longest), length_at: Box::new(length_at) };
    for _ in 0..wish.passes {
        guide.pass(&mut w, &BTreeSet::new());
    }
    w.surface(surface)
}

impl<'a> Guide<'a> {
    pub fn new(tree: &'a Tree<'a>, lines: Vec<[V3; 2]>, reach: f64, length_at: impl Fn(V3) -> f64 + Sync + 'a) -> Guide<'a> {
        Guide { tree, to_line: along(lines, reach), length_at: Box::new(length_at) }
    }

    /// Split, remove, swap and smooth once. The edges in `still` stay as they are; their points are to be held.
    pub fn pass(&self, w: &mut Work, still: &BTreeSet<(u32, u32)>) {
        let (tree, to_line, length_at) = (self.tree, &self.to_line, &self.length_at);
        // Split long edges, the longest first
        loop {
            let mut long: Vec<(f64, (u32, u32))> = w
                .edges()
                .into_iter()
                .filter(|e| !still.contains(e))
                .filter_map(|(a, b)| {
                    let (p, q) = (w.points[a as usize], w.points[b as usize]);
                    let r = dist(p, q) / length_at(mul(add(p, q), 0.5));
                    (r > 4.0 / 3.0).then_some((r, (a, b)))
                })
                .collect();
            if long.is_empty() || w.points.len() > 20_000_000 {
                break;
            }
            long.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
            for (_, (a, b)) in long {
                if w.on_edge(a, b).is_empty() {
                    continue;
                }
                w.split(a, b, mul(add(w.points[a as usize], w.points[b as usize]), 0.5));
            }
        }
        // Remove short edges
        for (a, b) in w.edges() {
            let sides = w.on_edge(a, b);
            if sides.is_empty() {
                continue;
            }
            let (p, q) = (w.points[a as usize], w.points[b as usize]);
            if dist(p, q) > 0.8 * length_at(mul(add(p, q), 0.5)) {
                continue;
            }
            // Onto the one that may move least
            let (stay, go) = if w.hold[a as usize] >= w.hold[b as usize] { (a, b) } else { (b, a) };
            let (hs, hg) = (w.hold[stay as usize], w.hold[go as usize]);
            let on = w.kept.contains(&pair(a, b));
            if hg == Hold::Corner || (hg == Hold::Edge && !on) || still.contains(&(a, b)) {
                continue;
            }
            // The two may only share the points across the edge, or the surface would fold onto itself
            let common = w.neighbours(stay).intersection(&w.neighbours(go)).count();
            if common != sides.len() {
                continue;
            }
            let to = if hs == hg && hs == Hold::Free { mul(add(p, q), 0.5) } else { w.points[stay as usize] };
            let good = [stay, go].iter().all(|x| {
                w.around[*x as usize].iter().filter(|t| !sides.contains(t)).all(|t| {
                    let old = w.triangles[*t as usize];
                    let before = w.normal(old);
                    let [a, b, c] = old.map(|i| if i == *x { to } else { w.points[i as usize] });
                    let after = cross(sub(b, a), sub(c, a));
                    let longest = dist(a, b).max(dist(b, c)).max(dist(c, a));
                    dot(unit(before), unit(after)) > 0.5
                        && norm(after) > 0.02 * longest * longest
                        && longest < 1.5 * length_at(to)
                })
            });
            if !good {
                continue;
            }
            w.points[stay as usize] = to;
            w.merge(stay, go, &sides);
        }
        // Swap edges for more even angles
        for (a, b) in w.edges() {
            if w.kept.contains(&(a, b)) {
                continue;
            }
            let sides = w.on_edge(a, b);
            let [s, t] = sides[..] else { continue };
            let far = |t: u32| w.triangles[t as usize].into_iter().find(|p| *p != a && *p != b).unwrap();
            let (c, d) = (far(s), far(t));
            if c == d || !w.on_edge(c, d).is_empty() {
                continue;
            }
            // s runs p, q, c with (p, q) the edge
            let ts = w.triangles[s as usize];
            let k = ts.iter().position(|x| *x == c).unwrap();
            let (p, q) = (ts[(k + 1) % 3], ts[(k + 2) % 3]);
            let new = [[c, p, d], [c, d, q]];
            let old = add(w.normal(ts), w.normal(w.triangles[t as usize]));
            let n = new.map(|x| w.normal(x));
            if n.iter().any(|m| dot(unit(*m), unit(old)) < 0.8) {
                continue;
            }
            let least = |t: [u32; 3]| {
                let x = t.map(|i| w.points[i as usize]);
                (0..3)
                    .map(|i| {
                        let (u, v) = (sub(x[(i + 1) % 3], x[i]), sub(x[(i + 2) % 3], x[i]));
                        norm(cross(u, v)).atan2(dot(u, v))
                    })
                    .fold(f64::MAX, f64::min)
            };
            let before = least(ts).min(least(w.triangles[t as usize]));
            if least(new[0]).min(least(new[1])) > before + 1e-6 {
                w.place(s, new[0]);
                w.place(t, new[1]);
            }
        }
        // Move points to the middle of their neighbours, along the surface
        let old = w.points.clone();
        for p in 0..w.points.len() as u32 {
            let i = p as usize;
            if w.around[i].is_empty() || w.hold[i] == Hold::Corner {
                continue;
            }
            let near = w.neighbours(p);
            let new = if w.hold[i] == Hold::Edge {
                let two: Vec<V3> =
                    near.iter().filter(|q| w.kept.contains(&pair(p, **q))).map(|q| old[*q as usize]).collect();
                if two.len() != 2 {
                    continue;
                }
                to_line(add(mul(old[i], 0.5), mul(mean(two), 0.5)))
            } else {
                let mut n = [0.0; 3];
                for t in &w.around[i] {
                    n = add(n, w.normal(w.triangles[*t as usize]));
                }
                let n = unit(n);
                let d = sub(mean(near.iter().map(|q| old[*q as usize])), old[i]);
                let q = add(old[i], mul(sub(d, mul(n, dot(n, d))), 0.7));
                tree.nearest(q, f64::MAX).map_or(q, |x| x.1)
            };
            let turned = w.around[i].iter().any(|t| {
                let t = w.triangles[*t as usize];
                let before = w.normal(t);
                let [a, b, c] = t.map(|k| if k == p { new } else { w.points[k as usize] });
                dot(unit(before), unit(cross(sub(b, a), sub(c, a)))) < 0.5
            });
            if !turned {
                w.points[i] = new;
            }
        }
    }
}
