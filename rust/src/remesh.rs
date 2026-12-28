//! Even triangles on a surface, by splitting long edges, removing short ones, swapping and smoothing (Botsch and
//! Kobbelt, Symposium on Geometry Processing, 2004). Sharp edges, open rims and borders between solids are kept.

use crate::fill::par;
use crate::mesh::Result;
use crate::sizes::Sizes;
use crate::surface::*;
use crate::twins::{self, On, Twins};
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
    pub twins: Option<Twins>,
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
            twins: None,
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
    fn longest(&self, t: [u32; 3]) -> f64 {
        let [a, b, c] = t.map(|i| self.points[i as usize]);
        dist(a, b).max(dist(b, c)).max(dist(c, a))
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
        let ends = self.neighbours(go);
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
        // Every kept edge has a triangle, so its other end was a neighbour
        for other in ends {
            if self.kept.remove(&pair(go, other)) && other != stay {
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
    /// The two triangles at an edge, and what they would be with the edge between their other two corners.
    fn swapped(&self, a: u32, b: u32) -> Option<(u32, u32, [[u32; 3]; 2])> {
        let sides = self.on_edge(a, b);
        let [s, t] = sides[..] else { return None };
        let far = |t: u32| self.triangles[t as usize].into_iter().find(|p| *p != a && *p != b).unwrap();
        let (c, d) = (far(s), far(t));
        if c == d || !self.on_edge(c, d).is_empty() {
            return None;
        }
        // s runs p, q, c with (p, q) the edge
        let ts = self.triangles[s as usize];
        let k = ts.iter().position(|x| *x == c).unwrap();
        let (p, q) = (ts[(k + 1) % 3], ts[(k + 2) % 3]);
        Some((s, t, [[c, p, d], [c, d, q]]))
    }
    /// Edges swapped for more even angles, but for those in `still`.
    fn swap(&mut self, still: &BTreeSet<(u32, u32)>) {
        for (a, b) in self.edges() {
            if self.kept.contains(&(a, b)) || still.contains(&(a, b)) {
                continue;
            }
            let on = self.side(a, b);
            if on == On::Follower {
                continue;
            }
            let Some((s, t, new)) = self.swapped(a, b) else { continue };
            let ts = self.triangles[s as usize];
            let other = match on {
                On::Leader => match self.swapped(self.twin(a).unwrap(), self.twin(b).unwrap()) {
                    None => continue,
                    x => x,
                },
                _ => None,
            };
            let old = add(self.normal(ts), self.normal(self.triangles[t as usize]));
            let n = new.map(|x| self.normal(x));
            if n.iter().any(|m| dot(unit(*m), unit(old)) < 0.8) {
                continue;
            }
            let least = |t: [u32; 3]| {
                let x = t.map(|i| self.points[i as usize]);
                (0..3)
                    .map(|i| {
                        let (u, v) = (sub(x[(i + 1) % 3], x[i]), sub(x[(i + 2) % 3], x[i]));
                        norm(cross(u, v)).atan2(dot(u, v))
                    })
                    .fold(f64::MAX, f64::min)
            };
            let before = least(ts).min(least(self.triangles[t as usize]));
            if least(new[0]).min(least(new[1])) > before + 1e-6 {
                for (s, t, new) in [Some((s, t, new)), other].into_iter().flatten() {
                    self.place(s, new[0]);
                    self.place(t, new[1]);
                }
            }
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
    /// Another length on these solids, by number. A shorter one grows by `growth` times the distance away from them; a
    /// longer one is reached that way too, from the length of the solids beside it.
    pub on: Vec<(u32, f64)>,
    pub growth: f64,
    /// Places with shorter edges.
    pub finer: Sizes,
    /// Two solids that are the same but for a turn or a shift, and are to have the same triangles.
    pub same: Option<(u32, u32)>,
}

/// What a surface that is being changed has to follow: the one it was made from, its kept edges and the lengths wanted.
pub struct Guide<'a> {
    tree: &'a Tree<'a>,
    to_line: Box<dyn Fn(V3) -> V3 + Sync + 'a>,
    length_at: Box<dyn Fn(V3) -> f64 + Sync + 'a>,
}

/// The nearest place on a set of lines, from places not much further away than `reach`.
fn along<'a>(lines: Vec<[V3; 2]>, reach: f64) -> Box<dyn Fn(V3) -> V3 + Sync + 'a> {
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

fn trees(list: &[(Surface, f64)]) -> Vec<(Tree<'_>, f64)> {
    list.iter().map(|(s, l)| (Tree::new(s), *l)).collect()
}

pub fn remesh(surface: &Surface, wish: &Wish) -> Result<Surface> {
    let alike;
    let surface = match wish.same {
        None => surface,
        Some((a, b)) => {
            alike = twins::same(surface, a, b)?;
            &alike
        }
    };
    let tree = Tree::new(surface);
    let (mut w, bend) = Work::with_bends(surface, wish.angle);
    if let Some((a, b)) = wish.same {
        w.tie(twins::find(surface, a, b)?);
    }
    // Kept edges as they were, to slide along
    let lines: Vec<[V3; 2]> = w.kept.iter().map(|(a, b)| [*a, *b].map(|p| surface.points[p as usize])).collect();
    let only = |mine: &dyn Fn(usize) -> bool| {
        let mut part = surface.clone();
        part.triangles = (0..surface.triangles.len()).filter(|t| mine(*t)).map(|t| surface.triangles[t]).collect();
        part.solid = vec![0; part.triangles.len()];
        part
    };
    let length_of = |s: u32| wish.on.iter().rev().find(|x| x.0 == s).map_or(wish.length, |x| x.1);
    let shorter: Vec<(Surface, f64)> = wish
        .on
        .iter()
        .filter(|x| x.1 < wish.length)
        .map(|(s, length)| (only(&|t| surface.solid[t] == *s), *length))
        .collect();
    // Those with longer edges, each with what touches it and has shorter ones
    let longer: Vec<(Surface, f64, Vec<(Surface, f64)>)> = wish
        .on
        .iter()
        .filter(|x| x.1 > wish.length)
        .map(|(s, length)| {
            let mut mine = vec![false; surface.points.len()];
            for t in (0..surface.triangles.len()).filter(|t| surface.solid[*t] == *s) {
                surface.triangles[t].iter().for_each(|p| mine[*p as usize] = true);
            }
            let touches = |t: usize| surface.solid[t] != *s && surface.triangles[t].iter().any(|p| mine[*p as usize]);
            let others: BTreeSet<u32> =
                (0..surface.triangles.len()).filter(|t| touches(*t)).map(|t| surface.solid[t]).collect();
            let beside = others.into_iter().filter(|o| length_of(*o) < *length);
            let beside = beside.map(|o| (only(&|t| surface.solid[t] == o && touches(t)), length_of(o))).collect();
            (only(&|t| surface.solid[t] == *s), *length, beside)
        })
        .collect();
    let near = trees(&shorter);
    let far: Vec<(Tree, f64, Vec<(Tree, f64)>)> = longer.iter().map(|(s, l, b)| (Tree::new(s), *l, trees(b))).collect();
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
        let growth = wish.growth.max(1e-3);
        let grown = |list: &[(Tree, f64)], most: f64| {
            list.iter().filter(|x| x.1 < most).fold(most, |l, (tree, on)| {
                tree.nearest(p, (most - on) / growth).map_or(l, |x| l.min(on + growth * x.2))
            })
        };
        // Longer edges only on the solid itself. A length that jumped at its rim would leave the triangles on the other
        // side lying flat against it
        let long = far.iter().filter(|(tree, on, _)| tree.nearest(p, 1e-6 * on).is_some());
        let long = long.map(|(_, on, beside)| grown(beside, *on)).fold(f64::MAX, f64::min);
        let mut l = grown(&near, if long < f64::MAX { long } else { wish.length }).min(wish.finer.at(p));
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
    Ok(w.surface(surface))
}

impl<'a> Guide<'a> {
    pub fn new(tree: &'a Tree<'a>, lines: Vec<[V3; 2]>, reach: f64, length_at: impl Fn(V3) -> f64 + Sync + 'a) -> Guide<'a> {
        Guide { tree, to_line: along(lines, reach), length_at: Box::new(length_at) }
    }

    /// The length wanted for an edge. One of two sides that are to stay alike has the shorter of what both want.
    fn length_of(&self, w: &Work, (a, b): (u32, u32)) -> f64 {
        let at = mul(add(w.points[a as usize], w.points[b as usize]), 0.5);
        let own = (self.length_at)(at);
        match &w.twins {
            Some(x) if w.side(a, b) == On::Leader => own.min((self.length_at)(x.place.there(at))),
            _ => own,
        }
    }

    /// Short edges taken away, where what is left is no worse for it. No edge gets longer than those there already,
    /// or half as long again as wanted.
    fn remove(&self, w: &mut Work, still: &BTreeSet<(u32, u32)>) {
        let edges: Vec<(u32, u32)> = w.edges().into_iter().filter(|e| !still.contains(e)).collect();
        let now = &*w;
        let short = |w: &Work, (a, b): (u32, u32)| {
            let (p, q) = (w.points[a as usize], w.points[b as usize]);
            dist(p, q) <= 0.8 * self.length_of(w, (a, b))
        };
        let list = par::map(edges.len(), |i| short(now, edges[i]).then_some(edges[i]));
        for (a, b) in list.into_iter().flatten() {
            let on = w.side(a, b);
            if w.on_edge(a, b).is_empty() || on == On::Follower {
                continue;
            }
            let (p, q) = (w.points[a as usize], w.points[b as usize]);
            if !short(w, (a, b)) {
                continue;
            }
            // Onto the one that may move least
            let (stay, go) = if w.hold[a as usize] >= w.hold[b as usize] { (a, b) } else { (b, a) };
            let (hs, hg) = (w.hold[stay as usize], w.hold[go as usize]);
            if hg == Hold::Corner || (hg == Hold::Edge && !w.kept.contains(&pair(a, b))) {
                continue;
            }
            let to = if hs == hg && hs == Hold::Free { mul(add(p, q), 0.5) } else { w.points[stay as usize] };
            let mut all = vec![(stay, go, to)];
            if on == On::Leader {
                let (s, g) = (w.twin(stay).unwrap(), w.twin(go).unwrap());
                // On a body one triangle wide the one would change what the other was judged by
                if [stay, go].iter().any(|p| w.neighbours(*p).iter().any(|n| *n == s || *n == g)) {
                    continue;
                }
                all.push((s, g, w.twins.as_ref().unwrap().place.there(to)));
            }
            if !all.iter().all(|x| self.may_merge(w, *x)) {
                continue;
            }
            for (stay, go, to) in all {
                w.points[stay as usize] = to;
                let sides = w.on_edge(stay, go);
                w.merge(stay, go, &sides);
            }
        }
    }

    /// Whether the triangles round an edge are still good when `stay`, then at `to`, is all that is left of it.
    fn may_merge(&self, w: &Work, (stay, go, to): (u32, u32, V3)) -> bool {
        let sides = w.on_edge(stay, go);
        // The two may only share the points across the edge, or the surface would fold onto itself
        let common = w.neighbours(stay).intersection(&w.neighbours(go)).count();
        if common != sides.len() {
            return false;
        }
        // No longer than wanted, or than what is there now and still to be split. Moving a point sideways makes
        // the long ones a little longer
        let length = (self.length_at)(to);
        let there = [stay, go].into_iter().flat_map(|x| &w.around[x as usize]).map(|t| w.longest(w.triangles[*t as usize]));
        let there = there.fold(1.5 * length, f64::max);
        let most = if there > 2.0 * length { there + 0.5 * length } else { there };
        [stay, go].iter().all(|x| {
            w.around[*x as usize].iter().filter(|t| !sides.contains(t)).all(|t| {
                let old = w.triangles[*t as usize];
                let before = w.normal(old);
                let was = w.longest(old);
                let [a, b, c] = old.map(|i| if i == *x { to } else { w.points[i as usize] });
                let after = cross(sub(b, a), sub(c, a));
                let longest = dist(a, b).max(dist(b, c)).max(dist(c, a));
                // One that was narrow before may stay so for now, as long as it does not turn
                let narrow = norm(before) / (was * was).max(1e-300);
                let (flat, shape) = (dot(unit(before), unit(after)), norm(after) / (longest * longest).max(1e-300));
                let fine = (flat > 0.5 && shape > 0.02) || (flat > 0.95 && shape > 0.3 * narrow);
                fine && longest <= most
            })
        })
    }

    /// Split, remove, swap and smooth once. The edges in `still` stay as they are; their points are to be held.
    pub fn pass(&self, w: &mut Work, still: &BTreeSet<(u32, u32)>) {
        let (tree, to_line) = (self.tree, &self.to_line);
        // Split long edges, the longest first
        let (mut least, mut stuck) = (f64::MAX, 0);
        loop {
            let edges: Vec<(u32, u32)> = w.edges().into_iter().filter(|e| !still.contains(e)).collect();
            let now = &*w;
            let mut long: Vec<(f64, (u32, u32))> = par::map(edges.len(), |i| {
                let (a, b) = edges[i];
                let (p, q) = (now.points[a as usize], now.points[b as usize]);
                let r = dist(p, q) / self.length_of(now, (a, b));
                (r > 4.0 / 3.0 && now.side(a, b) != On::Follower).then_some((r, (a, b)))
            })
            .into_iter()
            .flatten()
            .collect();
            if long.is_empty() || w.points.len() > 20_000_000 {
                break;
            }
            long.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
            let worst = long[0].0;
            for (_, (a, b)) in long {
                if w.on_edge(a, b).is_empty() {
                    continue;
                }
                let twins = (w.side(a, b) == On::Leader).then(|| (w.twin(a).unwrap(), w.twin(b).unwrap()));
                let at = mul(add(w.points[a as usize], w.points[b as usize]), 0.5);
                let m = w.split(a, b, at);
                if let Some((c, d)) = twins {
                    let there = w.twins.as_ref().unwrap().place.there(at);
                    let n = w.split(c, d, there);
                    w.twins.as_mut().unwrap().link(m, n);
                }
            }
            // Cutting long thin triangles shorter leaves many that are far too narrow, so those go as they come. Where the
            // size changes faster than the triangles can follow, that makes the same long edges again without end: once
            // the longest gets no shorter any more there is only splitting, which always ends
            stuck = if worst < 0.95 * least { 0 } else { stuck + 1 };
            least = least.min(worst);
            if worst > 2.0 && stuck < 3 {
                self.remove(w, still);
                w.swap(still);
            }
        }
        self.remove(w, still);
        w.swap(still);
        // Move points to the middle of their neighbours, along the surface
        let now = &*w;
        let old = &now.points;
        let new: Vec<Option<V3>> = par::map(old.len(), |i| {
            if now.around[i].is_empty() || now.hold[i] == Hold::Corner || now.follows(i as u32) {
                return None;
            }
            let p = i as u32;
            let near = now.neighbours(p);
            if now.hold[i] == Hold::Edge {
                let two: Vec<V3> =
                    near.iter().filter(|q| now.kept.contains(&pair(p, **q))).map(|q| old[*q as usize]).collect();
                return (two.len() == 2).then(|| to_line(add(mul(old[i], 0.5), mul(mean(two), 0.5))));
            }
            let n = unit(now.around[i].iter().fold([0.0; 3], |n, t| add(n, now.normal(now.triangles[*t as usize]))));
            let d = sub(mean(near.iter().map(|q| old[*q as usize])), old[i]);
            let q = add(old[i], mul(sub(d, mul(n, dot(n, d))), 0.7));
            Some(tree.nearest(q, f64::MAX).map_or(q, |x| x.1))
        });
        for (i, new) in new.into_iter().enumerate() {
            let Some(new) = new else { continue };
            let p = i as u32;
            let turned = |p: u32, new: V3| {
                w.around[p as usize].iter().any(|t| {
                    let t = w.triangles[*t as usize];
                    let before = w.normal(t);
                    let [a, b, c] = t.map(|k| if k == p { new } else { w.points[k as usize] });
                    dot(unit(before), unit(cross(sub(b, a), sub(c, a)))) < 0.5
                })
            };
            let twin = w.twin(p).map(|q| (q, w.twins.as_ref().unwrap().place.there(new)));
            if !turned(p, new) && !twin.is_some_and(|(q, there)| turned(q, there)) {
                w.points[i] = new;
                if let Some((q, there)) = twin {
                    w.points[q as usize] = there;
                }
            }
        }
    }
}
