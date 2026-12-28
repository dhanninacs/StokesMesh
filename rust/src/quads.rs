//! Triangles that go together in pairs as squares. Every point of a fine surface mesh gets a cross and a place on a
//! square grid along it; both are made to agree with those of the points round it, the sharp edges giving the start
//! (after Jakob, Tarini, Panozzo and Sorkine-Hornung, ACM Transactions on Graphics 34, 2015). Points with the same place
//! on the grid then become one, so that the surface stays closed all along.

use crate::remesh::{remesh, Hold, Wish, Work};
use crate::surface::*;
use crate::vec3::*;
use std::collections::{BTreeMap, BTreeSet, HashSet, VecDeque};

/// A point's cross and its place on the grid.
struct Field {
    normal: Vec<V3>,
    cross: Vec<V3>,
    place: Vec<V3>,
    /// Points on sharp edges have both from the edge.
    fixed: Vec<bool>,
    near: Vec<Vec<u32>>,
    size: f64,
}

fn flat(v: V3, n: V3) -> V3 {
    unit(sub(v, mul(n, dot(v, n))))
}

impl Field {
    /// Of a neighbour's four directions, seen in the plane with normal `n`, the one closest to `o`.
    fn turned(&self, u: usize, n: V3, o: V3) -> V3 {
        let a = flat(self.cross[u], n);
        let b = cross(n, a);
        let (x, y) = (dot(a, o), dot(b, o));
        if x.abs() >= y.abs() {
            mul(a, x.signum())
        } else {
            mul(b, y.signum())
        }
    }
    /// The grid place of a point nearest to `q`.
    fn beside(&self, p: usize, n: V3, q: V3) -> V3 {
        let o = flat(self.cross[p], n);
        let d = sub(q, self.place[p]);
        let step = |a: V3| (dot(d, a) / self.size).round() * self.size;
        add(self.place[p], add(mul(o, step(o)), mul(cross(n, o), step(cross(n, o)))))
    }
    /// By how much a neighbour's grid is shifted against that of `p`, and the whole steps between their own places.
    fn shift(&self, points: &[V3], p: usize, u: usize) -> (V3, [i64; 2]) {
        let n = self.normal[p];
        let o = flat(self.cross[p], n);
        let across = cross(n, o);
        let q = mul(add(points[p], points[u]), 0.5);
        // On an edge of the part the neighbour's side is this one
        let there = if self.fixed[u] { n } else { self.normal[u] };
        let d = sub(self.beside(u, there, q), self.beside(p, n, q));
        let whole = |a: V3| (dot(d, a) / self.size).round();
        let left = sub(d, add(mul(o, whole(o) * self.size), mul(across, whole(across) * self.size)));
        let far = sub(self.place[u], self.place[p]);
        let steps = [o, across].map(|a| ((dot(sub(far, left), a)) / self.size).round() as i64);
        (sub(left, mul(n, dot(n, left))), steps)
    }
    /// The nearest point of the grid to where the point itself is.
    fn settle(&mut self, points: &[V3], p: usize) {
        let n = self.normal[p];
        let q = self.beside(p, n, points[p]);
        self.place[p] = sub(q, mul(n, dot(n, sub(q, points[p]))));
    }
}

/// Points along the part's edges: each run from corner to corner in equal steps, and where every point belongs.
fn along_edges(w: &Work, size: f64) -> BTreeMap<u32, (V3, V3)> {
    let mut next: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (a, b) in &w.kept {
        next.entry(*a).or_default().push(*b);
        next.entry(*b).or_default().push(*a);
    }
    let corner = |p: u32| w.hold[p as usize] == Hold::Corner;
    let mut out = BTreeMap::new();
    let mut done: HashSet<(u32, u32)> = HashSet::new();
    let starts: Vec<u32> = next.keys().copied().filter(|p| corner(*p)).chain(next.keys().copied()).collect();
    for s in starts {
        for first in next[&s].clone() {
            if !done.insert((s.min(first), s.max(first))) {
                continue;
            }
            let mut run = vec![s, first];
            while !corner(run[run.len() - 1]) && run[run.len() - 1] != s {
                let (last, now) = (run[run.len() - 2], run[run.len() - 1]);
                let Some(to) = next[&now].iter().copied().find(|q| *q != last && !done.contains(&(now.min(*q), now.max(*q)))) else { break };
                done.insert((now.min(to), now.max(to)));
                run.push(to);
            }
            let at: Vec<V3> = run.iter().map(|p| w.points[*p as usize]).collect();
            let mut far = vec![0.0];
            for x in at.windows(2) {
                far.push(far[far.len() - 1] + dist(x[0], x[1]));
            }
            let long = far[far.len() - 1];
            let closed = run[0] == run[run.len() - 1];
            let pieces = (long / size).round().max(if closed { 3.0 } else { 1.0 });
            let place = |s: f64| {
                let i = far.partition_point(|x| *x <= s).clamp(1, far.len() - 1);
                let u = ((s - far[i - 1]) / (far[i] - far[i - 1]).max(1e-300)).clamp(0.0, 1.0);
                add(at[i - 1], mul(sub(at[i], at[i - 1]), u))
            };
            for (i, p) in run.iter().enumerate() {
                let ahead = unit(sub(at[(i + 1).min(at.len() - 1)], at[i.saturating_sub(1)]));
                let on = place((far[i] / long * pieces).round() * long / pieces);
                out.entry(*p).or_insert((ahead, on));
            }
        }
    }
    out
}

fn field(w: &Work, size: f64) -> Field {
    let n = w.points.len();
    let near: Vec<Vec<u32>> = (0..n as u32).map(|p| w.neighbours(p).into_iter().collect()).collect();
    let normal: Vec<V3> =
        w.around.iter().map(|l| unit(l.iter().fold([0.0; 3], |s, t| add(s, w.normal(w.triangles[*t as usize]))))).collect();
    let mut f = Field { normal, cross: vec![[0.0; 3]; n], place: w.points.clone(), fixed: vec![false; n], near, size };
    let mut order: Vec<u32> = vec![];
    let mut seen = vec![false; n];
    for (p, (ahead, place)) in along_edges(w, size) {
        let i = p as usize;
        (f.cross[i], f.place[i], f.fixed[i], seen[i]) = (ahead, place, true, true);
        order.push(p);
    }
    // From the edges inwards, and from anywhere where there are none
    let mut todo: VecDeque<u32> = order.drain(..).collect();
    for start in 0..n as u32 {
        if !seen[start as usize] && todo.is_empty() && !f.near[start as usize].is_empty() {
            let m = f.normal[start as usize];
            let axis = if m[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
            f.cross[start as usize] = flat(axis, m);
            seen[start as usize] = true;
            order.push(start);
            todo.push_back(start);
        }
        while let Some(p) = todo.pop_front() {
            for u in f.near[p as usize].clone() {
                let i = u as usize;
                if !seen[i] {
                    seen[i] = true;
                    let m = f.normal[i];
                    f.cross[i] = flat(f.cross[p as usize], m);
                    order.push(u);
                    todo.push_back(u);
                }
            }
        }
    }
    let own: Vec<usize> = order.iter().map(|p| *p as usize).filter(|p| !f.fixed[*p]).collect();
    for _ in 0..60 {
        for p in &own {
            let n = f.normal[*p];
            let o = f.cross[*p];
            let mut sum = o;
            for u in &f.near[*p] {
                let there = f.turned(*u as usize, n, unit(sum));
                sum = add(sum, there);
            }
            f.cross[*p] = flat(sum, n);
        }
    }
    // The first place is that of the neighbours done before, so that the grid spreads from the edges
    let mut done = f.fixed.clone();
    for p in &own {
        let before: Vec<usize> = f.near[*p].iter().map(|u| *u as usize).filter(|u| done[*u]).collect();
        if let Some(first) = before.first() {
            f.place[*p] = f.place[*first];
            f.settle(&w.points, *p);
            let sum = before.iter().fold([0.0; 3], |s, u| add(s, f.shift(&w.points, *p, *u).0));
            f.place[*p] = add(f.place[*p], mul(sum, 1.0 / before.len() as f64));
            f.settle(&w.points, *p);
        }
        done[*p] = true;
    }
    for _ in 0..120 {
        for p in &own {
            let mut sum = [0.0; 3];
            for u in &f.near[*p] {
                sum = add(sum, f.shift(&w.points, *p, *u as usize).0);
            }
            f.place[*p] = add(f.place[*p], mul(sum, 1.0 / f.near[*p].len().max(1) as f64));
            f.settle(&w.points, *p);
        }
    }
    f
}

/// How close two triangles are to a square, 1 for one. `a, b, c, d` in turn.
fn squareness(q: [V3; 4]) -> f64 {
    let n = unit(cross(sub(q[2], q[0]), sub(q[3], q[1])));
    (0..4)
        .map(|i| {
            let (u, v) = (sub(q[(i + 1) % 4], q[i]), sub(q[(i + 3) % 4], q[i]));
            let turn = dot(cross(u, v), n).atan2(dot(u, v));
            1.0 - (turn / std::f64::consts::FRAC_PI_2 - 1.0).abs()
        })
        .fold(1.0, f64::min)
}

/// The surface in even triangles that lie on a square grid as far as it can go, both halves of a square beside each other.
pub fn squares(surface: &Surface, wish: &Wish) -> Surface {
    let fine = remesh(surface, &Wish { length: wish.length / 3.0, shortest: wish.shortest / 3.0, on: vec![], same: None, ..wish.clone() }).unwrap();
    let tree = Tree::new(surface);
    let mut w = Work::new(&fine, wish.angle);
    let mut f = field(&w, wish.length);
    // Points in one place become one
    for round in 0..12 {
        let mut close: Vec<(f64, (u32, u32))> = vec![];
        for e in w.edges() {
            let (a, b) = (e.0 as usize, e.1 as usize);
            let same = match (f.fixed[a], f.fixed[b]) {
                (true, true) => dist(f.place[a], f.place[b]) < 1e-6 * wish.length,
                (true, false) => f.shift(&w.points, b, a).1 == [0, 0],
                _ => f.shift(&w.points, a, b).1 == [0, 0],
            };
            if same {
                close.push((dist(w.points[a], w.points[b]), e));
            }
        }
        if close.is_empty() {
            break;
        }
        close.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut any = false;
        for (_, (a, b)) in close {
            let sides = w.on_edge(a, b);
            if sides.is_empty() {
                continue;
            }
            let (stay, go) = if w.hold[a as usize] >= w.hold[b as usize] { (a, b) } else { (b, a) };
            let on = w.kept.contains(&(a.min(b), a.max(b)));
            let held = w.hold[go as usize];
            if held == Hold::Corner || (held == Hold::Edge && !on) {
                continue;
            }
            if w.neighbours(stay).intersection(&w.neighbours(go)).count() != sides.len() {
                continue;
            }
            // Nearer to the place they share, later rounds taking what is in the way less strictly
            let to = w.points[stay as usize];
            let least = if round < 6 { 0.3 } else { 0.0 };
            let good = w.around[go as usize].iter().filter(|t| !sides.contains(t)).all(|t| {
                let old = w.triangles[*t as usize];
                let [a, b, c] = old.map(|i| if i == go { to } else { w.points[i as usize] });
                dot(unit(w.normal(old)), unit(cross(sub(b, a), sub(c, a)))) > least
            });
            if good {
                w.merge(stay, go, &sides);
                any = true;
            }
        }
        // Towards their places, so that what was in the way may go now
        settle(&mut w, &mut f, &tree, 0.6);
        if !any {
            break;
        }
    }
    for _ in 0..4 {
        settle(&mut w, &mut f, &tree, 1.0);
        swap(&mut w, &f);
        shorten(&mut w, 0.35 * wish.length);
    }
    for _ in 0..3 {
        relax(&mut w, &tree);
        swap(&mut w, &f);
        shorten(&mut w, 0.35 * wish.length);
    }
    w.surface(surface)
}

/// The smallest angle of a triangle.
fn narrowest(x: [V3; 3]) -> f64 {
    let angle = |i: usize| {
        let (u, v) = (sub(x[(i + 1) % 3], x[i]), sub(x[(i + 2) % 3], x[i]));
        norm(cross(u, v)).atan2(dot(u, v))
    };
    angle(0).min(angle(1)).min(angle(2))
}

/// Points round narrow triangles moved to the middle of their neighbours, along the surface.
fn relax(w: &mut Work, tree: &Tree) {
    let mut poor: BTreeSet<u32> = BTreeSet::new();
    for (t, tri) in w.triangles.iter().enumerate() {
        if w.alive[t] && narrowest(tri.map(|p| w.points[p as usize])) < 0.35 {
            poor.extend(tri);
        }
    }
    for p in poor {
        let i = p as usize;
        if w.hold[i] != Hold::Free {
            continue;
        }
        let worst = |w: &Work, at: V3| {
            w.around[i].iter().map(|t| {
                let t = w.triangles[*t as usize];
                let x = t.map(|k| if k == p { at } else { w.points[k as usize] });
                let turned = dot(cross(sub(x[1], x[0]), sub(x[2], x[0])), tree.surface.area(tree.nearest(at, f64::MAX).unwrap().0 as usize)) <= 0.0;
                if turned { -1.0 } else { narrowest(x) }
            }).fold(f64::MAX, f64::min)
        };
        let middle = mean(w.neighbours(p).iter().map(|q| w.points[*q as usize]));
        let middle = tree.nearest(middle, f64::MAX).map_or(middle, |x| x.1);
        if worst(w, middle) > worst(w, w.points[i]) {
            w.points[i] = middle;
        }
    }
}

/// Points moved to their places, as far as no triangle turns over.
fn settle(w: &mut Work, f: &mut Field, tree: &Tree, share: f64) {
    for p in 0..w.points.len() {
        if w.around[p].is_empty() || w.hold[p] == Hold::Corner {
            continue;
        }
        let mut to = f.place[p];
        if !f.fixed[p] {
            to = tree.nearest(to, f64::MAX).map_or(to, |x| x.1);
        }
        for part in [share, 0.5 * share, 0.25 * share] {
            let new = add(w.points[p], mul(sub(to, w.points[p]), part));
            let turned = w.around[p].iter().any(|t| {
                let t = w.triangles[*t as usize];
                let [a, b, c] = t.map(|k| if k as usize == p { new } else { w.points[k as usize] });
                dot(unit(w.normal(t)), unit(cross(sub(b, a), sub(c, a)))) < 0.5
            });
            if !turned {
                w.points[p] = new;
                break;
            }
        }
    }
}

/// Where the grid does not fit together two points can stay close beside each other: one of them goes.
fn shorten(w: &mut Work, least: f64) {
    for (a, b) in w.edges() {
        let sides = w.on_edge(a, b);
        let long = dist(w.points[a as usize], w.points[b as usize]);
        // Or a triangle that is next to nothing, whose third point lies almost on the edge across
        let thin = || sides.iter().any(|t| narrowest(w.triangles[*t as usize].map(|p| w.points[p as usize])) < 0.15);
        if sides.is_empty() || long > least && (long > 2.5 * least || !thin()) {
            continue;
        }
        let (stay, go) = if w.hold[a as usize] >= w.hold[b as usize] { (a, b) } else { (b, a) };
        if w.hold[go as usize] != Hold::Free || w.neighbours(stay).intersection(&w.neighbours(go)).count() != sides.len() {
            continue;
        }
        let to = w.points[stay as usize];
        let good = w.around[go as usize].iter().filter(|t| !sides.contains(t)).all(|t| {
            let old = w.triangles[*t as usize];
            let [a, b, c] = old.map(|i| if i == go { to } else { w.points[i as usize] });
            dot(unit(w.normal(old)), unit(cross(sub(b, a), sub(c, a)))) > 0.5
        });
        if good {
            w.merge(stay, go, &sides);
        }
    }
}

/// Edges longer than a square's diagonal turned round, where the other way is shorter.
fn swap(w: &mut Work, f: &Field) {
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
        let at = |p: u32| w.points[p as usize];
        let ts = w.triangles[s as usize];
        let k = ts.iter().position(|x| *x == c).unwrap();
        let (p, q) = (ts[(k + 1) % 3], ts[(k + 2) % 3]);
        let new = [[c, p, d], [c, d, q]];
        let least = |t: [u32; 3]| narrowest(t.map(at));
        let before = least(ts).min(least(w.triangles[t as usize]));
        let long = dist(at(a), at(b)) >= 1.2 * f.size && dist(at(c), at(d)) <= 0.98 * dist(at(a), at(b));
        // A triangle that is next to nothing goes whatever the grid says
        if !(long || before < 0.3 && least(new[0]).min(least(new[1])) > before + 0.02) {
            continue;
        }
        let old = add(w.normal(ts), w.normal(w.triangles[t as usize]));
        if new.iter().any(|m| dot(unit(w.normal(*m)), unit(old)) < 0.8) {
            continue;
        }
        w.place(s, new[0]);
        w.place(t, new[1]);
    }
}

/// For every triangle the one it makes a square with, or none. No pair is less square than `least`, or bends by more
/// than `angle` degrees.
pub fn pairs(surface: &Surface, angle: f64, least: f64) -> Vec<Option<u32>> {
    let flat = angle.to_radians().cos();
    let mut near: Vec<Vec<(f64, u32)>> = vec![vec![]; surface.triangles.len()];
    let mut list: Vec<(f64, u32, u32)> = vec![];
    for ((a, b), on) in surface.edges() {
        let [(s, _), (t, _)] = on[..] else { continue };
        let (i, j) = (s as usize, t as usize);
        if surface.solid[i] != surface.solid[j] || dot(unit(surface.area(i)), unit(surface.area(j))) < flat {
            continue;
        }
        let far = |t: usize| surface.triangles[t].into_iter().find(|p| *p != a && *p != b).unwrap();
        let (c, d) = (far(i), far(j));
        let good = squareness([a, c, b, d].map(|p| surface.points[p as usize]));
        if good > least {
            near[i].push((good, t));
            near[j].push((good, s));
            list.push((good, s, t));
        }
    }
    list.sort_by(|a, b| b.0.total_cmp(&a.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    let mut with: Vec<Option<u32>> = vec![None; near.len()];
    for (_, s, t) in &list {
        if with[*s as usize].is_none() && with[*t as usize].is_none() {
            with[*s as usize] = Some(*t);
            with[*t as usize] = Some(*s);
        }
    }
    for l in &mut near {
        l.sort_by(|a, b| b.0.total_cmp(&a.0));
    }
    // Two that are left over, with a row of pairs between them: every one of the row takes the next
    for start in 0..with.len() as u32 {
        if with[start as usize].is_some() {
            continue;
        }
        let mut from: BTreeMap<u32, u32> = BTreeMap::new();
        let mut todo = VecDeque::from([start]);
        let mut seen = BTreeSet::from([start]);
        let mut end = None;
        'search: while let Some(s) = todo.pop_front() {
            for (_, t) in &near[s as usize] {
                if !seen.insert(*t) {
                    continue;
                }
                from.insert(*t, s);
                match with[*t as usize] {
                    None => {
                        end = Some(*t);
                        break 'search;
                    }
                    Some(o) => {
                        if seen.insert(o) && seen.len() < 400 {
                            todo.push_back(o);
                        }
                    }
                }
            }
        }
        while let Some(t) = end {
            let s = from[&t];
            let before = with[s as usize];
            with[s as usize] = Some(t);
            with[t as usize] = Some(s);
            end = before;
        }
    }
    with
}

/// A line on how square a surface's pairs are.
pub fn report(surface: &Surface, angle: f64) -> String {
    let with = pairs(surface, angle, 0.2);
    let mut good: Vec<f64> = vec![];
    for (t, o) in with.iter().enumerate() {
        if let Some(o) = o.filter(|o| *o as usize > t) {
            let (p, q) = (surface.triangles[t], surface.triangles[o as usize]);
            let k = (0..3).find(|k| !q.contains(&p[*k])).unwrap();
            let far = q.into_iter().find(|x| !p.contains(x)).unwrap();
            good.push(squareness([p[k], p[(k + 1) % 3], far, p[(k + 2) % 3]].map(|p| surface.points[p as usize])));
        }
    }
    good.sort_by(f64::total_cmp);
    let half = |s: f64| 90.0 * (1.0 - good.get((s * good.len() as f64) as usize).copied().unwrap_or(0.0));
    format!(
        "{} triangles make {} quads ({:.1} %); their corners are off a right angle by {:.0} degrees at the middle one, {:.0} at the worst twentieth",
        with.len(), good.len(), 200.0 * good.len() as f64 / with.len().max(1) as f64, half(0.5), half(0.05)
    )
}
