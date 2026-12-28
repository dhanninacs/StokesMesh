//! Two sides of a surface mesh that are each other's copy, turned or moved, and stay so while the mesh is changed: for
//! the periodic sides of a passage. What is done to one side is done to the other in the same step.

use crate::mesh::Result;
use crate::periodic::{Place, Side};
use crate::remesh::Work;
use crate::surface::*;
use crate::vec3::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};

const NONE: u32 = u32::MAX;

pub struct Twins {
    pub place: Place,
    /// The point that answers each one on either side.
    of: Vec<u32>,
    /// The solid whose changes are made on the other one as well.
    pub leads: u32,
    pub follows: u32,
}

/// Which side an edge belongs to.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum On {
    Neither,
    Leader,
    Follower,
}

impl Twins {
    pub fn of(&self, p: u32) -> Option<u32> {
        self.of.get(p as usize).copied().filter(|q| *q != NONE)
    }
    pub fn link(&mut self, p: u32, q: u32) {
        let most = p.max(q) as usize + 1;
        if self.of.len() < most {
            self.of.resize(most, NONE);
        }
        (self.of[p as usize], self.of[q as usize]) = (q, p);
    }
    /// The surface with every point of the second side exactly where the first one's puts it.
    pub fn exact(&self, surface: &Surface) -> Surface {
        let mut new = surface.clone();
        for t in (0..surface.triangles.len()).filter(|t| surface.solid[*t] == self.leads) {
            for p in surface.triangles[t] {
                new.points[self.of[p as usize] as usize] = self.place.there(surface.points[p as usize]);
            }
        }
        new
    }
    pub fn on(&self, solids: impl Iterator<Item = u32>) -> On {
        for s in solids {
            if s == self.leads {
                return On::Leader;
            }
            if s == self.follows {
                return On::Follower;
            }
        }
        On::Neither
    }
}

fn place_of(surface: &Surface, a: u32, b: u32) -> Result<Place> {
    let side = |s: u32| {
        let faces = surface.triangles.iter().zip(&surface.solid).filter(|x| *x.1 == s).map(|x| &x.0[..]);
        Side::new(&surface.points, faces, &surface.names[s as usize])
    };
    Place::between(&side(a)?, &side(b)?)
}

fn unlike(surface: &Surface, a: u32, b: u32, p: V3) -> String {
    let (a, b) = (&surface.names[a as usize], &surface.names[b as usize]);
    format!("The sides {a} and {b} are not the same shape at ({:.6} {:.6} {:.6}): one has to be the other turned or moved", p[0], p[1], p[2])
}

/// The rim of a solid's triangles: the edges that only one of them has.
fn rim(triangles: impl Iterator<Item = [u32; 3]>) -> Vec<(u32, u32)> {
    let mut count: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for q in triangles {
        (0..3).for_each(|k| *count.entry((q[k].min(q[(k + 1) % 3]), q[k].max(q[(k + 1) % 3]))).or_default() += 1);
    }
    count.into_iter().filter(|x| x.1 == 1).map(|x| x.0).collect()
}

fn ends(edges: &[(u32, u32)]) -> BTreeSet<u32> {
    edges.iter().flat_map(|e| [e.0, e.1]).collect()
}

/// The surface with side `b` made a copy of side `a`. Points that only one of the rims has are put on the other.
pub fn same(surface: &Surface, a: u32, b: u32) -> Result<Surface> {
    let place = place_of(surface, a, b)?;
    let mut w = Work::new(surface, 180.0);
    let of = |s: u32| rim(surface.triangles.iter().zip(&surface.solid).filter(|x| *x.1 == s).map(|x| *x.0));
    let (mut ra, mut rb) = (of(a), of(b));
    let (pa, pb) = (ends(&ra), ends(&rb));
    if let Some(p) = pa.intersection(&pb).next() {
        let p = surface.points[*p as usize];
        return Err(format!(
            "The sides {} and {} touch each other at ({:.6} {:.6} {:.6}): a body that reaches its axis cannot have the same sides",
            surface.names[a as usize], surface.names[b as usize], p[0], p[1], p[2]
        ));
    }
    // Points of the two rims are one and the same when they are this near for the edges beside them
    let mut room: HashMap<u32, f64> = HashMap::new();
    for e in ra.iter().chain(&rb) {
        let l = 0.25 * dist(w.points[e.0 as usize], w.points[e.1 as usize]);
        for p in [e.0, e.1] {
            let r = room.entry(p).or_insert(l);
            *r = r.min(l);
        }
    }
    let size = ra.iter().map(|e| dist(w.points[e.0 as usize], w.points[ra[0].0 as usize])).fold(0.0, f64::max);
    let mut answer: HashMap<u32, u32> = HashMap::new();
    let mut taken: BTreeSet<u32> = BTreeSet::new();
    for p in &pa {
        let at = place.there(w.points[*p as usize]);
        let near = pb.iter().map(|q| (dist(at, w.points[*q as usize]), *q)).min_by(|x, y| x.0.total_cmp(&y.0));
        if let Some((_, q)) = near.filter(|x| x.0 < room[p].min(room[&x.1]).max(1e-7 * size) && !taken.contains(&x.1)) {
            answer.insert(*p, q);
            taken.insert(q);
        }
    }
    // Onto the nearest edge of the other rim, which it cuts in two
    let onto = |w: &mut Work, rim: &mut Vec<(u32, u32)>, at: V3| -> Result<u32> {
        let away = |e: &(u32, u32)| {
            let (p, q) = (w.points[e.0 as usize], w.points[e.1 as usize]);
            let d = sub(q, p);
            let s = (dot(sub(at, p), d) / dot(d, d).max(1e-300)).clamp(0.0, 1.0);
            dist(at, add(p, mul(d, s)))
        };
        let (i, far) = rim.iter().map(&away).enumerate().min_by(|x, y| x.1.total_cmp(&y.1)).unwrap();
        let (p, q) = rim[i];
        if far > 0.02 * size && far > 0.25 * dist(w.points[p as usize], w.points[q as usize]) {
            return Err(unlike(surface, a, b, at));
        }
        let m = w.split(p, q, at);
        rim[i] = (p, m);
        rim.push((q, m));
        Ok(m)
    };
    for p in pa.iter().filter(|p| !answer.contains_key(p)).copied().collect::<Vec<_>>() {
        let at = place.there(w.points[p as usize]);
        let q = onto(&mut w, &mut rb, at)?;
        answer.insert(p, q);
    }
    for q in pb.iter().filter(|q| !taken.contains(q)) {
        let at = place.back(w.points[*q as usize]);
        let p = onto(&mut w, &mut ra, at)?;
        answer.insert(p, *q);
    }
    let there: BTreeSet<(u32, u32)> = rb.iter().map(|e| (e.0.min(e.1), e.0.max(e.1))).collect();
    for (p, q) in &ra {
        let (x, y) = (answer[p], answer[q]);
        if !there.contains(&(x.min(y), x.max(y))) {
            return Err(unlike(surface, a, b, w.points[x as usize]));
        }
    }
    for (p, q) in &answer {
        w.points[*q as usize] = place.there(w.points[*p as usize]);
    }
    // The inside of the second side goes, and the first one's comes in its place
    let old: Vec<usize> = (0..w.triangles.len()).filter(|t| w.solid[*t] == b).collect();
    old.iter().for_each(|t| w.alive[*t] = false);
    let inner: BTreeSet<u32> = old.iter().flat_map(|t| w.triangles[*t]).collect();
    let first: Vec<usize> = (0..w.triangles.len()).filter(|t| w.solid[*t] == a).collect();
    for t in first {
        let q = w.triangles[t].map(|p| {
            *answer.entry(p).or_insert_with(|| {
                w.points.push(place.there(w.points[p as usize]));
                w.points.len() as u32 - 1
            })
        });
        w.triangles.push([q[0], q[2], q[1]]);
        w.solid.push(b);
        w.alive.push(true);
    }
    let new = w.surface(surface);
    let mut copy = Surface { points: new.points.clone(), names: vec![String::new()], ..Default::default() };
    copy.triangles = (0..new.triangles.len()).filter(|t| new.solid[*t] == b).map(|t| new.triangles[t]).collect();
    copy.solid = vec![0; copy.triangles.len()];
    let tree = Tree::new(&copy);
    for p in inner {
        let p = w.points[p as usize];
        if tree.nearest(p, 0.02 * size).is_none() {
            return Err(unlike(surface, a, b, p));
        }
    }
    Ok(new)
}

/// The points that answer each other on two sides that are each other's copy already.
pub fn find(surface: &Surface, a: u32, b: u32) -> Result<Twins> {
    let place = place_of(surface, a, b)?;
    let of = |s: u32| -> Vec<[u32; 3]> { (0..surface.triangles.len()).filter(|t| surface.solid[*t] == s).map(|t| surface.triangles[t]).collect() };
    let (first, second) = (of(a), of(b));
    let names = || (&surface.names[a as usize], &surface.names[b as usize]);
    let other = || {
        let (a, b) = names();
        format!("The sides {a} and {b} do not have the same triangles. surface-remesh --same-sides {a},{b} makes them so")
    };
    if first.len() != second.len() {
        return Err(other());
    }
    let at = |p: u32| surface.points[p as usize];
    let short = second.iter().flat_map(|t| (0..3).map(|k| dist(at(t[k]), at(t[(k + 1) % 3])))).fold(f64::MAX, f64::min);
    let cell = |p: V3| p.map(|x| (x / short).floor() as i64);
    let mut near: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    for p in second.iter().flatten().copied().collect::<BTreeSet<u32>>() {
        near.entry(cell(at(p))).or_default().push(p);
    }
    let mut twins = Twins { place, of: vec![NONE; surface.points.len()], leads: a, follows: b };
    for p in first.iter().flatten().copied().collect::<BTreeSet<u32>>() {
        let there = twins.place.there(at(p));
        let k = cell(there);
        let round = (0..27).filter_map(|i| near.get(&[k[0] + i % 3 - 1, k[1] + i / 3 % 3 - 1, k[2] + i / 9 - 1]));
        let best = round.flatten().map(|q| (dist(at(*q), there), *q)).min_by(|x, y| x.0.total_cmp(&y.0));
        match best {
            Some((d, q)) if d < 0.1 * short && twins.of(q).is_none() && p != q => twins.link(p, q),
            _ => return Err(other()),
        }
    }
    let sorted = |t: [u32; 3]| {
        let mut t = t;
        t.sort_unstable();
        t
    };
    let there: BTreeSet<[u32; 3]> = second.iter().map(|t| sorted(*t)).collect();
    if first.iter().any(|t| !there.contains(&sorted(t.map(|p| twins.of[p as usize])))) {
        return Err(other());
    }
    Ok(twins)
}

impl Work {
    /// Two sides that are to stay each other's copy from now on.
    pub fn tie(&mut self, mut twins: Twins) {
        for p in 0..self.points.len() as u32 {
            if let Some(q) = twins.of(p) {
                let (x, y) = (self.hold[p as usize], self.hold[q as usize]);
                self.hold[p as usize] = if x > y { x } else { y };
            }
        }
        let kept: Vec<(u32, u32)> = self.kept.iter().copied().collect();
        for (p, q) in kept {
            if twins.on(self.on_edge(p, q).iter().map(|t| self.solid[*t as usize])) == On::Neither {
                continue;
            }
            if let (Some(x), Some(y)) = (twins.of(p), twins.of(q)) {
                self.kept.insert((x.min(y), x.max(y)));
            }
        }
        for (p, q) in (0..self.points.len() as u32).filter_map(|p| Some((p, twins.of(p)?))).collect::<Vec<_>>() {
            // The first side's points are where they are; the others answer them exactly
            if self.around[p as usize].iter().any(|t| self.solid[*t as usize] == twins.leads) {
                self.points[q as usize] = twins.place.there(self.points[p as usize]);
            }
        }
        twins.of.resize(self.points.len(), NONE);
        self.twins = Some(twins);
    }

    pub fn side(&self, a: u32, b: u32) -> On {
        match &self.twins {
            None => On::Neither,
            Some(x) => x.on(self.on_edge(a, b).iter().map(|t| self.solid[*t as usize])),
        }
    }

    pub fn twin(&self, p: u32) -> Option<u32> {
        self.twins.as_ref()?.of(p)
    }

    /// Whether another point decides where this one goes.
    pub fn follows(&self, p: u32) -> bool {
        let Some(x) = &self.twins else { return false };
        x.of(p).is_some() && self.around[p as usize].iter().any(|t| self.solid[*t as usize] == x.follows)
    }
}
