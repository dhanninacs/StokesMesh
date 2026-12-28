//! Two sides of a mesh made into a periodic pair: the flow that leaves by one comes in by the other.

use crate::mesh::{face_geometry, Mesh, Result};
use crate::vec3::*;
use std::collections::{BTreeMap, HashMap};

/// Points may be this share of the shortest edge at them from where the other side has them.
const NEAR: f64 = 0.3;

/// How one side lies relative to the other: turned about an axis through a point, then moved.
#[derive(Clone, Copy)]
pub struct Place {
    axis: V3,
    /// In radians.
    angle: f64,
    centre: V3,
    step: V3,
}

impl Place {
    /// Both sides in the same place.
    pub fn here() -> Place {
        Place { axis: [0.0, 0.0, 1.0], angle: 0.0, centre: [0.0; 3], step: [0.0; 3] }
    }
    pub fn there(&self, p: V3) -> V3 {
        add(add(turn(sub(p, self.centre), self.axis, self.angle), self.centre), self.step)
    }
    pub fn back(&self, p: V3) -> V3 {
        add(turn(sub(sub(p, self.step), self.centre), self.axis, -self.angle), self.centre)
    }
    /// A direction at the first side as it is at the second, and the other way.
    pub fn way_there(&self, d: V3) -> V3 {
        turn(d, self.axis, self.angle)
    }
    pub fn way_back(&self, d: V3) -> V3 {
        turn(d, self.axis, -self.angle)
    }
}

/// What is needed of a side to tell how another one lies relative to it: the edges round it, and the area they go round.
/// None of it depends on the faces between.
pub struct Side {
    pub rim: Vec<(V3, V3)>,
    pub area: V3,
}

impl Side {
    /// From the corners of its faces.
    pub fn new<'a>(points: &[V3], faces: impl Iterator<Item = &'a [u32]>, name: &str) -> Result<Side> {
        let mut count: BTreeMap<(u32, u32), usize> = BTreeMap::new();
        let (mut area, mut total) = ([0.0; 3], 0.0);
        for f in faces {
            let (_, a) = face_geometry(points, f);
            (area, total) = (add(area, a), total + norm(a));
            for k in 0..f.len() {
                let (p, q) = (f[k], f[(k + 1) % f.len()]);
                *count.entry((p.min(q), p.max(q))).or_default() += 1;
            }
        }
        let rim: Vec<(V3, V3)> =
            count.iter().filter(|x| *x.1 == 1).map(|(e, _)| (points[e.0 as usize], points[e.1 as usize])).collect();
        if total <= 0.0 || norm(area) < 1e-6 * total || rim.is_empty() {
            return Err(format!("The side {name} is empty or closed on itself"));
        }
        Ok(Side { rim, area })
    }
    fn middle(&self) -> V3 {
        let long: f64 = self.rim.iter().map(|(p, q)| dist(*p, *q)).sum();
        mul(self.rim.iter().fold([0.0; 3], |s, (p, q)| add(s, mul(add(*p, *q), 0.5 * dist(*p, *q)))), 1.0 / long)
    }
    /// The three directions in which the rim is spread out least to most, each square to the others.
    fn spread(&self, middle: V3) -> [V3; 3] {
        let mut m = [[0.0; 3]; 3];
        for (p, q) in &self.rim {
            let (l, p, q) = (dist(*p, *q), sub(*p, middle), sub(*q, middle));
            for i in 0..3 {
                for j in 0..3 {
                    m[i][j] += l * ((p[i] * p[j] + q[i] * q[j]) / 3.0 + (p[i] * q[j] + q[i] * p[j]) / 6.0);
                }
            }
        }
        // Jacobi's way: turn the largest number off the diagonal to nothing, again and again
        let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        for _ in 0..60 {
            let (i, j) = [(0, 1), (0, 2), (1, 2)].into_iter().max_by(|a, b| m[a.0][a.1].abs().total_cmp(&m[b.0][b.1].abs())).unwrap();
            if m[i][j].abs() <= 1e-15 * (m[0][0] + m[1][1] + m[2][2]) {
                break;
            }
            let half = 0.5 * (2.0 * m[i][j]).atan2(m[j][j] - m[i][i]);
            let (s, c) = half.sin_cos();
            for k in 0..3 {
                (m[k][i], m[k][j]) = (c * m[k][i] - s * m[k][j], s * m[k][i] + c * m[k][j]);
            }
            for k in 0..3 {
                (m[i][k], m[j][k]) = (c * m[i][k] - s * m[j][k], s * m[i][k] + c * m[j][k]);
            }
            for k in 0..3 {
                (v[i][k], v[j][k]) = (c * v[i][k] - s * v[j][k], s * v[i][k] + c * v[j][k]);
            }
        }
        let mut order = [0, 1, 2];
        order.sort_by(|a, b| m[*a][*a].total_cmp(&m[*b][*b]));
        let [a, b, _] = order.map(|i| v[i]);
        [a, b, cross(a, b)]
    }
    /// How far places are from the rim at most.
    fn away(&self, places: impl Iterator<Item = V3>) -> f64 {
        let from = |x: V3| {
            let to = |(p, q): &(V3, V3)| {
                let d = sub(*q, *p);
                let s = (dot(sub(x, *p), d) / dot(d, d).max(1e-300)).clamp(0.0, 1.0);
                dist(x, add(*p, mul(d, s)))
            };
            self.rim.iter().map(to).fold(f64::MAX, f64::min)
        };
        places.map(from).fold(0.0, f64::max)
    }
}

/// Where patch b lies from patch a. The axis of a turn and a point on it, where they are known, settle a half turn,
/// which the sides alone do not.
pub fn place(mesh: &Mesh, a: usize, b: usize, about: Option<(V3, V3)>) -> Result<Place> {
    let side = |p: usize| {
        let p = &mesh.patches[p];
        Side::new(&mesh.points, (p.start..p.start + p.size).map(|f| &mesh.faces[f]), &p.name)
    };
    let (first, second) = (side(a)?, side(b)?);
    if let Some((axis, centre)) = about {
        let (from, to) = (unit(first.area), mul(unit(second.area), -1.0));
        let axis = unit(axis);
        let angle = dot(cross(from, to), axis).atan2(dot(from, to));
        return Ok(Place { axis, angle, centre, step: [0.0; 3] });
    }
    Place::between(&first, &second)
}

impl Place {
    /// The one turn or shift that takes a side to the other, which looks out of the body where the first looks in.
    pub fn between(a: &Side, b: &Side) -> Result<Place> {
        let (ca, cb) = (a.middle(), b.middle());
        let (from, to) = (unit(a.area), mul(unit(b.area), -1.0));
        let size = a.away([ca].into_iter()).max(a.rim.iter().map(|x| dist(x.0, ca)).fold(0.0, f64::max));
        let some = a.rim.len().div_ceil(200);
        let fit = |p: &Place| b.away(a.rim.iter().step_by(some).map(|x| p.there(x.0)));
        // Straight from one direction to the other: right for flat sides, and for all that stand along the axis
        let axis = cross(from, to);
        let angle = norm(axis).atan2(dot(from, to));
        let plain = if angle < 1e-3 {
            Some(Place { axis: [0.0, 0.0, 1.0], angle: 0.0, centre: [0.0; 3], step: sub(cb, ca) })
        } else {
            (norm(axis) > 1e-6).then(|| Place::about(unit(axis), angle, ca, cb))
        };
        if let Some(p) = plain {
            if fit(&p) < 1e-9 * size {
                return Ok(p);
            }
        }
        // Sides that lean along the axis: by how their rims are spread out, which leaves the signs open
        let (ea, eb) = (a.spread(ca), b.spread(cb));
        let mut best = plain.map(|p| (fit(&p), p));
        for (i, j) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
            let eb = [mul(eb[0], i), mul(eb[1], j), mul(eb[2], i * j)];
            let turned = |d: V3| (0..3).fold([0.0; 3], |s, k| add(s, mul(eb[k], dot(ea[k], d))));
            if dot(turned(from), to) < 0.9 {
                continue;
            }
            let m = [turned([1.0, 0.0, 0.0]), turned([0.0, 1.0, 0.0]), turned([0.0, 0.0, 1.0])];
            let skew = [m[1][2] - m[2][1], m[2][0] - m[0][2], m[0][1] - m[1][0]];
            let angle = norm(skew).atan2(m[0][0] + m[1][1] + m[2][2] - 1.0);
            let place = if angle < 1e-6 {
                Place { axis: [0.0, 0.0, 1.0], angle: 0.0, centre: [0.0; 3], step: sub(cb, ca) }
            } else if norm(skew) > 1e-6 {
                Place::about(unit(skew), angle, ca, cb)
            } else {
                // Half a turn leaves only its axis as it is
                let along = |d: V3| add(d, turned(d));
                let axis = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(along).into_iter();
                Place::about(unit(axis.max_by(|a, b| norm(*a).total_cmp(&norm(*b))).unwrap()), angle, ca, cb)
            };
            let new = fit(&place);
            // Of two that fit as well the smaller turn
            let better = best.as_ref().is_none_or(|(f, p)| new < f - 1e-8 * size || (new < f + 1e-8 * size && place.angle < p.angle - 1e-6));
            if better {
                best = Some((new, place));
            }
        }
        best.map(|x| x.1).ok_or("The two sides face the same way, so nothing can pass from one to the other".into())
    }

    /// Turned about an axis, and moved along it, so that one place goes to another.
    fn about(axis: V3, angle: f64, from: V3, to: V3) -> Place {
        // The point every turn leaves alone, in the plane square to the axis: half way between, and off to the side
        let d = sub(to, from);
        let along = mul(axis, dot(d, axis));
        let flat = sub(d, along);
        let off = mul(cross(axis, flat), 0.5 / (0.5 * angle).tan());
        Place { axis, angle, centre: add(mul(add(from, sub(to, along)), 0.5), off), step: along }
    }
}

/// Make the two patches each other's `cyclic` neighbour. Their faces have to correspond; points that are a little off
/// meet half way.
pub fn pair(mesh: &mut Mesh, a: usize, b: usize) -> Result<String> {
    let names = (mesh.patches[a].name.clone(), mesh.patches[b].name.clone());
    if a == b {
        return Err("A side cannot be paired with itself".into());
    }
    let place = place(mesh, a, b, None)?;
    let faces = |m: &Mesh, p: usize| m.patches[p].start..m.patches[p].start + m.patches[p].size;
    let unlike = |why: String| {
        format!(
            "The sides {} and {} do not have the same faces: {why}. Sweep the body from one side to the other, or use the \
             same cell size on both",
            names.0, names.1
        )
    };
    if faces(mesh, a).len() != faces(mesh, b).len() {
        return Err(unlike(format!("{} and {}", faces(mesh, a).len(), faces(mesh, b).len())));
    }
    // The shortest edge at every point of the second side
    let mut edge: HashMap<u32, f64> = HashMap::new();
    for f in faces(mesh, b) {
        let f = &mesh.faces[f];
        for (i, p) in f.iter().enumerate() {
            let q = f[(i + 1) % f.len()];
            let l = dist(mesh.points[*p as usize], mesh.points[q as usize]);
            for x in [*p, q] {
                let e = edge.entry(x).or_insert(l);
                *e = e.min(l);
            }
        }
    }
    let longest = edge.values().fold(0.0f64, |x, y| x.max(*y));
    let cell = |p: V3| p.map(|x| (x / longest).floor() as i64);
    let mut near: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    let mut listed: Vec<u32> = edge.keys().copied().collect();
    listed.sort_unstable();
    for p in &listed {
        near.entry(cell(mesh.points[*p as usize])).or_default().push(*p);
    }
    let mut partner: HashMap<u32, u32> = HashMap::new();
    let mut taken: HashMap<u32, u32> = HashMap::new();
    let mut worst = 0.0f64;
    for f in faces(mesh, a) {
        for p in &mesh.faces[f] {
            if partner.contains_key(p) {
                continue;
            }
            let at = place.there(mesh.points[*p as usize]);
            let k = cell(at);
            let mut best: Option<(f64, u32)> = None;
            for i in -1..=1 {
                for j in -1..=1 {
                    for l in -1..=1 {
                        for q in near.get(&[k[0] + i, k[1] + j, k[2] + l]).into_iter().flatten() {
                            let d = dist(at, mesh.points[*q as usize]);
                            if best.map_or(true, |b| d < b.0) {
                                best = Some((d, *q));
                            }
                        }
                    }
                }
            }
            match best {
                Some((d, q)) if d < NEAR * edge[&q] && !taken.contains_key(&q) => {
                    worst = worst.max(d / edge[&q]);
                    partner.insert(*p, q);
                    taken.insert(q, *p);
                }
                _ => return Err(unlike(format!("nothing answers the point ({:.6} {:.6} {:.6})", at[0], at[1], at[2]))),
            }
        }
    }
    for (p, q) in &partner {
        if p != q {
            let half = mul(add(mesh.points[*p as usize], place.back(mesh.points[*q as usize])), 0.5);
            mesh.points[*p as usize] = half;
            mesh.points[*q as usize] = place.there(half);
        }
    }

    // The second side's faces in the first one's order, each starting at the corner that answers the first
    let key = |f: &[u32]| {
        let mut k = f.to_vec();
        k.sort_unstable();
        k
    };
    let mut of: HashMap<Vec<u32>, usize> = faces(mesh, b).map(|f| (key(&mesh.faces[f]), f)).collect();
    let mut order = vec![];
    for f in faces(mesh, a) {
        let there: Vec<u32> = mesh.faces[f].iter().map(|p| partner[p]).collect();
        let Some(g) = of.remove(&key(&there)) else {
            return Err(unlike("their points correspond but not the faces between them".into()));
        };
        let mut loop_ = mesh.faces[g].to_vec();
        let first = loop_.iter().position(|p| *p == there[0]).unwrap();
        loop_.rotate_left(first);
        order.push((loop_, mesh.owner[g]));
    }
    let mut all = crate::mesh::Faces::new();
    let second = faces(mesh, b);
    for f in 0..mesh.faces.len() {
        if second.contains(&f) {
            let (loop_, owner) = &order[f - second.start];
            all.push(loop_);
            mesh.owner[f] = *owner;
        } else {
            all.push(&mesh.faces[f]);
        }
    }
    mesh.faces = all;
    mesh.face_zones.clear();
    for (one, other) in [(a, &names.1), (b, &names.0)] {
        let p = &mut mesh.patches[one];
        p.kind = "cyclic".into();
        p.extra = vec![("neighbourPatch".into(), other.clone()), ("matchTolerance".into(), "0.001".into())];
    }
    let how = if place.angle > 0.0 { format!("turned {:.4} degrees", place.angle.to_degrees()) } else { "moved".into() };
    Ok(format!("{} faces of {} answer those of {}, {how}; points met within {:.2} % of an edge", order.len(), names.0, names.1, 100.0 * worst))
}
