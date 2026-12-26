//! Two sides of a mesh made into a periodic pair: the flow that leaves by one comes in by the other.

use crate::mesh::{face_geometry, Mesh, Result};
use crate::vec3::*;
use std::collections::HashMap;

/// Points may be this share of the shortest edge at them from where the other side has them.
const NEAR: f64 = 0.3;

/// How one side lies relative to the other: turned about an axis through a point, then moved.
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
}

/// The middle of a patch and its area vector.
fn middle(mesh: &Mesh, patch: usize) -> Result<(V3, V3)> {
    let p = &mesh.patches[patch];
    let (mut at, mut area, mut total) = ([0.0; 3], [0.0; 3], 0.0);
    for f in p.start..p.start + p.size {
        let (c, a) = face_geometry(&mesh.points, &mesh.faces[f]);
        at = add(at, mul(c, norm(a)));
        area = add(area, a);
        total += norm(a);
    }
    if total <= 0.0 || norm(area) < 1e-6 * total {
        return Err(format!("The side {} is empty or closed on itself", p.name));
    }
    Ok((mul(at, 1.0 / total), area))
}

/// Where patch b lies from patch a. The axis of a turn and a point on it, where they are known, settle a half turn,
/// which the sides alone do not.
pub fn place(mesh: &Mesh, a: usize, b: usize, about: Option<(V3, V3)>) -> Result<Place> {
    let ((ca, na), (cb, nb)) = (middle(mesh, a)?, middle(mesh, b)?);
    let (from, to) = (unit(na), mul(unit(nb), -1.0));
    if let Some((axis, centre)) = about {
        let axis = unit(axis);
        let angle = dot(cross(from, to), axis).atan2(dot(from, to));
        return Ok(Place { axis, angle, centre, step: [0.0; 3] });
    }
    let axis = cross(from, to);
    let angle = norm(axis).atan2(dot(from, to));
    if angle < 1e-3 {
        return Ok(Place { axis: [0.0, 0.0, 1.0], angle: 0.0, centre: [0.0; 3], step: sub(cb, ca) });
    }
    if norm(axis) < 1e-6 {
        return Err("The two sides face the same way, so nothing can pass from one to the other".into());
    }
    let axis = unit(axis);
    // The point every turn leaves alone, in the plane square to the axis: half way between, and off to the side
    let d = sub(cb, ca);
    let along = mul(axis, dot(d, axis));
    let flat = sub(d, along);
    let off = mul(cross(axis, flat), 0.5 / (0.5 * angle).tan());
    Ok(Place { axis, angle, centre: add(mul(add(ca, sub(cb, along)), 0.5), off), step: along })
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
