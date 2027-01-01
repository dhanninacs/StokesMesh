//! How good a surface mesh is to fill a volume from, and triangles folded onto each other taken out of it.

use crate::remesh::Work;
use crate::surface::*;
use crate::vec3::*;
use std::collections::{BTreeMap, BTreeSet};

/// Two triangles at an edge with less than six degrees between them: no volume mesh gets in there.
const FOLD: f64 = -0.995;

/// It goes by where they lie, not by which way each of them faces: two that face different ways in a flat wall are no fold.
pub fn folds(surface: &Surface) -> Vec<(u32, u32)> {
    surface
        .sides()
        .chunk_by(same_edge)
        .filter_map(|l| match l[..] {
            [(_, _, s, x), (_, _, t, y)] => {
                let n = [s, t].map(|t| unit(surface.area(t as usize)));
                let turn = if x == y { -1.0 } else { 1.0 };
                (turn * dot(n[0], n[1]) < FOLD).then_some((s, t))
            }
            _ => None,
        })
        .collect()
}

/// Triangles with their three corners on a line, as CAD systems write them, taken out by turning their longest edge.
/// Which way they face is only rounding, so a flat wall would seem to be folded there.
pub fn without_needles(surface: &Surface) -> Surface {
    const FLAT: f64 = 1e-4;
    let mut s = surface.clone();
    for _ in 0..20 {
        // The longest edge of each, by its place in the triangle
        let needle = |s: &Surface, t: usize| {
            let q = s.corners(t);
            let long = |k: usize| dist(q[k], q[(k + 1) % 3]);
            let k = (0..3).max_by(|a, b| long(*a).total_cmp(&long(*b))).unwrap();
            // Both others have to be longer than nothing, or there is no line to be on
            let short = long((k + 1) % 3).min(long((k + 2) % 3));
            (norm(s.area(t)) < 0.5 * FLAT * long(k) * long(k) && short > 0.01 * long(k)).then_some(k)
        };
        let found: Vec<(usize, usize)> = (0..s.triangles.len()).filter_map(|t| Some((t, needle(&s, t)?))).collect();
        if found.is_empty() {
            break;
        }
        let edges = s.edges();
        let (mut done, mut any) = (BTreeSet::new(), false);
        for (t, k) in found {
            let q = s.triangles[t];
            let (a, b, c) = (q[k], q[(k + 1) % 3], q[(k + 2) % 3]);
            let Some(list) = edges.get(&(a.min(b), a.max(b))).filter(|l| l.len() == 2) else { continue };
            let u = list.iter().map(|x| x.0 as usize).find(|u| *u != t).unwrap_or(t);
            let d = s.triangles[u].iter().copied().find(|p| *p != a && *p != b).unwrap_or(c);
            if u == t || d == c || edges.contains_key(&(c.min(d), c.max(d))) || needle(&s, u).is_some() {
                continue;
            }
            if done.contains(&t) || done.contains(&u) {
                continue;
            }
            done.extend([t, u]);
            (s.triangles[t], s.triangles[u]) = ([a, d, c], [d, b, c]);
            s.solid[t] = s.solid[u];
            any = true;
        }
        if !any {
            break;
        }
    }
    s
}

/// Close up edges at folds as long as that leaves fewer of them. Says how many are left.
pub fn unfold(surface: &Surface) -> (Surface, usize) {
    if folds(surface).is_empty() {
        return (surface.clone(), 0);
    }
    let mut w = Work::new(surface, 30.0);
    // Folds among some triangles, given as they would be
    let count = |list: &BTreeMap<u32, [V3; 3]>, w: &Work, ids: &BTreeMap<u32, [u32; 3]>| -> (usize, bool) {
        let normal = |t: u32| -> V3 {
            let [a, b, c] = list.get(&t).copied().unwrap_or_else(|| w.triangles[t as usize].map(|p| w.points[p as usize]));
            cross(sub(b, a), sub(c, a))
        };
        let mut edges: BTreeMap<(u32, u32), Vec<u32>> = BTreeMap::new();
        for (t, tri) in ids {
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                edges.entry((a.min(b), a.max(b))).or_default().push(*t);
            }
        }
        let folds = edges.values().filter(|l| l.len() == 2 && dot(unit(normal(l[0])), unit(normal(l[1]))) < FOLD).count();
        let flat = list.values().any(|[a, b, c]| {
            let long = dist(*a, *b).max(dist(*b, *c)).max(dist(*c, *a));
            norm(cross(sub(*b, *a), sub(*c, *a))) < 1e-3 * long * long
        });
        (folds, flat)
    };
    for _ in 0..20 {
        let mut changed = false;
        for (a, b) in w.edges() {
            let sides = w.on_edge(a, b);
            let [s, t] = sides[..] else { continue };
            if dot(unit(w.normal(w.triangles[s as usize])), unit(w.normal(w.triangles[t as usize]))) >= FOLD {
                continue;
            }
            // Any edge of the two, closed onto either end
            let mut best: Option<(usize, f64, u32, u32)> = None;
            let edges: BTreeSet<(u32, u32)> = [s, t]
                .iter()
                .flat_map(|t| {
                    let q = w.triangles[*t as usize];
                    [(q[0], q[1]), (q[1], q[2]), (q[2], q[0]), (q[1], q[0]), (q[2], q[1]), (q[0], q[2])]
                })
                .collect();
            for (stay, go) in edges {
                if w.hold[go as usize] > w.hold[stay as usize] {
                    continue;
                }
                let gone = w.on_edge(stay, go);
                if w.neighbours(stay).intersection(&w.neighbours(go)).count() != gone.len() {
                    continue;
                }
                let own: BTreeSet<u32> = w.around[stay as usize].union(&w.around[go as usize]).copied().collect();
                let round: BTreeSet<u32> = own
                    .iter()
                    .flat_map(|t| w.triangles[*t as usize])
                    .flat_map(|p| w.around[p as usize].iter().copied())
                    .collect();
                let ids = |to: Option<(u32, u32)>| -> BTreeMap<u32, [u32; 3]> {
                    round
                        .iter()
                        .filter(|t| to.is_none() || !gone.contains(t))
                        .map(|t| (*t, w.triangles[*t as usize].map(|p| if to.is_some_and(|x| x.0 == p) { stay } else { p })))
                        .collect()
                };
                let before = count(&BTreeMap::new(), &w, &ids(None)).0;
                let after = ids(Some((go, stay)));
                let changed: BTreeMap<u32, [V3; 3]> = after
                    .iter()
                    .filter(|(t, _)| own.contains(t))
                    .map(|(t, q)| (*t, q.map(|p| w.points[p as usize])))
                    .collect();
                let (folds, flat) = count(&changed, &w, &after);
                let far = dist(w.points[stay as usize], w.points[go as usize]);
                if !flat && folds < before && best.map_or(true, |b| (folds, far) < (b.0, b.1)) {
                    best = Some((folds, far, stay, go));
                }
            }
            if let Some((_, _, stay, go)) = best {
                let gone = w.on_edge(stay, go);
                w.merge(stay, go, &gone);
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let out = w.surface(surface);
    let left = folds(&out).len();
    (out, left)
}

pub struct Quality {
    /// Smallest angle of any triangle, in degrees, and how many are under ten.
    pub angle: f64,
    pub under_ten: usize,
    pub shortest: f64,
    pub longest: f64,
    /// Where the worst triangle is, and its longest edge.
    pub at: V3,
    pub there: f64,
}

/// What to do about triangles so narrow that cells on them come out inside out, if there are any.
pub fn narrow(surface: &Surface) -> Option<String> {
    let q = quality(surface);
    (q.angle < 3.0).then(|| {
        format!(
            "The narrowest triangle has {:.2} degrees, at {:.6} {:.6} {:.6}: a small step or edge of the drawing, or a \
             narrow gap. Cells there can come out inside out. surface-pinch --size {:.1e} takes a step away; use it on this surface, \
             after surface-remesh. It would close a gap that is meant to be there: that needs a shorter --length, or blocks",
            q.angle,
            q.at[0],
            q.at[1],
            q.at[2],
            0.25 * q.there
        )
    })
}

pub fn quality(surface: &Surface) -> Quality {
    let mut q = Quality { angle: 180.0, under_ten: 0, shortest: f64::MAX, longest: 0.0, at: [0.0; 3], there: 0.0 };
    for t in 0..surface.triangles.len() {
        let c = surface.corners(t);
        let mut least = 180.0f64;
        for k in 0..3 {
            let (u, v) = (sub(c[(k + 1) % 3], c[k]), sub(c[(k + 2) % 3], c[k]));
            least = least.min(norm(cross(u, v)).atan2(dot(u, v)).to_degrees());
            q.shortest = q.shortest.min(norm(u));
            q.longest = q.longest.max(norm(u));
        }
        q.under_ten += usize::from(least < 10.0);
        if least < q.angle {
            q.angle = least;
            q.at = mean(c);
            q.there = (0..3).map(|k| dist(c[k], c[(k + 1) % 3])).fold(0.0, f64::max);
        }
    }
    q
}
