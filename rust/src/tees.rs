//! Hexahedra for round pipes that meet: tees, laterals, crosses and headers with several branches.
//!
//! A square core runs through the main pipe and another one up each branch, standing on the first. What is between these
//! cores and the wall is one ring of cells all over them, so the ring of a branch goes on from that of the main pipe along
//! the curve where the two pipes meet. That is the block structure long used by hand for such bodies.

use crate::blocks::{is_wall, on_patches, spacing, too_many, Want, BULGE, CORE};
use crate::improve::{improve, Limits};
use crate::mesh::*;
use crate::surface::*;
use crate::vec3::*;
use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

/// A round end of a pipe: its middle, the way out, and half its width.
struct End {
    at: V3,
    out: V3,
    r: f64,
    wall: bool,
}

/// A pipe that joins the main one, seen from that: along X, and T the way round it.
struct Branch {
    end: End,
    /// Where the two axes meet, along the main one.
    x: f64,
    /// Which quarter of the main pipe it comes out of.
    side: usize,
    e: [V3; 3],
    /// From where the axes meet to its end.
    long: f64,
    ny: usize,
}

struct Frame {
    origin: V3,
    x: V3,
    y: V3,
    z: V3,
    r: f64,
    long: f64,
}

impl Frame {
    fn round(&self, x: f64, angle: f64, r: f64) -> V3 {
        let (s, c) = angle.sin_cos();
        self.at(x, r * s, r * c)
    }
    fn at(&self, x: f64, y: f64, z: f64) -> V3 {
        add(self.origin, add(mul(self.x, x), add(mul(self.y, y), mul(self.z, z))))
    }
}

/// The flat round ends of the body, if it has such.
fn ends(s: &Surface, want: &Want) -> Vec<End> {
    let normals: Vec<V3> = (0..s.triangles.len()).map(|t| unit(s.area(t))).collect();
    let mut near: Vec<Vec<u32>> = vec![vec![]; s.triangles.len()];
    for list in s.edges().values().filter(|l| l.len() == 2) {
        near[list[0].0 as usize].push(list[1].0);
        near[list[1].0 as usize].push(list[0].0);
    }
    let mut seen = vec![false; s.triangles.len()];
    let mut out = vec![];
    for first in 0..s.triangles.len() {
        if seen[first] {
            continue;
        }
        seen[first] = true;
        let (mut list, mut i) = (vec![first], 0);
        let mut rim: Vec<u32> = vec![];
        let mut across = true;
        while i < list.len() {
            let t = list[i];
            for o in near[t].iter().map(|o| *o as usize) {
                let turn = dot(normals[o], normals[first]);
                if turn > 1.0 - 1e-7 {
                    if !seen[o] {
                        seen[o] = true;
                        list.push(o);
                    }
                } else {
                    across &= turn.abs() < 0.7;
                    rim.extend(s.triangles[t].iter().filter(|p| s.triangles[o].contains(p)));
                }
            }
            i += 1;
        }
        rim.sort_unstable();
        rim.dedup();
        if !across || rim.len() < 12 {
            continue;
        }
        let Some(at) = middle(&rim.iter().map(|p| s.points[*p as usize]).collect::<Vec<_>>(), normals[first]) else { continue };
        let far: Vec<f64> = rim.iter().map(|p| dist(s.points[*p as usize], at)).collect();
        let r = far.iter().sum::<f64>() / far.len() as f64;
        if far.iter().all(|d| (d - r).abs() < 2e-3 * r) {
            out.push(End { at, out: normals[first], r, wall: is_wall(s, first, want) });
        }
    }
    out
}

/// The middle of the circle nearest to these points of a plane, which need not be even round it.
fn middle(points: &[V3], normal: V3) -> Option<V3> {
    let from = mean(points.iter().copied());
    let a = if normal[0].abs() < 0.7 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit(cross(normal, a));
    let v = cross(normal, u);
    // Least squares of |p - c|^2 = r^2, seen from their mean
    let (mut uu, mut uv, mut vv, mut ur, mut vr) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for p in points {
        let q = sub(*p, from);
        let (x, y) = (dot(q, u), dot(q, v));
        let r = x * x + y * y;
        uu += x * x;
        uv += x * y;
        vv += y * y;
        ur += x * r;
        vr += y * r;
    }
    let area = uu * vv - uv * uv;
    if area <= 1e-9 * (uu + vv).powi(2) {
        return None;
    }
    let (x, y) = (0.5 * (ur * vv - vr * uv) / area, 0.5 * (vr * uu - ur * uv) / area);
    Some(add(from, add(mul(u, x), mul(v, y))))
}

/// The main pipe and its branches, or why this is not one. `None` when it is nothing like it.
fn pipes(s: &Surface, want: &Want) -> Option<Result<(Frame, [bool; 2], Vec<Branch>)>> {
    let mut ends = ends(s, want);
    if ends.len() < 3 {
        return None;
    }
    // The main pipe goes straight through, and of several it is the widest
    let mut run: Option<(usize, usize)> = None;
    for i in 0..ends.len() {
        for j in 0..i {
            let (a, b) = (&ends[j], &ends[i]);
            let way = unit(sub(b.at, a.at));
            let straight = dot(way, b.out) > 1.0 - 1e-5 && dot(way, a.out) < 1e-5 - 1.0;
            if straight && (a.r - b.r).abs() < 2e-3 * a.r && run.is_none_or(|(k, _)| a.r > 1.001 * ends[k].r) {
                run = Some((j, i));
            }
        }
    }
    let (i, j) = run?;
    let high = ends.remove(j);
    let low = ends.remove(i);
    let r = 0.5 * (low.r + high.r);
    let x = unit(sub(high.at, low.at));
    let mut branches = vec![];
    let mut z = None;
    for end in ends {
        let along = dot(end.out, x);
        let e3 = unit(sub(end.out, mul(x, along)));
        let sine = (1.0 - along * along).max(0.0).sqrt();
        let off = sub(end.at, low.at);
        let t = cross(e3, x);
        if sine < 1e-3 || dot(off, t).abs() > 5e-3 * r {
            return Some(Err("The axes of these pipes do not meet, so they are no tee".into()));
        }
        if sine < 0.7 {
            return Some(Err("A branch that leans by more than 45 degrees has no good hexahedra: use another type of mesh".into()));
        }
        if end.r > 1.002 * r {
            return Some(Err("A branch is wider than the pipe it joins: use another type of mesh".into()));
        }
        let z = *z.get_or_insert(e3);
        let turn = f64::atan2(dot(e3, cross(z, x)), dot(e3, z)).rem_euclid(TAU) / FRAC_PI_2;
        if (turn - turn.round()).abs() > 1e-3 {
            return Some(Err("The branches are not at right angles round the main pipe: use another type of mesh".into()));
        }
        let long = dot(off, e3) / sine;
        let e1 = unit(sub(x, mul(end.out, along)));
        branches.push(Branch {
            x: dot(off, x) - long * along,
            side: turn.round() as usize % 4,
            e: [e1, t, end.out],
            long,
            ny: 0,
            end: End { r: end.r.min(r), ..end },
        });
    }
    let z = z?;
    let frame = Frame { origin: low.at, x, y: cross(z, x), z, r, long: dist(low.at, high.at) };
    // Nothing else may be there
    for p in &s.points {
        let q = sub(*p, frame.origin);
        let (h, on) = (dot(q, x), 0.01 * r);
        let from = norm(sub(q, mul(x, h)));
        let ends = h.abs() < on || (h - frame.long).abs() < on;
        let part = |b: &Branch| {
            let q = sub(*p, b.end.at);
            let h = dot(q, b.end.out);
            let from = norm(sub(q, mul(b.end.out, h)));
            (from - b.end.r).abs() < on || (h.abs() < on && from < b.end.r + on)
        };
        if !((from - r).abs() < on || (ends && from < r + on) || branches.iter().any(part)) {
            return Some(Err(format!("These pipes have something else on them, at ({:.4} {:.4} {:.4})", p[0], p[1], p[2])));
        }
    }
    Some(Ok((frame, [low.wall, high.wall], branches)))
}

impl Branch {
    /// Where its wall meets the main pipe's, `angle` from the main axis: along X, round it from the branch's own quarter,
    /// and how far up the branch.
    fn meets(&self, f: &Frame, angle: f64) -> [f64; 3] {
        let (s, c) = angle.sin_cos();
        let r = self.end.r;
        let foot = add(mul(self.e[0], r * c), mul(self.e[1], r * s));
        // e1 and d lie in one plane with X; T is square to it
        let (d, up) = (self.e[2], cross(f.x, self.e[1]));
        let high = (f.r * f.r - (r * s).powi(2)).max(0.0).sqrt();
        let h = (high - dot(foot, up)) / dot(d, up);
        [self.x + dot(foot, f.x) + h * dot(d, f.x), (r * s).atan2(high), h]
    }
    fn at(&self, f: &Frame, a: f64, b: f64, h: f64) -> V3 {
        let from = add(f.origin, mul(f.x, self.x));
        add(from, add(mul(self.e[0], a), add(mul(self.e[1], b), mul(self.e[2], h))))
    }
}

/// The outline of a core of `nx` by `ny` cells in a circle: against the clock from the middle of its first side less 45
/// degrees, which is the one towards the first axis. With each point's angle.
fn outline(counts: [usize; 4], r: f64) -> (Vec<[f64; 2]>, Vec<f64>) {
    let (mut points, mut angles) = (vec![], vec![]);
    let corner = |k: usize| -FRAC_PI_4 + k as f64 * FRAC_PI_2;
    let on = |a: f64| [r * a.cos(), r * a.sin()];
    for (k, n) in counts.iter().enumerate() {
        let (a, b) = (on(corner(k)), on(corner(k + 1)));
        for i in 0..*n {
            let t = i as f64 / *n as f64;
            let angle = corner(k) + t * FRAC_PI_2;
            let rim = on(angle);
            points.push([0, 1].map(|c| CORE * ((1.0 - BULGE) * (a[c] + t * (b[c] - a[c])) + BULGE * rim[c])));
            angles.push(angle);
        }
    }
    (points, angles)
}

/// The points of a core from its outline, `[a][b]` with a along the first axis.
fn core(rim: &[[f64; 2]], nx: usize, ny: usize) -> Vec<Vec<[f64; 2]>> {
    let n = rim.len();
    let front = |b: usize| rim[b];
    let right = |a: usize| rim[ny + nx - a];
    let back = |b: usize| rim[ny + nx + ny - b];
    let left = |a: usize| rim[(2 * ny + nx + a) % n];
    (0..=nx)
        .map(|a| {
            let u = a as f64 / nx as f64;
            (0..=ny)
                .map(|b| {
                    let v = b as f64 / ny as f64;
                    [0, 1].map(|c| {
                        (1.0 - u) * back(b)[c] + u * front(b)[c] + (1.0 - v) * left(a)[c] + v * right(a)[c]
                            - (1.0 - u) * ((1.0 - v) * left(0)[c] + v * right(0)[c])
                            - u * ((1.0 - v) * left(nx)[c] + v * right(nx)[c])
                    })
                })
                .collect()
        })
        .collect()
}

/// Cells as lists of eight corners, four below against the clock as seen from above and four above them.
#[derive(Default)]
struct Hexes {
    points: Vec<V3>,
    cells: Vec<[u32; 8]>,
}

impl Hexes {
    fn point(&mut self, p: V3) -> u32 {
        self.points.push(p);
        self.points.len() as u32 - 1
    }

    fn mesh(self, s: &Surface) -> Mesh {
        const FACES: [[usize; 4]; 6] = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]];
        let mut open: HashMap<[u32; 4], (u32, [u32; 4])> = HashMap::new();
        let mut inner: Vec<(u32, u32, [u32; 4])> = vec![];
        for (c, q) in self.cells.iter().enumerate() {
            for f in FACES.map(|f| f.map(|k| q[k])) {
                let mut key = f;
                key.sort_unstable();
                match open.remove(&key) {
                    Some((o, g)) => inner.push((o, c as u32, g)),
                    None => {
                        open.insert(key, (c as u32, f));
                    }
                }
            }
        }
        inner.sort_unstable();
        let mut mesh = Mesh { faces: Faces::new(), points: self.points, ..Default::default() };
        for (o, n, f) in inner {
            mesh.faces.push(&f);
            mesh.owner.push(o);
            mesh.neighbour.push(n);
        }
        let mut outer: Vec<(u32, [u32; 4], V3)> =
            open.into_values().map(|(c, f)| (c, f, unit(face_geometry(&mesh.points, &f).1))).collect();
        outer.sort_unstable_by_key(|x| (x.0, x.1));
        on_patches(&mut mesh, s, &Tree::new(s), outer);
        mesh
    }
}

/// Places along the main pipe, the same for all of its cross-section.
struct Station {
    /// In the core, and on the wall far round from any branch.
    core: f64,
    wall: f64,
    /// How far from the branches here to where they are no longer felt, 0 to 1, and on which side of them; or the place
    /// within them.
    group: Option<(usize, Place)>,
}

#[derive(Clone, Copy)]
enum Place {
    Before(f64),
    In(usize),
    After(f64),
}

pub fn build(s: &Surface, want: &Want) -> Option<Result<(Mesh, String)>> {
    Some(pipes(s, want)?.and_then(|(f, walls, branches)| mesh(s, want, &f, walls, branches)))
}

fn mesh(s: &Surface, want: &Want, f: &Frame, walls: [bool; 2], mut branches: Vec<Branch>) -> Result<(Mesh, String)> {
    let r = f.r;
    let along = Want { size: if want.along > 0.0 { want.along } else { want.size }, walls: vec![], ..*want };
    let cells = |length: f64, size: f64| ((length / size - 1e-6).ceil() as usize).max(1);
    let n = cells(FRAC_PI_2 * r, want.size).max(2);
    for b in &mut branches {
        // As many cells across as keep their width round the main pipe about even, centred on its side
        let share = b.meets(f, FRAC_PI_4)[1] / FRAC_PI_4;
        let half = ((n as f64 * (1.0 - share) / 2.0).round() as usize).min((n - 1) / 2);
        b.ny = if share > 0.8 { n } else { n - 2 * half };
    }
    // Those at the same place
    branches.sort_by(|a, b| a.x.total_cmp(&b.x));
    let mut groups: Vec<Vec<usize>> = vec![];
    for (i, b) in branches.iter().enumerate() {
        match groups.last_mut() {
            Some(g) if (branches[g[0]].x - b.x).abs() < 1e-3 * r => g.push(i),
            _ => groups.push(vec![i]),
        }
    }
    for g in &groups {
        if let [a, b] = g[..] {
            let (a, b) = (&branches[a], &branches[b]);
            let square = dot(a.end.out, f.x).abs().max(dot(b.end.out, f.x).abs()) < 1e-3;
            if (a.side + 2) % 4 != b.side || !square || a.end.r.max(b.end.r) > 0.86 * r {
                return Err("Two branches at one place have to be opposite each other, square to the main pipe and no wider \
                            than 0.86 of it: use another type of mesh"
                    .into());
            }
        } else if g.len() > 2 {
            return Err("There are more than two branches at one place: use another type of mesh".into());
        }
    }
    let branches = &branches[..];
    // How far each group reaches along the main pipe: on the wall, and to where it is no longer felt
    let reach: Vec<[f64; 2]> = groups
        .iter()
        .map(|g| {
            let x = |a: f64| g.iter().map(move |b| branches[*b].meets(f, a)[0]);
            [x(PI).fold(f64::MAX, f64::min), x(0.0).fold(f64::MIN, f64::max)]
        })
        .collect();
    let mut felt = vec![[0.0; 2]; groups.len()];
    for (i, [low, high]) in reach.iter().enumerate() {
        let before = if i == 0 { 0.0 } else { 0.5 * (reach[i - 1][1] + low) };
        let after = if i + 1 == groups.len() { f.long } else { 0.5 * (reach[i + 1][0] + high) };
        if low - before < 0.1 * r || after - high < 0.1 * r {
            return Err("A branch is too near an end of the main pipe or another branch: use another type of mesh".into());
        }
        // A rest too short for cells of its own is taken in
        let room = |far: f64, near: f64| if (far - near).abs() < 1.5 * r { far } else { near + (far - near).signum() * r };
        felt[i] = [room(before, *low), room(after, *high)];
    }

    let (section, _) = outline([n; 4], r);
    // The section's first axis is Z and its second Y, as angles are counted from Z
    let inside = core(&section, n, n);
    let top = inside[n][n / 2][0];
    // Under a narrow branch the core comes nearer to the wall, so that the ring is about as thick as the branch's own
    let lift = |b: &Branch| (r - top) * (1.0 - b.end.r / r);
    let mut stations: Vec<Station> = vec![];
    let plain = |stations: &mut Vec<Station>, from: f64, to: f64, low: bool, high: bool| {
        if to - from > 1e-9 * f.long {
            let at = spacing(to - from, low, high, &along);
            let list = at[..at.len() - 1].iter().map(|x| Station { core: from + x, wall: from + x, group: None });
            stations.extend(list);
        }
    };
    let mut now = 0.0;
    for (i, g) in groups.iter().enumerate() {
        let [low, high] = felt[i];
        plain(&mut stations, now, low, now == 0.0 && walls[0], false);
        let nx = g.iter().map(|b| cells(FRAC_PI_2 * branches[*b].end.r, want.size).max(2)).max().unwrap();
        // The core of the widest, where it stands on that of the main pipe
        let wide = g.iter().map(|b| &branches[*b]).max_by(|a, b| a.end.r.total_cmp(&b.end.r)).unwrap();
        let lean = dot(wide.end.out, f.x);
        let sine = (1.0 - lean * lean).sqrt();
        let half = outline([2; 4], wide.end.r).0[1][0] / sine;
        let middle = wide.x + (top + lift(wide)) * lean / sine;
        let own = [middle - half, middle + half];
        let corner = [wide.meets(f, 3.0 * FRAC_PI_4)[0], wide.meets(f, FRAC_PI_4)[0]];
        let wall = [0, 1].map(|k| 0.5 * (own[k] + corner[k]));
        let part = |from: f64, to: f64, low: bool, high: bool| -> Vec<f64> {
            let at = spacing(to - from, low, high, &along);
            at.iter().map(|x| x / (to - from)).collect()
        };
        let before = part(low, corner[0], low == 0.0 && walls[0], false);
        for t in &before[..before.len() - 1] {
            let mix = |to: f64| low + (to - low) * t;
            stations.push(Station { core: mix(own[0]), wall: mix(wall[0]), group: Some((i, Place::Before(1.0 - t))) });
        }
        for k in 0..=nx {
            let mix = |x: [f64; 2]| x[0] + (x[1] - x[0]) * k as f64 / nx as f64;
            stations.push(Station { core: mix(own), wall: mix(wall), group: Some((i, Place::In(k))) });
        }
        let after = part(corner[1], high, false, high == f.long && walls[1]);
        for t in &after[1..after.len() - 1] {
            let mix = |from: f64| from + (high - from) * t;
            stations.push(Station { core: mix(own[1]), wall: mix(wall[1]), group: Some((i, Place::After(*t))) });
        }
        now = high;
    }
    plain(&mut stations, now, f.long, false, walls[1]);
    stations.push(Station { core: f.long, wall: f.long, group: None });

    // The outer points: along X and round it
    let regular = |j: usize| -FRAC_PI_4 + j as f64 / n as f64 * FRAC_PI_2;
    let around = 4 * n;
    let counts = |b: &Branch, nx: usize| [b.ny, nx, b.ny, nx];
    let nx_of: Vec<usize> = (0..groups.len())
        .map(|i| stations.iter().filter(|s| matches!(s.group, Some((g, Place::In(_))) if g == i)).count() - 1)
        .collect();
    let groups_of: Vec<usize> = (0..branches.len()).map(|b| groups.iter().position(|g| g.contains(&b)).unwrap()).collect();
    // A branch's place on a line round the main pipe that is beside it or at one of its own
    let edge = |b: &Branch, nx: usize, place: Place, v: f64, far: f64, at: usize| -> [f64; 2] {
        // `v` from -1 to 1 across the branch, `far` is the regular angle there
        let sign = v.signum();
        let from = |angle: f64| {
            let m = b.meets(f, angle);
            [m[0], m[1]]
        };
        let mix = |a: [f64; 2], t: f64, x: f64| [a[0] + (x - a[0]) * t, a[1] + (far - a[1]) * t];
        match place {
            Place::In(k) => {
                let t = k as f64 / nx as f64;
                from(sign * (3.0 * FRAC_PI_4 - t * FRAC_PI_2))
            }
            Place::Before(t) => mix(from(PI - v * FRAC_PI_4), t, felt[at][0]),
            Place::After(t) => mix(from(v * FRAC_PI_4), t, felt[at][1]),
        }
    };
    let first_of = |b: &Branch| b.side * n + (n - b.ny) / 2;
    let on_wall = |k: usize, j: usize| -> [f64; 2] {
        let st = &stations[k];
        let mut out = [st.wall, regular(j)];
        let Some((i, place)) = st.group else { return out };
        let two = groups[i].len() == 2;
        for b in groups[i].iter().map(|b| &branches[*b]) {
            let middle = b.side as f64 * FRAC_PI_2;
            // Steps round from the branch's first line
            let step = (j + around - first_of(b)) % around;
            // At either end of the branch the whole line across it is on the curve; between them nothing is left of it but
            // its two ends
            let place = match place {
                Place::In(0) => Place::Before(0.0),
                Place::In(k) if k == nx_of[i] => Place::After(0.0),
                other => other,
            };
            if step <= b.ny && (step == 0 || step == b.ny || !matches!(place, Place::In(_))) {
                let v = 2.0 * step as f64 / b.ny as f64 - 1.0;
                let e = edge(b, nx_of[i], place, v, regular(first_of(b) + step) - middle, i);
                return [e[0], e[1] + middle];
            }
            // Elsewhere the lines give way less and less
            let whole = if two { (2 * n - b.ny) / 2 } else { (around - b.ny) / 2 };
            for (v, away) in [(1.0, step as i64 - b.ny as i64), (-1.0, (around - step) as i64)] {
                if away > 0 && away < whole as i64 {
                    let j0 = if v > 0.0 { first_of(b) + b.ny } else { first_of(b) };
                    let e = edge(b, nx_of[i], place, v, regular(j0) - middle, i);
                    let w = 1.0 - away as f64 / whole as f64;
                    out[0] += w * (e[0] - st.wall);
                    out[1] += w * (e[1] + middle - regular(j0));
                }
            }
        }
        out
    };

    let mut h = Hexes::default();
    // The main core
    let ns = stations.len();
    let grid = |k: usize, a: usize, b: usize| (k * (n + 1) * (n + 1) + a * (n + 1) + b) as u32;
    let smooth = |t: f64| (1.0 - t.clamp(0.0, 1.0)).powi(2) * (1.0 + 2.0 * t.clamp(0.0, 1.0));
    for (k, st) in stations.iter().enumerate() {
        // How much of each branch is felt here
        let near: Vec<(&Branch, f64)> = groups
            .iter()
            .enumerate()
            .flat_map(|(i, g)| {
                let own = |s: &&Station| matches!(s.group, Some((g, Place::In(_))) if g == i);
                let (low, high) = (stations.iter().find(own).unwrap().core, stations.iter().rfind(own).unwrap().core);
                let off = (low - st.core).max(st.core - high).max(0.0);
                let last = k == 0 || k + 1 == stations.len();
                let share = if last { 0.0 } else { smooth(off / r) };
                g.iter().map(move |b| (*b, share))
            })
            .map(|(b, share)| (&branches[b], share))
            .collect();
        for row in &inside {
            for p in row {
                let mut q = [p[1], p[0]];
                for (b, share) in &near {
                    let (s, c) = (b.side as f64 * FRAC_PI_2).sin_cos();
                    let (up, across) = (p[1] * s + p[0] * c, (p[1] * c - p[0] * s).abs());
                    let own = inside[n][(n - b.ny) / 2][1].abs();
                    let beside = smooth((across - own) / (1.2 * top - own).max(0.2 * top));
                    let by = lift(b) * share * beside * (up / top).clamp(0.0, 1.0).powi(2);
                    q = [q[0] + s * by, q[1] + c * by];
                }
                h.point(f.at(st.core, q[0], q[1]));
            }
        }
    }
    for k in 0..ns - 1 {
        for a in 0..n {
            for b in 0..n {
                // X, Y, Z
                let low = [(k, b), (k + 1, b), (k + 1, b + 1), (k, b + 1)];
                let [p, q, u, v] = low.map(|(k, b)| grid(k, a, b));
                let [pp, qq, uu, vv] = low.map(|(k, b)| grid(k, a + 1, b));
                h.cells.push([p, q, u, v, pp, qq, uu, vv]);
            }
        }
    }
    // Round the core as `outline` goes: Z first, so a is Z
    let foot = |k: usize, j: usize| {
        let (j, i) = (j % around / n, j % n);
        let (a, b) = match j {
            0 => (n, i),
            1 => (n - i, n),
            2 => (0, n - i),
            _ => (i, 0),
        };
        grid(k, a, b)
    };
    // The ring: for each point of the cores its own on the wall, the way in from there, and how much longer that way is
    // than square to the wall
    struct Column {
        foot: u32,
        wall: V3,
        way: V3,
        longer: f64,
    }
    let mut columns: Vec<Column> = vec![];
    let mut sides: Vec<[usize; 4]> = vec![];
    let hidden = |k: usize, j: usize, whole: bool| {
        // Whether a branch stands on this point, or cell, of the main core
        let Some((i, Place::In(x))) = stations[k].group else { return None };
        groups[i].iter().copied().find(|b| {
            let b = &branches[*b];
            let step = (j + around - first_of(b)) % around;
            if whole { x < nx_of[i] && step < b.ny } else { x > 0 && x < nx_of[i] && step > 0 && step < b.ny }
        })
    };
    let mut column_of = vec![usize::MAX; ns * around];
    for k in 0..ns {
        for j in (0..around).filter(|j| hidden(k, *j, false).is_none()) {
            let [x, angle] = on_wall(k, j);
            column_of[k * around + j] = columns.len();
            let wall = f.round(x, angle, r);
            columns.push(Column { foot: foot(k, j), wall, way: sub(f.round(x, angle, 0.0), f.round(x, angle, 1.0)), longer: 1.0 });
        }
    }
    for k in 0..ns - 1 {
        for j in (0..around).filter(|j| hidden(k, *j, true).is_none()) {
            let l = (j + 1) % around;
            sides.push([(k, j), (k + 1, j), (k + 1, l), (k, l)].map(|(k, j)| column_of[k * around + j]));
        }
    }
    // The branches
    for (i, g) in groups.iter().enumerate() {
        let (nx, start) = (nx_of[i], stations.iter().position(|s| matches!(s.group, Some((g, Place::In(0))) if g == i)).unwrap());
        for b in g.iter().map(|b| &branches[*b]) {
            let (rim, angles) = outline(counts(b, nx), b.end.r);
            let own = core(&rim, nx, b.ny);
            let turns = angles.len();
            let meets: Vec<f64> = angles.iter().map(|a| b.meets(f, *a)[2]).collect();
            let highest = meets.iter().copied().fold(0.0, f64::max);
            let mean_high = meets.iter().sum::<f64>() / turns as f64;
            if b.long - highest < 0.1 * b.end.r {
                return Err("A branch is too short for cells of its own: use another type of mesh".into());
            }
            let even = if b.long - highest < 1.5 * b.end.r { b.long } else { highest + b.end.r };
            let part = spacing(even - mean_high, false, even == b.long && b.end.wall, &along);
            let mut at: Vec<(f64, f64)> = part[1..].iter().map(|x| (x / (even - mean_high), even)).collect();
            if even < b.long {
                at.extend(spacing(b.long - even, false, b.end.wall, &along)[1..].iter().map(|x| (1.0, even + x)));
            }
            // Its core, from where it stands on the main one
            let mut below: Vec<u32> = vec![];
            for a in 0..=nx {
                for c in 0..=b.ny {
                    below.push(foot(start + a, first_of(b) + c));
                }
            }
            let from = add(f.origin, mul(f.x, b.x));
            let stands: Vec<V3> = below
                .iter()
                .map(|p| {
                    let q = sub(h.points[*p as usize], from);
                    b.e.map(|e| dot(q, e))
                })
                .collect();
            let ring_foot = |t: usize| {
                let (a, c) = match t {
                    t if t < b.ny => (nx, t),
                    t if t < b.ny + nx => (nx - (t - b.ny), b.ny),
                    t if t < 2 * b.ny + nx => (0, b.ny - (t - b.ny - nx)),
                    t => (t - 2 * b.ny - nx, 0),
                };
                a * (b.ny + 1) + c
            };
            let mut ring: Vec<usize> = (0..turns)
                .map(|t| {
                    let q = ring_foot(t);
                    let (k, j) = (start + q / (b.ny + 1), (first_of(b) + q % (b.ny + 1)) % around);
                    // Between both walls
                    let c = &mut columns[column_of[k * around + j]];
                    let into = mul(add(mul(b.e[0], angles[t].cos()), mul(b.e[1], angles[t].sin())), -1.0);
                    let way = unit(add(c.way, into));
                    c.longer = 1.0 / dot(way, into).max(0.5);
                    c.way = way;
                    column_of[k * around + j]
                })
                .collect();
            for (t, high) in at {
                let next: Vec<u32> = (0..=nx)
                    .flat_map(|a| (0..=b.ny).map(move |c| (a, c)))
                    .map(|(a, c)| {
                        let low = stands[a * (b.ny + 1) + c];
                        let up = if t < 1.0 { low[2] + t * (even - low[2]) } else { high };
                        // Its own shape from as far up as the pipe is wide
                        let turned = ((up - low[2]) / (even - low[2])).min(1.0);
                        let q = own[a][c];
                        h.point(b.at(f, low[0] + turned * (q[0] - low[0]), low[1] + turned * (q[1] - low[1]), up))
                    })
                    .collect();
                let id = |a: usize, c: usize| a * (b.ny + 1) + c;
                for a in 0..nx {
                    for c in 0..b.ny {
                        let q = [id(a, c), id(a + 1, c), id(a + 1, c + 1), id(a, c + 1)];
                        let [p0, p1, p2, p3] = q.map(|k| below[k]);
                        let [p4, p5, p6, p7] = q.map(|k| next[k]);
                        h.cells.push([p0, p1, p2, p3, p4, p5, p6, p7]);
                    }
                }
                let above: Vec<usize> = (0..turns)
                    .map(|k| {
                        let up = if t < 1.0 { meets[k] + t * (even - meets[k]) } else { high };
                        let (s, c) = angles[k].sin_cos();
                        let into = mul(add(mul(b.e[0], c), mul(b.e[1], s)), -1.0);
                        let wall = b.at(f, b.end.r * c, b.end.r * s, up);
                        columns.push(Column { foot: next[ring_foot(k)], wall, way: into, longer: 1.0 });
                        columns.len() - 1
                    })
                    .collect();
                for k in 0..turns {
                    let l = (k + 1) % turns;
                    sides.push([ring[k], ring[l], above[l], above[k]]);
                }
                ring = above;
                below = next;
            }
        }
    }
    // The ring's own points, small cells at the wall
    let layered = (0..s.triangles.len()).any(|t| {
        let n = unit(s.area(t));
        let end = branches.iter().map(|b| b.end.out).chain([f.x, mul(f.x, -1.0)]).any(|d| dot(d, n) > 1.0 - 1e-6);
        !end && is_wall(s, t, want)
    });
    let width = r - section.iter().map(|p| p[0].hypot(p[1])).sum::<f64>() / around as f64;
    let at = spacing(width, false, layered, want);
    let count = h.cells.len() + sides.len() * (at.len() - 1);
    if count > want.most {
        return Err(too_many(count, want));
    }
    let levels: Vec<Vec<u32>> = columns
        .iter()
        .map(|c| {
            let low = h.points[c.foot as usize];
            let long = dist(low, c.wall);
            // No further off the wall than half the way to the core, or the line would turn back
            let off = dot(sub(low, c.wall), c.way).clamp(0.2 * long, long);
            let (wide, bend) = (off / c.longer, add(c.wall, mul(c.way, 0.5 * off)));
            let mut out = vec![c.foot];
            for d in &at[1..at.len() - 1] {
                let s = d / width;
                let t = if wide > 0.5 * width { (d + (wide - width) * s * s * (3.0 - 2.0 * s)) / wide } else { s };
                // Square to the wall there, and on to the core
                let q = add(add(mul(low, (1.0 - t) * (1.0 - t)), mul(bend, 2.0 * t * (1.0 - t))), mul(c.wall, t * t));
                out.push(h.point(q));
            }
            out.push(h.point(c.wall));
            out
        })
        .collect();
    for q in sides {
        for l in 0..at.len() - 1 {
            let [a, b, c, d] = q.map(|k| levels[k][l]);
            let [e, f, g, i] = q.map(|k| levels[k][l + 1]);
            h.cells.push([a, b, c, d, e, f, g, i]);
        }
    }
    // Where a narrow branch leans the cells beside it may need a hand
    let near = Limits { non_orthogonality: 72.0, skewness: 3.7, pyramid: 0.02, ..Limits::NONE };
    let mesh = improve(&h.mesh(s), near, 12, |_| true).mesh;
    let most = Limits { non_orthogonality: 80.0, skewness: 4.0, pyramid: 1e-3, ..Limits::NONE };
    if improve(&mesh, most, 0, |_| true).bad_before > 0 {
        return Err("The cells between these pipes would be too bent, most often as a narrow branch leans far: try another \
                    --size, or use another type of mesh"
            .into());
    }
    // A coarse outline lies inside the round one
    let few = branches.iter().zip(&groups_of).map(|(b, g)| 2 * (b.ny + nx_of[*g])).fold(around, usize::min) as f64;
    let lost = 1.0 - (TAU / few).sin() / (TAU / few);
    let (made, own) = (mesh.geometry().cell_volume.iter().sum::<f64>(), s.volume());
    if (made / own - 1.0).abs() > 0.02 + lost {
        return Err(format!("The pipes hold {made:.4e}, but the body {own:.4e}: there is more to it than round pipes"));
    }
    let many = branches.len();
    let kind = format!("A round pipe with {many} {}, square cores in a ring", if many == 1 { "branch" } else { "branches" });
    Ok((mesh, kind))
}
