//! Structured hexahedra without cutting a body up by hand.
//!
//! Two kinds of body are taken, and which one it is, is found from the surface:
//!
//! - every face square to three directions, as in ducts, enclosures and heat sinks. The planes of the faces cut space
//!   into blocks, and those inside the body are filled with graded cells. The body's shape is met exactly;
//! - one outline carried all the way through (see `sweep`), where the outline is a shape with four corners, whose
//!   opposite sides are joined (Gordon and Hall, International Journal for Numerical Methods in Engineering 7, 1973), a
//!   round one, which gets a square core with a ring round it, or the ring between two outlines.
//!
//! Cells grow away from walls by a ratio until they have the size asked for.

use crate::mesh::*;
use crate::surface::*;
use crate::sweep;
use crate::vec3::*;
use std::collections::{BTreeMap, HashMap};

type P2 = [f64; 2];

pub struct Want {
    pub size: f64,
    /// Height of the first cell at a wall; 0 is no smaller cells there.
    pub first: f64,
    pub ratio: f64,
    /// Longest cell along a swept body; 0 is `size`.
    pub along: f64,
    pub walls: Vec<String>,
    /// The most cells to make.
    pub most: usize,
}

/// Bodies inside the first that become cell zones, by name.
pub type Zones = Vec<(String, Surface)>;

pub fn build(s: &Surface, zones: &Zones, want: &Want) -> Result<(Mesh, String)> {
    if want.size <= 0.0 {
        return Err("--size has to be above zero".into());
    }
    if want.first > 0.0 && want.ratio < 1.0 {
        return Err("--ratio has to be one or more".into());
    }
    let all: Vec<&Surface> = std::iter::once(s).chain(zones.iter().map(|z| &z.1)).collect();
    if let Some(axes) = square(&all) {
        return from_planes(s, zones, want, axes);
    }
    if !zones.is_empty() {
        return Err("Zones need every face of all the bodies square to the same three directions".into());
    }
    let w = sweep::find(s, None, false).map_err(|_| NOT_TAKEN.to_string())?;
    let outline = Outline::of(s, &w, want)?;
    let (plane, kind) = outline.fill(want)?;
    let wall_at = |h: f64| {
        let end = |t: &usize| (dot(mean(s.corners(*t)), w.direction) - h).abs() < 1e-6 * (w.to - w.from);
        (0..s.triangles.len()).filter(end).any(|t| dot(unit(s.area(t)), w.direction).abs() > 0.5 && is_wall(s, t, want))
    };
    let along = Want { size: if want.along > 0.0 { want.along } else { want.size }, walls: vec![], ..*want };
    let at = spacing(w.to - w.from, wall_at(w.from), wall_at(w.to), &along);
    if plane.quads.len().saturating_mul(at.len() - 1) > want.most {
        return Err(too_many(plane.quads.len() * (at.len() - 1), want));
    }
    let mesh = carried(&plane, s, &w, &at)?;
    Ok((mesh, format!("{kind}, carried along {:.6} in {} layers", w.to - w.from, at.len() - 1)))
}

const NOT_TAKEN: &str = "This body is no single block: its faces are not all square to three directions, and it has no \
                         outline that runs through it unchanged. Cut it into such pieces, or use another type of mesh";

fn too_many(n: usize, want: &Want) -> String {
    format!("This would be {n} cells, over the limit of {}. Use a larger size", want.most)
}

fn is_wall(s: &Surface, t: usize, want: &Want) -> bool {
    want.walls.iter().any(|w| *w == s.names[s.solid[t] as usize])
}

/// Where the cells end along a length: small at the ends that are walls, growing to the size asked for.
pub fn spacing(length: f64, low: bool, high: bool, want: &Want) -> Vec<f64> {
    let ends = low as usize + high as usize;
    let mut heights: Vec<f64> = vec![];
    if want.first > 0.0 && ends > 0 {
        let room = length / ends as f64;
        let (mut h, mut sum) = (want.first, 0.0);
        while h < want.size && sum + h < room * 0.999 && heights.len() < 10_000 {
            heights.push(h);
            sum += h;
            h *= want.ratio;
            if want.ratio == 1.0 && heights.len() as f64 * want.first > 0.5 * room {
                break;
            }
        }
        // A last one that leaves less than itself in the middle would be next to a sliver
        let left = length - ends as f64 * sum;
        if left < 0.6 * heights.last().copied().unwrap_or(0.0) && heights.len() > 1 {
            heights.pop();
        }
    }
    let used: f64 = ends as f64 * heights.iter().sum::<f64>();
    let grown = heights.last().map_or(want.size, |h| (h * want.ratio).min(want.size));
    let n = ((length - used) / grown - 1e-6).ceil().max(1.0) as usize;
    let middle = (length - used) / n as f64;
    let mut cells: Vec<f64> = vec![];
    if low {
        cells.extend(&heights);
    }
    cells.extend(std::iter::repeat(middle).take(n));
    if high {
        cells.extend(heights.iter().rev());
    }
    let mut at = vec![0.0];
    for c in cells {
        at.push(at[at.len() - 1] + c);
    }
    let last = at.len() - 1;
    at[last] = length;
    at
}

// ---------------------------------------------------------------------------------------------- faces square to three ways

/// The three directions every face is square to one of, if there are such.
fn square(all: &[&Surface]) -> Option<[V3; 3]> {
    let mut ways: Vec<V3> = vec![];
    for s in all {
        for t in 0..s.triangles.len() {
            let a = s.area(t);
            if norm(a) < 1e-30 {
                continue;
            }
            let n = unit(a);
            if ways.iter().any(|w| dot(*w, n).abs() > 1.0 - 1e-6) {
                continue;
            }
            if ways.len() == 3 || ways.iter().any(|w| dot(*w, n).abs() > 1e-4) {
                return None;
            }
            ways.push(n);
        }
    }
    let [a, b, _] = ways[..] else { return None };
    // Exactly square, right-handed, and as near x, y, z as it can be, so that a body on the axes stays on them
    let c = unit(cross(a, b));
    let b = cross(c, a);
    let mut left = vec![a, b, c];
    let mut out = [[0.0; 3]; 3];
    for (k, o) in out.iter_mut().enumerate() {
        let best = (0..left.len()).max_by(|i, j| left[*i][k].abs().total_cmp(&left[*j][k].abs())).unwrap();
        let v = left.remove(best);
        *o = if v[k] < 0.0 { mul(v, -1.0) } else { v };
    }
    if dot(cross(out[0], out[1]), out[2]) < 0.0 {
        out[2] = mul(out[2], -1.0);
    }
    Some(out)
}

fn from_planes(s: &Surface, zones: &Zones, want: &Want, axes: [V3; 3]) -> Result<(Mesh, String)> {
    let (low, high) = bounds(s.points.iter().map(|p| axes.map(|a| dot(a, *p))));
    let near = 1e-6 * dist(low, high);
    // The planes along each direction, and whether a wall lies on them
    let mut planes: [Vec<(f64, bool)>; 3] = Default::default();
    for (body, own) in std::iter::once(s).chain(zones.iter().map(|z| &z.1)).zip(std::iter::once(true).chain(std::iter::repeat(false))) {
        for t in 0..body.triangles.len() {
            let a = body.area(t);
            if norm(a) < 1e-30 {
                continue;
            }
            let k = (0..3).max_by(|i, j| dot(axes[*i], a).abs().total_cmp(&dot(axes[*j], a).abs())).unwrap();
            let h = dot(axes[k], body.corners(t)[0]);
            if h < low[k] - near || h > high[k] + near {
                continue; // a zone may reach out of the body
            }
            let wall = own && is_wall(body, t, want);
            match planes[k].iter_mut().find(|p| (p.0 - h).abs() < near) {
                Some(p) => p.1 |= wall,
                None => planes[k].push((h, wall)),
            }
        }
    }
    let mut lines: [Vec<f64>; 3] = Default::default();
    // For each cell along a direction, the block it is in
    let mut block: [Vec<usize>; 3] = Default::default();
    for k in 0..3 {
        planes[k].sort_by(|a, b| a.0.total_cmp(&b.0));
        lines[k].push(planes[k][0].0);
        for (b, w) in planes[k].windows(2).enumerate() {
            let at = spacing(w[1].0 - w[0].0, w[0].1, w[1].1, want);
            lines[k].extend(at[1..].iter().map(|x| w[0].0 + x));
            let last = lines[k].len() - 1;
            lines[k][last] = w[1].0;
            block[k].extend(std::iter::repeat(b).take(at.len() - 1));
        }
    }
    let n = [0, 1, 2].map(|k| lines[k].len() - 1);
    let nb = [0, 1, 2].map(|k| planes[k].len() - 1);
    // Which blocks are in the body, and in which zone
    let tree = Tree::new(s);
    let insides: Vec<Tree> = zones.iter().map(|z| Tree::new(&z.1)).collect();
    let mut held: Vec<Option<usize>> = vec![None; nb[0] * nb[1] * nb[2]];
    let in_block = |i: usize, j: usize, k: usize| i + nb[0] * (j + nb[1] * k);
    let out = |p: V3| add(add(mul(axes[0], p[0]), mul(axes[1], p[1])), mul(axes[2], p[2]));
    for k in 0..nb[2] {
        for j in 0..nb[1] {
            for i in 0..nb[0] {
                let mid = |d: usize, b: usize| 0.5 * (planes[d][b].0 + planes[d][b + 1].0);
                let c = out([mid(0, i), mid(1, j), mid(2, k)]);
                if tree.winding(c).abs() > 0.5 {
                    let zone = insides.iter().rposition(|t| t.winding(c).abs() > 0.5);
                    held[in_block(i, j, k)] = Some(zone.map_or(0, |z| z + 1));
                }
            }
        }
    }
    let cells = |i: usize, j: usize, k: usize| i + n[0] * (j + n[1] * k);
    let mut size_of = [vec![0usize; nb[0]], vec![0; nb[1]], vec![0; nb[2]]];
    for k in 0..3 {
        for b in &block[k] {
            size_of[k][*b] += 1;
        }
    }
    let mut total = 0usize;
    for k in 0..nb[2] {
        for j in 0..nb[1] {
            for i in 0..nb[0] {
                if held[in_block(i, j, k)].is_some() {
                    total += size_of[0][i] * size_of[1][j] * size_of[2][k];
                }
            }
        }
    }
    if total == 0 {
        return Err("No block lies inside the surface. Is it closed?".into());
    }
    if total > want.most {
        return Err(too_many(total, want));
    }
    let mut number = vec![u32::MAX; n[0] * n[1] * n[2]];
    let mut zone_of: Vec<usize> = Vec::with_capacity(total);
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                if let Some(z) = held[in_block(block[0][i], block[1][j], block[2][k])] {
                    number[cells(i, j, k)] = zone_of.len() as u32;
                    zone_of.push(z);
                }
            }
        }
    }
    let mut mesh = Mesh { faces: Faces::new(), ..Default::default() };
    let mut corner = vec![u32::MAX; (n[0] + 1) * (n[1] + 1) * (n[2] + 1)];
    let mut points: Vec<V3> = vec![];
    let mut point = |c: [usize; 3]| {
        let at = c[0] + (n[0] + 1) * (c[1] + (n[1] + 1) * c[2]);
        if corner[at] == u32::MAX {
            corner[at] = points.len() as u32;
            points.push(out([lines[0][c[0]], lines[1][c[1]], lines[2][c[2]]]));
        }
        corner[at]
    };
    // The face of a cell on one side of one direction, pointing out of it
    let mut face = |c: [usize; 3], d: usize, up: bool| -> [u32; 4] {
        let (u, v) = ((d + 1) % 3, (d + 2) % 3);
        let mut at = c;
        at[d] += up as usize;
        let mut turn = [[0, 0], [1, 0], [1, 1], [0, 1]];
        if !up {
            turn.reverse();
        }
        turn.map(|t| {
            let mut q = at;
            q[u] += t[0];
            q[v] += t[1];
            point(q)
        })
    };
    let mut outer: Vec<(u32, [u32; 4], V3)> = vec![];
    let mut borders: Vec<Vec<(u32, bool)>> = vec![vec![]; zones.len() + 1];
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                let me = number[cells(i, j, k)];
                if me == u32::MAX {
                    continue;
                }
                let c = [i, j, k];
                for d in 0..3 {
                    for up in [true, false] {
                        let mut o = c;
                        let there = if up { c[d] + 1 < n[d] } else { c[d] > 0 };
                        if there {
                            o[d] = if up { c[d] + 1 } else { c[d] - 1 };
                        }
                        let next = if there { number[cells(o[0], o[1], o[2])] } else { u32::MAX };
                        if next != u32::MAX {
                            if up {
                                let (a, b) = (zone_of[me as usize], zone_of[next as usize]);
                                if a != b {
                                    // A zone's faces point out of it
                                    let f = mesh.faces.len() as u32;
                                    borders[a].push((f, false));
                                    borders[b].push((f, true));
                                }
                                mesh.faces.push(&face(c, d, true));
                                mesh.owner.push(me);
                                mesh.neighbour.push(next);
                            }
                            continue;
                        }
                        let n = mul(axes[d], if up { 1.0 } else { -1.0 });
                        outer.push((me, face(c, d, up), n));
                    }
                }
            }
        }
    }
    mesh.points = points;
    on_patches(&mut mesh, s, &tree, outer);
    for (z, (name, _)) in zones.iter().enumerate() {
        let list: Vec<u32> = (0..zone_of.len() as u32).filter(|c| zone_of[*c as usize] == z + 1).collect();
        if list.is_empty() {
            return Err(format!("The zone {name} does not lie inside the body"));
        }
        mesh.cell_zones.insert(name.clone(), list);
        mesh.face_zones.insert(name.clone(), std::mem::take(&mut borders[z + 1]));
    }
    let blocks = held.iter().filter(|h| h.is_some()).count();
    Ok((mesh, format!("{blocks} blocks between {} x {} x {} planes", planes[0].len(), planes[1].len(), planes[2].len())))
}

/// Put the outer faces on the patches of the surface: the nearest triangle that faces the same way.
fn on_patches(mesh: &mut Mesh, s: &Surface, tree: &Tree, outer: Vec<(u32, [u32; 4], V3)>) {
    let mut by_patch: Vec<Vec<(u32, [u32; 4])>> = vec![vec![]; s.names.len()];
    let (low, high) = bounds(s.points.iter().copied());
    let reach = 1e-6 * dist(low, high);
    for (c, f, n) in outer {
        let middle = mean(f.map(|p| mesh.points[p as usize]));
        let facing = |t: &u32| dot(unit(s.area(*t as usize)), n) > 0.7;
        // Exactly on a flat face there may be one behind it, facing the other way, as at a thin wall
        let near = tree.in_box(sub(middle, [reach; 3]), add(middle, [reach; 3]));
        let on = near.iter().copied().filter(facing).min_by(|a, b| {
            let away = |t: u32| dist(middle, crate::improve::nearest_on(&s.corners(t as usize), middle));
            away(*a).total_cmp(&away(*b))
        });
        let t = on.filter(|t| dist(middle, crate::improve::nearest_on(&s.corners(*t as usize), middle)) <= reach);
        let t = t.or_else(|| tree.nearest(middle, f64::MAX).map(|x| x.0)).expect("a surface with triangles");
        by_patch[s.solid[t as usize] as usize].push((c, f));
    }
    for (name, list) in s.names.iter().zip(by_patch) {
        let start = mesh.faces.len();
        for (c, f) in &list {
            mesh.faces.push(f);
            mesh.owner.push(*c);
        }
        mesh.patches.push(Patch { name: name.clone(), kind: "patch".into(), extra: vec![], start, size: list.len() });
    }
}

// ---------------------------------------------------------------------------------------------- one outline all the way

/// A closed line in the plane.
struct Line {
    points: Vec<P2>,
    /// Length from the first point to each, and all the way round.
    at: Vec<f64>,
    wall: Vec<bool>,
    corners: Vec<usize>,
}

fn away(a: P2, b: P2) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn between(a: P2, b: P2, t: f64) -> P2 {
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]
}

/// Degrees a line turns by at a corner.
const CORNER: f64 = 35.0;

impl Line {
    fn new(points: Vec<P2>, wall: Vec<bool>) -> Line {
        let n = points.len();
        let mut at = vec![0.0];
        for i in 0..n {
            at.push(at[i] + away(points[i], points[(i + 1) % n]));
        }
        let way = |i: usize| {
            let (a, b) = (points[i % n], points[(i + 1) % n]);
            (b[1] - a[1]).atan2(b[0] - a[0])
        };
        let corners = (0..n)
            .filter(|i| {
                let mut d = (way(*i) - way(i + n - 1)).to_degrees();
                d -= 360.0 * (d / 360.0).round();
                d.abs() > CORNER
            })
            .collect();
        Line { points, at, wall, corners }
    }
    fn length(&self) -> f64 {
        self.at[self.points.len()]
    }
    /// The point a length along the line from its first point.
    fn point(&self, s: f64) -> P2 {
        let n = self.points.len();
        let s = s.rem_euclid(self.length());
        let i = self.at.partition_point(|a| *a <= s).clamp(1, n) - 1;
        let t = (s - self.at[i]) / (self.at[i + 1] - self.at[i]).max(1e-300);
        between(self.points[i], self.points[(i + 1) % n], t.clamp(0.0, 1.0))
    }
    fn middle(&self) -> P2 {
        let n = self.points.len();
        let (mut c, mut area) = ([0.0; 2], 0.0);
        for i in 0..n {
            let (a, b) = (self.points[i], self.points[(i + 1) % n]);
            let w = a[0] * b[1] - a[1] * b[0];
            c = [c[0] + (a[0] + b[0]) * w, c[1] + (a[1] + b[1]) * w];
            area += 3.0 * w;
        }
        [c[0] / area, c[1] / area]
    }
    fn area(&self) -> f64 {
        let n = self.points.len();
        (0..n).map(|i| (self.points[i], self.points[(i + 1) % n])).map(|(a, b)| 0.5 * (a[0] * b[1] - a[1] * b[0])).sum()
    }
    /// The length at which the line passes a direction seen from a point.
    fn towards(&self, c: P2, angle: f64) -> f64 {
        let n = self.points.len();
        let off = |p: P2| {
            let d = (p[1] - c[1]).atan2(p[0] - c[0]) - angle;
            d - std::f64::consts::TAU * (d / std::f64::consts::TAU).round()
        };
        for i in 0..n {
            let (a, b) = (off(self.points[i]), off(self.points[(i + 1) % n]));
            if (a <= 0.0) != (b <= 0.0) && (a - b).abs() < std::f64::consts::PI {
                return self.at[i] + (self.at[i + 1] - self.at[i]) * (a / (a - b));
            }
        }
        0.0
    }
    fn any_wall(&self) -> bool {
        self.wall.iter().any(|w| *w)
    }
}

/// Four-sided cells in the plane, all counter-clockwise.
#[derive(Default)]
struct Plane {
    points: Vec<P2>,
    quads: Vec<[u32; 4]>,
}

struct Outline {
    /// The outer line first.
    lines: Vec<Line>,
}

/// The core of a round outline: its share of the width, and how far its sides are bulged from straight to round. A third
/// brings three cells together at the core's corners with nearly equal angles: 20 degrees off square at worst in a pipe,
/// against 30 with a half (measured).
const CORE: f64 = 0.5;
const BULGE: f64 = 0.33;

impl Outline {
    fn of(s: &Surface, w: &sweep::Sweep, want: &Want) -> Result<Outline> {
        let r = sweep::ribbon(s, w, 1.0)?;
        let mut next: BTreeMap<u32, (u32, u32)> = BTreeMap::new();
        for i in (0..r.triangles.len()).step_by(2) {
            let [a, b, _] = r.triangles[i];
            if next.insert(a, (b, r.solid[i])).is_some() {
                return Err("The outline of this body touches itself, so it is no single block".into());
            }
        }
        let mut lines = vec![];
        while let Some(first) = next.keys().next().copied() {
            let (mut at, mut points, mut wall) = (first, vec![], vec![]);
            while let Some((to, patch)) = next.remove(&at) {
                let p = r.points[at as usize];
                points.push([p[0], p[1]]);
                wall.push(want.walls.contains(&r.names[patch as usize]));
                at = to;
            }
            if at != first || points.len() < 3 {
                return Err("The outline of this body is not closed".into());
            }
            let mut line = Line::new(points, wall);
            if line.area() < 0.0 {
                // Every line runs counter-clockwise here, a hole's too
                line.points.reverse();
                line.wall.reverse();
                line.wall.rotate_left(1);
                line = Line::new(line.points, line.wall);
            }
            lines.push(line);
        }
        lines.sort_by(|a, b| b.area().total_cmp(&a.area()));
        Ok(Outline { lines })
    }

    fn fill(&self, want: &Want) -> Result<(Plane, String)> {
        match &self.lines[..] {
            [one] if one.corners.len() == 4 => Ok((mapped(one, want), "A four-sided outline, mapped".into())),
            [one] if one.corners.is_empty() => Ok((round(one, want), "A round outline, a square core in a ring".into())),
            [out, hole] => Ok((ring(out, hole, want)?, "The ring between two outlines".into())),
            [one] => Err(format!(
                "The outline has {} corners. One block takes an outline with four or none, or a ring; the swept type \
                 takes any",
                one.corners.len()
            )),
            more => Err(format!("The outline has {} holes, and a ring takes one; the swept type takes any", more.len() - 1)),
        }
    }
}

/// A grid from its four sides, each a list of points; the first two run along u, the others along v.
fn joined(low: &[P2], high: &[P2], left: &[P2], right: &[P2], tu: &[f64], tv: &[f64]) -> Vec<P2> {
    let (n, m) = (low.len() - 1, left.len() - 1);
    let mut out = vec![];
    for j in 0..=m {
        for i in 0..=n {
            let (u, v) = (tu[i], tv[j]);
            out.push([0, 1].map(|k| {
                (1.0 - v) * low[i][k] + v * high[i][k] + (1.0 - u) * left[j][k] + u * right[j][k]
                    - (1.0 - u) * (1.0 - v) * low[0][k]
                    - u * (1.0 - v) * low[n][k]
                    - (1.0 - u) * v * high[0][k]
                    - u * v * high[n][k]
            }));
        }
    }
    out
}

fn shares(at: &[f64]) -> Vec<f64> {
    at.iter().map(|x| x / at[at.len() - 1]).collect()
}

fn mapped(line: &Line, want: &Want) -> Plane {
    let n = line.points.len();
    let from: Vec<f64> = line.corners.iter().map(|c| line.at[*c]).collect();
    let length: Vec<f64> = (0..4).map(|k| (from[(k + 1) % 4] - from[k]).rem_euclid(line.length())).collect();
    let wall: Vec<bool> = (0..4)
        .map(|k| {
            let (a, b) = (line.corners[k], line.corners[(k + 1) % 4]);
            (0..(b + n - a) % n).any(|i| line.wall[(a + i) % n])
        })
        .collect();
    let tu = shares(&spacing(0.5 * (length[0] + length[2]), wall[3], wall[1], want));
    let tv = shares(&spacing(0.5 * (length[1] + length[3]), wall[0], wall[2], want));
    let on = |k: usize, t: f64| line.point(from[k] + length[k] * t);
    let low: Vec<P2> = tu.iter().map(|t| on(0, *t)).collect();
    let right: Vec<P2> = tv.iter().map(|t| on(1, *t)).collect();
    let high: Vec<P2> = tu.iter().map(|t| on(2, 1.0 - t)).collect();
    let left: Vec<P2> = tv.iter().map(|t| on(3, 1.0 - t)).collect();
    let mut plane = Plane { points: joined(&low, &high, &left, &right, &tu, &tv), quads: vec![] };
    let (n, m) = (tu.len() as u32 - 1, tv.len() as u32 - 1);
    for j in 0..m {
        for i in 0..n {
            let p = i + j * (n + 1);
            plane.quads.push([p, p + 1, p + n + 2, p + n + 1]);
        }
    }
    plane
}

fn round(line: &Line, want: &Want) -> Plane {
    let quarter = std::f64::consts::FRAC_PI_2;
    let c = line.middle();
    let n = ((line.length() / 4.0 / want.size - 1e-6).ceil() as usize).max(2);
    // Each quarter by itself, so that the core's corners lie on the diagonals of an oval too
    let from: Vec<f64> = (0..4).map(|k| line.towards(c, -1.5 * quarter + k as f64 * quarter)).collect();
    let rim: Vec<P2> = (0..4 * n)
        .map(|i| {
            let (k, t) = (i / n, (i % n) as f64 / n as f64);
            line.point(from[k] + (from[(k + 1) % 4] - from[k]).rem_euclid(line.length()) * t)
        })
        .collect();
    let core: Vec<P2> = (0..4 * n)
        .map(|i| {
            let t = (i % n) as f64 / n as f64;
            let chord = between(rim[i / n * n], rim[(i / n + 1) % 4 * n], t);
            between(c, between(chord, rim[i], BULGE), CORE)
        })
        .collect();
    let even: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
    let low: Vec<P2> = (0..=n).map(|i| core[i]).collect();
    let right: Vec<P2> = (0..=n).map(|j| core[n + j]).collect();
    let high: Vec<P2> = (0..=n).map(|i| core[3 * n - i]).collect();
    let left: Vec<P2> = (0..=n).map(|j| core[(4 * n - j) % (4 * n)]).collect();
    let mut plane = Plane { points: joined(&low, &high, &left, &right, &even, &even), quads: vec![] };
    let grid = |i: usize, j: usize| (i + j * (n + 1)) as u32;
    for j in 0..n {
        for i in 0..n {
            plane.quads.push([grid(i, j), grid(i + 1, j), grid(i + 1, j + 1), grid(i, j + 1)]);
        }
    }
    let foot: Vec<u32> = (0..4 * n)
        .map(|k| match (k / n, k % n) {
            (0, i) => grid(i, 0),
            (1, j) => grid(n, j),
            (2, i) => grid(n - i, n),
            (_, j) => grid(0, n - j),
        })
        .collect();
    let width = (0..4 * n).map(|k| away(core[k], rim[k])).sum::<f64>() / (4 * n) as f64;
    let at = spacing(width, false, line.any_wall(), want);
    fan(&mut plane, foot, &rim, &at);
    plane
}

/// Cells from a closed row of points of the plane out to as many others. `at` is where they end over the mean width; where
/// it is wider or narrower the difference is taken up in the middle, so cells at the two ends keep their heights.
fn fan(plane: &mut Plane, foot: Vec<u32>, rim: &[P2], at: &[f64]) {
    let from: Vec<P2> = foot.iter().map(|p| plane.points[*p as usize]).collect();
    let (n, mean) = (rim.len(), at[at.len() - 1]);
    let mut below = foot;
    for d in &at[1..] {
        let s = d / mean;
        let first = plane.points.len() as u32;
        plane.points.extend((0..n).map(|k| {
            let wide = away(from[k], rim[k]);
            // Not where it is so narrow that the cells of the middle would be used up
            let t = if wide > 0.5 * mean { (d + (wide - mean) * s * s * (3.0 - 2.0 * s)) / wide } else { s };
            between(from[k], rim[k], t)
        }));
        let above: Vec<u32> = (0..n as u32).map(|k| first + k).collect();
        for k in 0..n {
            let l = (k + 1) % n;
            plane.quads.push([below[k], above[k], above[l], below[l]]);
        }
        below = above;
    }
}

fn ring(out: &Line, hole: &Line, want: &Want) -> Result<Plane> {
    let c = hole.middle();
    let angle = |p: P2| (p[1] - c[1]).atan2(p[0] - c[0]);
    // Places on both lines that belong together: corners, or the four quarters
    let ends: Vec<(f64, f64)> = match (out.corners.len(), hole.corners.len()) {
        (0, 0) => (0..4)
            .map(|k| k as f64 * std::f64::consts::FRAC_PI_2)
            .map(|a| (out.towards(c, a), hole.towards(c, a)))
            .collect(),
        (_, 0) => out.corners.iter().map(|i| (out.at[*i], hole.towards(c, angle(out.points[*i])))).collect(),
        (0, _) => hole.corners.iter().map(|i| (out.towards(c, angle(hole.points[*i])), hole.at[*i])).collect(),
        (a, b) if a == b => {
            let first = angle(out.points[out.corners[0]]);
            let off = |i: &usize| {
                let d = angle(hole.points[*i]) - first;
                (d - std::f64::consts::TAU * (d / std::f64::consts::TAU).round()).abs()
            };
            let k = (0..b).min_by(|i, j| off(&hole.corners[*i]).total_cmp(&off(&hole.corners[*j]))).unwrap();
            (0..a).map(|i| (out.at[out.corners[i]], hole.at[hole.corners[(i + k) % b]])).collect()
        }
        (a, b) => {
            return Err(format!(
                "The outer line has {a} corners and the hole {b}. A ring takes the same number in both, or none in one; \
                 the swept type takes any"
            ))
        }
    };
    let (mut rim, mut foot): (Vec<P2>, Vec<P2>) = (vec![], vec![]);
    for (i, a) in ends.iter().enumerate() {
        let b = ends[(i + 1) % ends.len()];
        let round = |from: f64, to: f64, all: f64| {
            let d = (to - from).rem_euclid(all);
            if ends.len() == 1 { all } else { d }
        };
        let (o, h) = (round(a.0, b.0, out.length()), round(a.1, b.1, hole.length()));
        let n = ((o.max(h) / want.size - 1e-6).ceil() as usize).max(if ends.len() < 3 { 3 } else { 1 });
        for k in 0..n {
            let t = k as f64 / n as f64;
            rim.push(out.point(a.0 + o * t));
            foot.push(hole.point(a.1 + h * t));
        }
    }
    let width = rim.iter().zip(&foot).map(|(a, b)| away(*a, *b)).sum::<f64>() / rim.len() as f64;
    let at = spacing(width, hole.any_wall(), out.any_wall(), want);
    let numbers = (0..foot.len() as u32).collect();
    let mut plane = Plane { points: foot, quads: vec![] };
    fan(&mut plane, numbers, &rim, &at);
    Ok(plane)
}

/// The cells of the plane carried through the body.
fn carried(plane: &Plane, s: &Surface, w: &sweep::Sweep, at: &[f64]) -> Result<Mesh> {
    let (axis, angle) = sweep::upright(w.direction);
    let (np, nq, layers) = (plane.points.len() as u32, plane.quads.len() as u32, at.len() as u32 - 1);
    let mut mesh = Mesh { faces: Faces::new(), ..Default::default() };
    for h in at {
        mesh.points.extend(plane.points.iter().map(|p| turn([p[0], p[1], w.from + h], axis, -angle)));
    }
    let mut beside: HashMap<(u32, u32), u32> = HashMap::new();
    for (q, c) in plane.quads.iter().enumerate() {
        for k in 0..4 {
            beside.insert((c[k], c[(k + 1) % 4]), q as u32);
        }
    }
    let mut outer: Vec<(u32, [u32; 4], V3)> = vec![];
    let mut keep = |mesh: &Mesh, c: u32, f: [u32; 4]| {
        let n = unit(face_geometry(&mesh.points, &f).1);
        outer.push((c, f, n));
    };
    for l in 0..layers {
        for (q, c) in plane.quads.iter().enumerate() {
            let me = q as u32 + nq * l;
            let low = c.map(|p| p + np * l);
            let high = c.map(|p| p + np * (l + 1));
            let mut next: Vec<(u32, [u32; 4])> = vec![];
            for k in 0..4 {
                let m = (k + 1) % 4;
                let f = [low[k], low[m], high[m], high[k]];
                match beside.get(&(c[m], c[k])) {
                    Some(o) if *o > q as u32 => next.push((o + nq * l, f)),
                    Some(_) => {}
                    None => keep(&mesh, me, f),
                }
            }
            if l + 1 < layers {
                next.push((me + nq, high));
            } else {
                keep(&mesh, me, high);
            }
            if l == 0 {
                keep(&mesh, me, [low[3], low[2], low[1], low[0]]);
            }
            next.sort_unstable_by_key(|x| x.0);
            for (o, f) in next {
                mesh.faces.push(&f);
                mesh.owner.push(me);
                mesh.neighbour.push(o);
            }
        }
    }
    let tree = Tree::new(s);
    on_patches(&mut mesh, s, &tree, outer);
    let least = mesh.geometry().cell_volume.into_iter().fold(f64::MAX, f64::min);
    if least <= 0.0 {
        return Err("The outline is too bent for one block: some cells would be turned inside out. Use the swept type".into());
    }
    Ok(mesh)
}
