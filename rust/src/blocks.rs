//! Structured hexahedra without cutting a body up by hand.
//!
//! Four kinds of body are taken, and which one it is, is found from the surface:
//!
//! - every face square to three directions, as in ducts, enclosures and heat sinks. The planes of the faces cut space
//!   into blocks, and those inside the body are filled with graded cells. The body's shape is met exactly;
//! - one outline carried all the way through (see `sweep`), where the outline is a shape with four corners, whose
//!   opposite sides are joined (Gordon and Hall, International Journal for Numerical Methods in Engineering 7, 1973), a
//!   round one, which gets a square core with a ring round it, or the ring between two outlines;
//! - several outlines along one axis, each inside the next, as in stepped shafts, flanges and orifices: the rings between
//!   them are filled wherever the body has them;
//! - round pipes that meet (see `tees`).
//!
//! Cells grow away from walls by a ratio until they have the size asked for.

use crate::mesh::*;
use crate::surface::*;
use crate::sweep;
use crate::tees;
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
    let w = match sweep::find(s, None, false) {
        Ok(w) if zones.is_empty() => w,
        _ => {
            return match tees::build(s, want).filter(|_| zones.is_empty()) {
                Some(made) => made,
                None => stepped(s, zones, want),
            }
        }
    };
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
    let mesh = carried(&plane, s, &w, &at, &|_, _| true)?;
    Ok((mesh, format!("{kind}, carried along {:.6} in {} layers", w.to - w.from, at.len() - 1)))
}

const NOT_TAKEN: &str = "This body is no single block: its faces are not all square to three directions, and it has no \
                         outline that runs through it unchanged, or several inside one another. Cut it into such pieces, or use another type of mesh";

pub fn too_many(n: usize, want: &Want) -> String {
    format!("This would be {n} cells, over the limit of {}. Use a larger size", want.most)
}

pub fn is_wall(s: &Surface, t: usize, want: &Want) -> bool {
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
pub fn on_patches(mesh: &mut Mesh, s: &Surface, tree: &Tree, outer: Vec<(u32, [u32; 4], V3)>) {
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
pub const CORE: f64 = 0.5;
pub const BULGE: f64 = 0.33;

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
            [one] if one.corners.is_empty() => Ok((round(one, one.length(), want), "A round outline, a square core in a ring".into())),
            [out, hole] => Ok((ring(out, hole, out.length(), want)?, "The ring between two outlines".into())),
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

/// `length` is that of the line the cells round it are counted on: its own, or a longer one further out.
fn round(line: &Line, length: f64, want: &Want) -> Plane {
    let quarter = std::f64::consts::FRAC_PI_2;
    let c = line.middle();
    let n = ((length / 4.0 / want.size - 1e-6).ceil() as usize).max(2);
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

fn ring(out: &Line, hole: &Line, length: f64, want: &Want) -> Result<Plane> {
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
        let n = ((o.max(h) * (length / out.length()).max(1.0) / want.size - 1e-6).ceil() as usize).max(if ends.len() < 3 { 3 } else { 1 });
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

/// The cells of the plane carried through the body: of every layer those that `has` says it has.
fn carried(plane: &Plane, s: &Surface, w: &sweep::Sweep, at: &[f64], has: &dyn Fn(usize, usize) -> bool) -> Result<Mesh> {
    let (axis, angle) = sweep::upright(w.direction);
    let (np, nq, layers) = (plane.points.len(), plane.quads.len(), at.len() - 1);
    let none = u32::MAX;
    let mut cell = vec![none; nq * layers];
    let mut point = vec![none; np * at.len()];
    let mut cells = 0;
    for l in 0..layers {
        for (q, c) in plane.quads.iter().enumerate() {
            if has(l, q) {
                cell[q + nq * l] = cells;
                cells += 1;
                for p in c {
                    point[*p as usize + np * l] = 0;
                    point[*p as usize + np * (l + 1)] = 0;
                }
            }
        }
    }
    let mut mesh = Mesh { faces: Faces::new(), ..Default::default() };
    for (l, h) in at.iter().enumerate() {
        for (k, p) in plane.points.iter().enumerate() {
            if point[k + np * l] != none {
                point[k + np * l] = mesh.points.len() as u32;
                mesh.points.push(turn([p[0], p[1], w.from + h], axis, -angle));
            }
        }
    }
    let mut beside: HashMap<(u32, u32), usize> = HashMap::new();
    for (q, c) in plane.quads.iter().enumerate() {
        for k in 0..4 {
            beside.insert((c[k], c[(k + 1) % 4]), q);
        }
    }
    let mut outer: Vec<(u32, [u32; 4], V3)> = vec![];
    let mut keep = |mesh: &Mesh, c: u32, f: [u32; 4]| {
        let n = unit(face_geometry(&mesh.points, &f).1);
        outer.push((c, f, n));
    };
    for l in 0..layers {
        for (q, c) in plane.quads.iter().enumerate() {
            let me = cell[q + nq * l];
            if me == none {
                continue;
            }
            let low = c.map(|p| point[p as usize + np * l]);
            let high = c.map(|p| point[p as usize + np * (l + 1)]);
            let mut next: Vec<(u32, [u32; 4])> = vec![];
            for k in 0..4 {
                let m = (k + 1) % 4;
                let f = [low[k], low[m], high[m], high[k]];
                match beside.get(&(c[m], c[k])).map_or(none, |o| cell[o + nq * l]) {
                    o if o == none => keep(&mesh, me, f),
                    o if o > me => next.push((o, f)),
                    _ => {}
                }
            }
            match if l + 1 < layers { cell[q + nq * (l + 1)] } else { none } {
                o if o == none => keep(&mesh, me, high),
                o => next.push((o, high)),
            }
            if l == 0 || cell[q + nq * (l - 1)] == none {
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

// ------------------------------------------------------------------------------------------------ outlines in a row

/// Heights at which the body changes along a direction, when all its faces are square to it or along it.
fn levels(s: &Surface, normals: &[V3], d: V3) -> Option<Vec<f64>> {
    let (low, high) = bounds(s.points.iter().copied());
    let near = 1e-6 * dist(low, high);
    let mut found: Vec<f64> = vec![];
    for (t, n) in s.triangles.iter().zip(normals) {
        let c = dot(*n, d).abs();
        if c > 1.0 - 1e-4 {
            let h = dot(s.points[t[0] as usize], d);
            if !found.iter().any(|x| (x - h).abs() < near) {
                found.push(h);
            }
        } else if c > 1e-3 {
            return None;
        }
    }
    found.sort_by(f64::total_cmp);
    Some(found)
}

/// The lines in which a plane across the direction cuts the sides, the longest way round first.
fn section(s: &Surface, normals: &[V3], d: V3, h: f64, want: &Want) -> Result<Vec<Line>> {
    let (axis, angle) = sweep::upright(d);
    let (low, high) = bounds(s.points.iter().copied());
    let near = 1e-7 * dist(low, high);
    let key = |p: P2| p.map(|x| (x / near / 8.0).round() as i64);
    let mut pieces: Vec<(P2, P2, bool)> = vec![];
    for (i, t) in s.triangles.iter().enumerate() {
        let c = t.map(|p| s.points[p as usize]);
        let up = c.map(|p| dot(p, d) - h);
        if normals[i] == [0.0; 3] || up.iter().all(|x| *x > 0.0) || up.iter().all(|x| *x <= 0.0) {
            continue;
        }
        // Where the triangle's edges pass the plane: on the way down first, so the body is on the left
        let (mut from, mut to) = (None, None);
        for k in 0..3 {
            let m = (k + 1) % 3;
            if (up[k] > 0.0) != (up[m] > 0.0) {
                let p = turn(add(c[k], mul(sub(c[m], c[k]), up[k] / (up[k] - up[m]))), axis, angle);
                *(if up[k] > 0.0 { &mut from } else { &mut to }) = Some([p[0], p[1]]);
            }
        }
        if let (Some(a), Some(b)) = (to, from) {
            if away(a, b) > near {
                pieces.push((a, b, want.walls.contains(&s.names[s.solid[i] as usize])));
            }
        }
    }
    // Ends meet to rounding only, so a place is looked for in the cells round its own as well
    let mut starts: HashMap<[i64; 2], Vec<usize>> = HashMap::new();
    for (i, p) in pieces.iter().enumerate() {
        starts.entry(key(p.0)).or_default().push(i);
    }
    let mut used = vec![false; pieces.len()];
    let mut lines = vec![];
    for first in 0..pieces.len() {
        if used[first] {
            continue;
        }
        let (mut at, mut points, mut wall) = (first, vec![], vec![]);
        loop {
            used[at] = true;
            points.push(pieces[at].0);
            wall.push(pieces[at].2);
            let end = pieces[at].1;
            if away(end, pieces[first].0) < 4.0 * near {
                break;
            }
            let k = key(end);
            let round = (-1..=1).flat_map(|x| (-1..=1).map(move |y| [k[0] + x, k[1] + y]));
            let next = round.filter_map(|k| starts.get(&k)).flatten().copied();
            match next.filter(|i| !used[*i] && away(pieces[*i].0, end) < 4.0 * near).min() {
                Some(i) => at = i,
                None => return Err("A section through this body is not closed".into()),
            }
        }
        let mut line = Line::new(points, wall);
        if line.area() < 0.0 {
            line.points.reverse();
            line.wall.reverse();
            line.wall.rotate_left(1);
            line = Line::new(line.points, line.wall);
        }
        lines.push(line);
    }
    lines.sort_by(|a, b| b.area().total_cmp(&a.area()));
    Ok(lines)
}

/// Whether two sections show the same side of the body, however each is divided into points.
fn alike(a: &Line, b: &Line) -> bool {
    let width = a.area().sqrt();
    (a.area() - b.area()).abs() < 2e-3 * a.area() && away(a.middle(), b.middle()) < 2e-3 * width && a.corners.len() == b.corners.len()
}

fn encloses(line: &Line, p: P2) -> bool {
    let n = line.points.len();
    let mut inside = false;
    for i in 0..n {
        let (a, b) = (line.points[i], line.points[(i + 1) % n]);
        if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) {
            inside = !inside;
        }
    }
    inside
}

/// A ring from the points `foot` of the plane out to the next line, as many cells round it as before. The next line's
/// corners, if it has any, get a point each.
fn outwards(plane: &mut Plane, foot: Vec<u32>, inner: &Line, line: &Line, want: &Want) -> Result<Vec<u32>> {
    let c = inner.middle();
    let n = foot.len();
    let mut at: Vec<f64> = foot
        .iter()
        .map(|p| {
            let p = plane.points[*p as usize];
            line.towards(c, (p[1] - c[1]).atan2(p[0] - c[0]))
        })
        .collect();
    if !line.corners.is_empty() {
        let ahead = |a: f64, b: f64| (b - a).rem_euclid(line.length());
        let near = |a: f64, b: f64| ahead(a, b).min(ahead(b, a));
        let mut held: Vec<(usize, f64)> = vec![];
        for k in &line.corners {
            let to = line.at[*k];
            let i = (0..n).min_by(|a, b| near(at[*a], to).total_cmp(&near(at[*b], to))).unwrap();
            held.push((i, to));
        }
        held.sort_by_key(|x| x.0);
        if held.windows(2).any(|w| w[0].0 == w[1].0) {
            return Err("Two corners of one outline are closer together than the cells inside it. Use a smaller size".into());
        }
        let before = at.clone();
        for (k, (i, from)) in held.iter().enumerate() {
            let (j, to) = held[(k + 1) % held.len()];
            let steps = if held.len() == 1 { n } else { (j + n - i) % n };
            let whole = if held.len() == 1 { line.length() } else { ahead(*from, to) };
            // As far apart between two corners as they were before
            let was: Vec<f64> = (0..=steps).map(|m| if m == 0 { 0.0 } else { ahead(before[*i], before[(i + m) % n]) }).collect();
            let end = if held.len() == 1 { line.length() } else { was[steps] };
            for (m, x) in was.iter().enumerate().take(steps) {
                at[(i + m) % n] = from + whole * x / end;
            }
        }
    }
    let rim: Vec<P2> = at.iter().map(|x| line.point(*x)).collect();
    let width = foot.iter().zip(&rim).map(|(p, q)| away(plane.points[*p as usize], *q)).sum::<f64>() / n as f64;
    let at = spacing(width, inner.any_wall(), line.any_wall(), want);
    fan(plane, foot, &rim, &at);
    let last = plane.points.len() as u32;
    Ok((last - n as u32..last).collect())
}

fn stepped(s: &Surface, zones: &Zones, want: &Want) -> Result<(Mesh, String)> {
    let square_to = |s: &Surface| -> Vec<V3> { (0..s.triangles.len()).map(|t| unit(s.area(t))).collect() };
    let normals = square_to(s);
    let of_zones: Vec<Vec<V3>> = zones.iter().map(|z| square_to(&z.1)).collect();
    // The direction with the most area square to it, of those that all faces agree with
    let mut ways: Vec<(f64, V3)> = vec![];
    for (t, n) in normals.iter().enumerate() {
        match ways.iter().position(|w| dot(w.1, *n).abs() > 1.0 - 1e-4) {
            Some(i) => ways[i].0 += norm(s.area(t)),
            None if ways.len() < 500 => ways.push((norm(s.area(t)), *n)),
            None => {}
        }
    }
    ways.sort_by(|a, b| b.0.total_cmp(&a.0));
    // The body's levels and those of its zones between them
    let all_levels = |d: V3| -> Option<Vec<f64>> {
        let mut all = levels(s, &normals, d)?;
        let (from, to) = (*all.first()?, *all.last()?);
        let near = 1e-6 * (to - from);
        for (z, n) in zones.iter().zip(&of_zones) {
            for h in levels(&z.1, n, d)? {
                if h > from && h < to && all.iter().all(|x| (x - h).abs() > near) {
                    all.push(h);
                }
            }
        }
        all.sort_by(f64::total_cmp);
        Some(all)
    };
    let found = ways.iter().find_map(|(_, d)| all_levels(*d).map(|l| (*d, l)));
    let (d, levels) = found.ok_or(NOT_TAKEN)?;
    if levels.len() < 2 || (levels.len() < 3 && zones.is_empty()) {
        return Err(NOT_TAKEN.into());
    }
    // Every slab's lines, each known by its number among the different ones
    let mut lines: Vec<Line> = vec![];
    let mut slabs: Vec<Vec<usize>> = vec![];
    let mut known = |line: Line| match lines.iter().position(|o| alike(o, &line)) {
        Some(i) => {
            let wall = line.any_wall();
            lines[i].wall.iter_mut().for_each(|w| *w |= wall);
            i
        }
        None => {
            lines.push(line);
            lines.len() - 1
        }
    };
    for l in levels.windows(2) {
        let h = 0.5 * (l[0] + l[1]);
        let own: Vec<usize> = section(s, &normals, d, h, want)?.into_iter().map(&mut known).collect();
        let bare = Want { walls: vec![], ..*want };
        for (z, n) in zones.iter().zip(&of_zones) {
            section(&z.1, n, d, h, &bare)?.into_iter().for_each(|line| {
                known(line);
            });
        }
        if own.is_empty() || own.len() > 2 {
            return Err(format!("{} separate outlines side by side are no row of blocks. Use another type of mesh", own.len()));
        }
        slabs.push(own);
    }
    let mut order: Vec<usize> = (0..lines.len()).collect();
    order.sort_by(|a, b| lines[*a].area().total_cmp(&lines[*b].area()));
    for w in order.windows(2) {
        if !lines[w[0]].points.iter().all(|p| encloses(&lines[w[1]], *p)) {
            return Err("The outlines along this body are not one inside the other, so it is no row of blocks. Use another \
                        type of mesh"
                .into());
        }
    }
    let rank: Vec<usize> = (0..lines.len()).map(|i| order.iter().position(|o| *o == i).unwrap()).collect();
    let line = |k: usize| &lines[order[k]];
    // From which ring to which each slab is filled; ring 0 is what the smallest line encloses
    let filled: Vec<(usize, usize)> =
        slabs.iter().map(|own| (own.get(1).map_or(0, |i| rank[*i] + 1), rank[own[0]])).collect();
    let longest = line(lines.len() - 1).length();
    let solid = filled.iter().any(|f| f.0 == 0);
    let (mut plane, mut rim, mut ring_of) = if solid {
        let one = line(0);
        let (plane, rim) = match one.corners.len() {
            0 => {
                let plane = round(one, longest, want);
                let n = 4 * ((longest / 4.0 / want.size - 1e-6).ceil() as usize).max(2) as u32;
                let last = plane.points.len() as u32;
                (plane, (last - n..last).collect::<Vec<u32>>())
            }
            4 => {
                let fine = Want { size: want.size * (one.length() / longest).min(1.0), walls: vec![], ..*want };
                let plane = mapped(one, &fine);
                let mut next: HashMap<u32, u32> = HashMap::new();
                let edges: Vec<(u32, u32)> =
                    plane.quads.iter().flat_map(|q| (0..4).map(|k| (q[k], q[(k + 1) % 4])).collect::<Vec<_>>()).collect();
                let all: std::collections::HashSet<(u32, u32)> = edges.iter().copied().collect();
                next.extend(edges.iter().copied().filter(|(a, b)| !all.contains(&(*b, *a))));
                let mut rim = vec![0u32];
                while next[rim.last().unwrap()] != 0 {
                    rim.push(next[rim.last().unwrap()]);
                }
                (plane, rim)
            }
            n => return Err(format!("The smallest outline has {n} corners; it needs four or none")),
        };
        let count = plane.quads.len();
        (plane, rim, vec![0usize; count])
    } else {
        let plane = ring(line(1), line(0), longest, want)?;
        // The first row of cells ends where it comes back to the first point
        let around = plane.quads.iter().position(|q| q[3] == 0).map_or(1, |k| k + 1) as u32;
        let last = plane.points.len() as u32;
        let count = plane.quads.len();
        (plane, (last - around..last).collect(), vec![1usize; count])
    };
    for k in if solid { 1 } else { 2 }..lines.len() {
        rim = outwards(&mut plane, rim, line(k - 1), line(k), want)?;
        ring_of.resize(plane.quads.len(), k);
    }
    // Along the body: every slab its own, smaller cells at the levels that have a wall
    let wall_at = |h: f64| {
        let reach = 1e-6 * (levels[levels.len() - 1] - levels[0]);
        (0..s.triangles.len())
            .any(|t| dot(normals[t], d).abs() > 0.5 && (dot(s.corners(t)[0], d) - h).abs() < reach && is_wall(s, t, want))
    };
    let along = Want { size: if want.along > 0.0 { want.along } else { want.size }, walls: vec![], ..*want };
    let (mut at, mut slab_of) = (vec![0.0], vec![]);
    for (i, l) in levels.windows(2).enumerate() {
        for h in &spacing(l[1] - l[0], wall_at(l[0]), wall_at(l[1]), &along)[1..] {
            at.push(l[0] - levels[0] + h);
            slab_of.push(i);
        }
    }
    if plane.quads.len().saturating_mul(at.len() - 1) > want.most {
        return Err(too_many(plane.quads.len() * (at.len() - 1), want));
    }
    let w = sweep::Sweep { direction: d, from: levels[0], to: levels[levels.len() - 1] };
    let has = |l: usize, q: usize| {
        let (from, to) = filled[slab_of[l]];
        (from..=to).contains(&ring_of[q])
    };
    let mut mesh = carried(&plane, s, &w, &at, &has)?;
    set_apart(&mut mesh, zones)?;
    Ok((mesh, format!("{} outlines inside one another along {} lengths, in {} layers", lines.len(), slabs.len(), at.len() - 1)))
}

/// The cells inside each zone's surface as a cell zone, and the faces round them as a face zone that points out of it.
fn set_apart(mesh: &mut Mesh, zones: &Zones) -> Result<()> {
    if zones.is_empty() {
        return Ok(());
    }
    let insides: Vec<Tree> = zones.iter().map(|z| Tree::new(&z.1)).collect();
    let centres = mesh.geometry().cell_centre;
    let zone_of: Vec<Option<usize>> =
        centres.iter().map(|c| insides.iter().rposition(|t| t.winding(*c).abs() > 0.5)).collect();
    for (z, (name, _)) in zones.iter().enumerate() {
        let list: Vec<u32> = (0..zone_of.len() as u32).filter(|c| zone_of[*c as usize] == Some(z)).collect();
        if list.is_empty() {
            return Err(format!("The zone {name} does not lie inside the body"));
        }
        let faces = (0..mesh.neighbour.len()).filter_map(|f| {
            let (a, b) = (zone_of[mesh.owner[f] as usize], zone_of[mesh.neighbour[f] as usize]);
            (a != b && (a == Some(z) || b == Some(z))).then_some((f as u32, b == Some(z)))
        });
        let faces = faces.collect();
        mesh.cell_zones.insert(name.clone(), list);
        mesh.face_zones.insert(name.clone(), faces);
    }
    Ok(())
}
