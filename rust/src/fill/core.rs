//! Cubes for the inside of a volume: an octree whose cells grow with the distance from the surface, kept a few rows
//! away from it. Neighbours differ by one halving at most, and the outside of the cubes is a surface without pinches,
//! so that something else can fill the space between.

use super::assemble::{Parts, PATCH};
use super::par;
use crate::sizes::Sizes;
use crate::surface::*;
use crate::vec3::*;
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

/// Places are packed into one number, for which a multiplication spreads well enough.
#[derive(Default)]
pub struct Quick(u64);
impl Hasher for Quick {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for b in bytes {
            self.write_u64(*b as u64);
        }
    }
    fn write_u64(&mut self, x: u64) {
        let y = (self.0 ^ x).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        self.0 = y ^ (y >> 29);
    }
}
/// Cubes are at least this long, in edges of the triangles nearest to them: finer ones would only add cells.
const SHORTEST: f64 = 0.7;

/// The largest cubes are looked at this many at a time, each way.
const BLOCK: i64 = 8;

type Places<T> = HashMap<u64, T, BuildHasherDefault<Quick>>;

#[derive(Clone, Copy)]
pub struct Wish {
    /// Largest cube.
    pub largest: f64,
    /// How much longer edges get per length away from the surface.
    pub growth: f64,
    /// Rows of other cells left between the surface and the cubes.
    pub rows: f64,
}

/// A box square to the axes that the cubes fill up to its sides, and the patch of each: low and high along x, y and z.
pub struct Square {
    pub low: V3,
    pub high: V3,
    pub patch: [u32; 6],
    /// Sides that a body stands on, which cubes cover only in part.
    pub touched: [bool; 6],
    /// Triangles of the front's points that close the body there.
    pub caps: Vec<[u32; 3]>,
}

/// What a mesh of cells round the points needs at the sides of a `Square`.
#[derive(Default)]
pub struct Rim {
    /// The middles of the cubes' faces there, and of their edges along the box's own.
    pub faces: Vec<V3>,
    pub halves: Vec<V3>,
    /// Edges in a side, the cubes behind each against the clock, the faces before and after them, and the edge's
    /// middle where the box has an edge.
    pub edges: Vec<([u32; 2], Vec<u32>, [u32; 2], Option<u32>)>,
    /// Edges in a side with a cube on one hand only: the cube, its face there, and the edge's middle.
    pub bounds: Vec<([u32; 2], u32, u32, u32)>,
    /// For each point and side it is on: the patch, the faces round it seen from outside, and where those do not go all
    /// the way round the middles of the edges before and after them.
    pub points: Vec<(u32, u32, Vec<u32>, Option<[u32; 2]>)>,
}

pub struct Core {
    pub cells: usize,
    /// Faces between cubes, and those on the sides of a `Square`.
    pub inner: Parts,
    pub rim: Rim,
    /// The outside of the cubes, pointing into them, with the points of finer neighbours on their edges.
    pub polygons: Vec<Vec<u32>>,
    pub cell: Vec<u32>,
    pub centres: Vec<V3>,
    /// Edges of the cubes, and the cubes round each against the clock as its second point is looked at from the
    /// first. True when they go all the way round; otherwise the first follows the gap.
    pub edges: Vec<([u32; 2], Vec<u32>, bool)>,
    /// The polygons in triangles.
    pub triangles: Vec<[u32; 3]>,
    pub polygon: Vec<u32>,
    /// Tiny moves away from the cubes that make the diagonals chosen here the ones any Delaunay mesh has: the corners
    /// of a square lie on one circle, and both its diagonals are equally good until two of them stand out.
    pub nudge: Vec<(u32, V3)>,
}

type P = [i64; 3];
fn pack(p: P) -> u64 {
    // One step of room below zero
    ((p[0] + 1) as u64) | ((p[1] + 1) as u64) << 21 | ((p[2] + 1) as u64) << 42
}
fn unpack(k: u64) -> P {
    [0, 21, 42].map(|s| (k >> s & 0x1f_ffff) as i64 - 1)
}

/// Places that are known to be inside or outside, with their distance from the surface. Two whose distances together are
/// more than what lies between them are on the same side, as the surface does not pass through either ball.
#[derive(Default)]
struct Known {
    places: Vec<(V3, f64, bool)>,
    last: usize,
}

impl Known {
    fn inside(&mut self, tree: &Tree, p: V3, d: f64, open: bool) -> bool {
        const MANY: usize = 32;
        let near = |x: &&(V3, f64, bool)| dist(x.0, p) < 0.999 * (x.1 + d);
        if let Some(x) = self.places.iter().find(near) {
            return x.2;
        }
        // Without its outside the surface goes round what is not to be filled, the other way
        let new = (p, d, tree.winding(p) >= if open { -0.5 } else { 0.5 });
        if self.places.len() < MANY {
            self.places.push(new);
        } else {
            self.places[self.last] = new;
            self.last = (self.last + 1) % MANY;
        }
        new.2
    }
}

struct Leaves(Places<u32>);

impl Leaves {
    /// The cube that covers the unit at `p`, if it is at least as large as `least`.
    fn over(&self, p: P, least: i64, most: i64) -> Option<(P, i64)> {
        let mut c = least;
        while c <= most {
            let q = p.map(|x| x.div_euclid(c) * c);
            if q.iter().all(|x| *x >= -1) && self.0.get(&pack(q)) == Some(&(c as u32)) {
                return Some((q, c));
            }
            c *= 2;
        }
        None
    }
}

/// Cubes inside `front`, which points out of the volume. Points are added to `points`. With `square` the front is what
/// lies in that box, and there is no answer when it is too near a side for cubes to cover all of them. `edges` asks for
/// what only a mesh of cells round the points needs: `Core::edges` and `Core::rim`.
/// `finer` says where cubes are to be smaller than their distance from the surface makes them.
pub fn fill(
    front: &Surface,
    wish: &Wish,
    finer: &Sizes,
    square: Option<&Square>,
    edges: bool,
    points: &mut Vec<V3>,
) -> Option<Core> {
    let tree = Tree::new(front);
    let closed = square.filter(|s| !s.caps.is_empty()).map(|s| Surface {
        triangles: front.triangles.iter().chain(&s.caps).copied().collect(),
        solid: vec![0; front.triangles.len() + s.caps.len()],
        ..front.clone()
    });
    let closed = closed.as_ref().map(Tree::new);
    let closed = closed.as_ref().unwrap_or(&tree);
    let length: Vec<f64> = par::map(front.triangles.len(), |t| {
        let [a, b, c] = front.corners(t);
        (dist(a, b) + dist(b, c) + dist(c, a)) / 3.0
    });
    let mut sorted = length.clone();
    sorted.sort_unstable_by(f64::total_cmp);
    let small = sorted[sorted.len() / 50];
    let (low, high) = match square {
        Some(s) => (s.low, s.high),
        None => bounds(front.triangles.iter().flatten().map(|p| front.points[*p as usize])),
    };
    let mut largest = wish.largest.max(small);
    // So that halving it comes to the smallest size asked for, not to little more than half of that
    let finest = finer.smallest();
    if finest < largest {
        largest = finest * 2f64.powi((1.01 * largest / finest).log2().floor() as i32);
    }
    // A whole number of cubes between two sides, which makes them a little longer one way than another
    let whole = [0, 1, 2].map(|k| ((high[k] - low[k]) / largest).round().max(1.0));
    let mut long = [largest; 3];
    if square.is_some() {
        long = [0, 1, 2].map(|k| (high[k] - low[k]) / whole[k]);
        largest = long.iter().copied().fold(0.0, f64::max);
        if largest > 2.0 * long.iter().copied().fold(f64::MAX, f64::min) {
            return None;
        }
    }
    let mut most = 1i64;
    while largest / most as f64 > (1.1 * small).min(1.05 * finest) && most < 1 << 12 {
        most *= 2;
    }
    let unit_size = largest / most as f64;
    // The grid's middle is the volume's
    let count = match square {
        Some(_) => whole.map(|n| n as i64),
        None => [0, 1, 2].map(|k| ((high[k] - low[k]) / largest).ceil().max(1.0) as i64),
    };
    let origin = [0, 1, 2].map(|k| 0.5 * (low[k] + high[k]) - 0.5 * count[k] as f64 * long[k]);
    let end = count.map(|n| n * most);
    if count.iter().any(|n| n * most >= 0x1f_fff0) {
        return None;
    }
    let units = long.map(|l| l / most as f64);
    let place = |p: [f64; 3]| [0, 1, 2].map(|k| origin[k] + units[k] * p[k]);
    // For cubes of 1, 2, 4 ... units the triangles short enough to have cubes of that size beside them. Without any
    // of these in reach it is no use to go on halving, as along a far wall of large triangles.
    let few: Vec<Surface> = (0..=most.trailing_zeros())
        .map(|k| {
            let chosen: Vec<usize> =
                (0..length.len()).filter(|t| (1i64 << k) as f64 * unit_size >= SHORTEST * length[*t]).collect();
            Surface {
                points: front.points.clone(),
                triangles: chosen.iter().map(|t| front.triangles[*t]).collect(),
                solid: chosen.iter().map(|t| front.solid[*t]).collect(),
                names: front.names.clone(),
            }
        })
        .collect();
    let all = |s: &Surface| s.triangles.len() == length.len();
    let trees: Vec<Option<Tree>> = few.iter().map(|s| (!s.triangles.is_empty() && !all(s)).then(|| Tree::new(s))).collect();
    let short: Vec<Option<&Tree>> = few.iter().zip(&trees).map(|(s, t)| if all(s) { Some(&tree) } else { t.as_ref() }).collect();

    fn visit(
        at: P,
        c: i64,
        inside: bool,
        // A triangle not far away
        near: u32,
        of: &(&Tree, &Tree, &[f64], &Wish, f64, f64, &(dyn Fn(V3) -> V3 + Sync), &[Option<&Tree>], bool, &Sizes),
        known: &mut Known,
        out: &mut Vec<(u64, u32)>,
    ) {
        let (tree, closed, length, wish, unit_size, largest, place, short, open, finer) = of;
        let size = c as f64 * unit_size;
        let half = 0.8661 * size;
        let p = place(at.map(|x| x as f64 + 0.5 * c as f64));
        let reach = 1.000001 * dist(p, crate::improve::nearest_on(&tree.surface.corners(near as usize), p));
        let Some((t, _, d)) = tree.nearest(p, reach) else { return };
        let mut inside = inside;
        if d > half && !inside {
            if !known.inside(closed, p, d, *open) {
                return;
            }
            inside = true;
        }
        let l = length[t as usize];
        let asked = finer.within(p, half);
        if inside {
            let wanted = (l + wish.growth * d).min(*largest).min(asked);
            // As far as the nearest of its corners, in rows of what lies between
            if (size >= SHORTEST * l || 2.0 * size > 1.05 * asked) && size <= 1.05 * wanted && d - half >= 0.8 * wish.rows * l.max(0.5 * size) {
                out.push((pack(at), c as u32));
                return;
            }
        }
        if c > 1 {
            let h = c / 2;
            if (h as f64 * unit_size) < SHORTEST * l && size <= 1.05 * asked {
                // What is nearest to a point of this cube is no further from its middle than this
                let reach = 1.0001 * (d + 2.0 * half);
                if !short[h.trailing_zeros() as usize].is_some_and(|s| s.any_within(p, reach)) {
                    return;
                }
            }
            for i in 0..8i64 {
                visit([at[0] + h * (i & 1), at[1] + h * (i >> 1 & 1), at[2] + h * (i >> 2)], h, inside, t, of, known, out);
            }
        }
    }
    let of = (&tree, closed, &length[..], wish, unit_size, largest, &place as &(dyn Fn(V3) -> V3 + Sync), &short[..], square.is_some(), finer);
    // The largest cubes in blocks. Far from the surface one look settles a whole block of them
    let blocks = count.map(|n| (n + BLOCK - 1) / BLOCK);
    let (least, longest) = (sorted[0], *sorted.last().unwrap());
    let found = par::map_each((blocks[0] * blocks[1] * blocks[2]) as usize, |i| {
        let i = i as i64;
        let from = [i % blocks[0], i / blocks[0] % blocks[1], i / blocks[0] / blocks[1]].map(|x| x * BLOCK);
        let to = [0, 1, 2].map(|k| (from[k] + BLOCK).min(count[k]));
        let cubes = (from[2]..to[2])
            .flat_map(|z| (from[1]..to[1]).flat_map(move |y| (from[0]..to[0]).map(move |x| [x, y, z].map(|x| x * most))));
        let [a, b] = [from, to].map(|p| place(p.map(|x| (x * most) as f64)));
        let (p, half) = (mul(add(a, b), 0.5), 0.5 * dist(a, b));
        let mut known = Known::default();
        let mut out = vec![];
        let Some((t, _, d)) = tree.nearest(p, f64::MAX) else { return (out, false) };
        let nearest = d - 1.0001 * half;
        let plain = nearest > 0.0
            && largest >= SHORTEST * longest
            && largest <= 1.05 * (least + wish.growth * nearest)
            && largest <= 1.05 * finer.within(p, half)
            && nearest >= 0.8 * wish.rows * longest.max(0.5 * largest);
        if plain {
            if known.inside(closed, p, d, square.is_some()) {
                out.extend(cubes.map(|at| (pack(at), most as u32)));
            }
        } else {
            for at in cubes {
                visit(at, most, false, t, &of, &mut known, &mut out);
            }
        }
        (out, plain)
    });
    let full: Vec<bool> = found.iter().map(|(out, plain)| *plain && !out.is_empty()).collect();
    let mut leaves = Leaves(Places::with_capacity_and_hasher(found.iter().map(|x| x.0.len()).sum(), Default::default()));
    leaves.0.extend(found.into_iter().flat_map(|x| x.0));
    halve(&mut leaves, most);
    // Whether a place is inside a block of nothing but cubes, whatever has become of them since
    let wide = BLOCK * most;
    let amid = |p: P| {
        (0..3).all(|k| p[k] % wide != 0 && p[k] < end[k]) && {
            let b = p.map(|x| x / wide);
            full[(b[0] + blocks[0] * (b[1] + blocks[1] * b[2])) as usize]
        }
    };
    unpinch(&mut leaves, most, &amid);
    if leaves.0.is_empty() {
        return None;
    }
    let mut list: Vec<(u64, u32)> = leaves.0.iter().map(|(k, c)| (*k, *c)).collect();
    list.sort_unstable();

    // The number of the side of the box that this side of a cube lies on
    let on_side = |at: P, c: i64, axis: usize, up: bool| {
        (square.is_some() && if up { at[axis] + c == end[axis] } else { at[axis] == 0 }).then_some(2 * axis + up as usize)
    };
    if square.is_some() {
        let mut covered = [0i64; 6];
        for (k, c) in &list {
            for side in 0..6 {
                if on_side(unpack(*k), *c as i64, side / 2, side % 2 == 1).is_some() {
                    covered[side] += *c as i64 * *c as i64;
                }
            }
        }
        let whole = |s: usize| end[(s / 2 + 1) % 3] * end[(s / 2 + 2) % 3];
        if (0..6).any(|s| covered[s] != whole(s) && !square.unwrap().touched[s]) {
            return None;
        }
        // The box's edges have cubes all along
        let mut along = 0;
        for (k, c) in &list {
            let (at, c) = (unpack(*k), *c as i64);
            let on = [0, 1, 2].map(|k| (at[k] == 0) as i64 + (at[k] + c == end[k]) as i64);
            along += c * (on[0] * on[1] + on[1] * on[2] + on[2] * on[0]);
        }
        if along != 4 * (end[0] + end[1] + end[2]) {
            return None;
        }
    }

    const SIDES: [(usize, bool); 6] = [(0, false), (0, true), (1, false), (1, true), (2, false), (2, true)];
    // The two directions across a side, so that first x second points out of the cube
    let across = |axis: usize, up: bool| if up { ((axis + 1) % 3, (axis + 2) % 3) } else { ((axis + 2) % 3, (axis + 1) % 3) };
    let step = |p: P, axis: usize, by: i64| {
        let mut q = p;
        q[axis] += by;
        q
    };
    let has = |p: P, c: i64| p.iter().all(|x| *x >= -1) && leaves.0.get(&pack(p)) == Some(&(c as u32));
    let finer = |at: P, c: i64, axis: usize, up: bool| -> [bool; 4] {
        if c < 2 {
            return [false; 4];
        }
        let h = c / 2;
        let (u, v) = across(axis, up);
        let base = step(at, axis, if up { c } else { -h });
        [0, 1, 2, 3].map(|i| has(step(step(base, u, h * (i & 1)), v, h * (i >> 1)), h))
    };
    let mut corners: HashSet<u64, BuildHasherDefault<Quick>> = Default::default();
    for part in par::ranges(list.len(), 1024, |r| {
        let mut out = vec![];
        for (k, c) in &list[r] {
            let (at, c) = (unpack(*k), *c as i64);
            for i in 0..8i64 {
                out.push(pack([at[0] + c * (i & 1), at[1] + c * (i >> 1 & 1), at[2] + c * (i >> 2)]));
            }
        }
        out
    }) {
        corners.extend(part);
    }
    // Faces as places on the grid: corners, cube, and the cube behind or none
    type Face = (Vec<u64>, u32, Option<u32>);
    let number: Places<u32> = list.iter().enumerate().map(|(i, (k, _))| (*k, i as u32)).collect();
    let faces: Vec<Face> = par::ranges(list.len(), 512, |r| {
        let mut out: Vec<Face> = vec![];
        for i in r {
            let (at, c) = (unpack(list[i].0), list[i].1 as i64);
            for (axis, up) in SIDES {
                let (u, v) = across(axis, up);
                let base = step(at, axis, if up { c } else { 0 });
                let square_face = |from: P, c: i64| -> Vec<u64> {
                    let ring = [from, step(from, u, c), step(step(from, u, c), v, c), step(from, v, c)];
                    let mut f = vec![];
                    for k in 0..4 {
                        let (a, b) = (ring[k], ring[(k + 1) % 4]);
                        f.push(pack(a));
                        if c > 1 {
                            let m = pack([0, 1, 2].map(|j| (a[j] + b[j]) / 2));
                            if corners.contains(&m) {
                                f.push(m);
                            }
                        }
                    }
                    f
                };
                if let Some(side) = on_side(at, c, axis, up) {
                    out.push((square_face(base, c), i as u32, Some(PATCH | square.unwrap().patch[side])));
                    continue;
                }
                // One alike is the usual case, and then there is nothing finer
                let alike = step(at, axis, if up { c } else { -c });
                if has(alike, c) {
                    let j = number[&pack(alike)];
                    if j > i as u32 {
                        out.push((square_face(base, c), i as u32, Some(j)));
                    }
                    continue;
                }
                let split = finer(at, c, axis, up);
                if split.contains(&true) {
                    // Finer cubes on part of the side have those faces; the rest stays as large as it can be
                    for ring in rest(split) {
                        let point = |(x, y): (i64, i64)| pack(step(step(base, u, c / 2 * x), v, c / 2 * y));
                        let n = ring.len();
                        let f: Vec<u64> = (0..n)
                            .filter(|k| {
                                let (a, b, c) = (ring[(k + n - 1) % n], ring[*k], ring[(k + 1) % n]);
                                let turns = (b.0 - a.0) * (c.1 - b.1) != (b.1 - a.1) * (c.0 - b.0);
                                turns || corners.contains(&point(b))
                            })
                            .map(|k| point(ring[k]))
                            .collect();
                        out.push((f, i as u32, None));
                    }
                    continue;
                }
                let behind = step(at, axis, if up { c } else { -1 });
                match leaves.over(behind, c, most) {
                    // One of two alike has the face, and the finer of two that differ
                    Some((q, _)) => out.push((square_face(base, c), i as u32, Some(number[&pack(q)]))),
                    None => out.push((square_face(base, c), i as u32, None)),
                }
            }
        }
        out
    })
    .into_iter()
    .flatten()
    .collect();

    let mut core = Core {
        cells: list.len(),
        inner: Parts::default(),
        rim: Rim::default(),
        polygons: vec![],
        cell: vec![],
        centres: list.iter().map(|(k, c)| place(unpack(*k).map(|x| x as f64 + 0.5 * *c as f64))).collect(),
        edges: vec![],
        triangles: vec![],
        polygon: vec![],
        nudge: vec![],
    };
    let mut out: Places<(u32, V3, f64)> = Default::default();
    let mut known: Places<u32> = Default::default();
    for (f, i, j) in faces {
        let mut ids: Vec<u32> = f
            .iter()
            .map(|k| {
                *known.entry(*k).or_insert_with(|| {
                    points.push(place(unpack(*k).map(|x| x as f64)));
                    points.len() as u32 - 1
                })
            })
            .collect();
        match j {
            Some(j) => core.inner.face(&ids, i, j),
            None => {
                ids.reverse();
                let q = core.polygons.len() as u32;
                let size = ids.iter().map(|p| dist(points[*p as usize], points[ids[0] as usize])).fold(0.0, f64::max);
                let up = crate::mesh::face_geometry(points, &ids).1;
                for k in &f {
                    let o = out.entry(*k).or_insert((known[k], [0.0; 3], f64::MAX));
                    o.1 = sub(o.1, unit(up));
                    o.2 = o.2.min(size);
                }
                let high: Vec<u32> = f.iter().rev().map(|k| height(unpack(*k))).collect();
                for t in cut(&ids, points, &high) {
                    core.triangles.push(t);
                    core.polygon.push(q);
                }
                core.polygons.push(ids);
                core.cell.push(i);
            }
        }
    }
    core.nudge = out
        .into_iter()
        .map(|(k, (p, up, size))| (p, mul(unit(up), 1e-3 * size * height(unpack(k)) as f64)))
        .filter(|x| x.1 != [0.0; 3])
        .collect();
    core.nudge.sort_unstable_by_key(|x| x.0);
    if !edges {
        return Some(core);
    }
    // Edges, in two where a finer cube has a corner on them
    let mut lines: Vec<(u64, u64)> = par::ranges(list.len(), 1024, |r| {
        let mut out = vec![];
        for (k, c) in &list[r] {
            let (at, c) = (unpack(*k), *c as i64);
            for axis in 0..3 {
                for i in 0..4i64 {
                    let from = step(step(at, (axis + 1) % 3, c * (i & 1)), (axis + 2) % 3, c * (i >> 1));
                    let (a, m, b) = (pack(from), pack(step(from, axis, c / 2)), pack(step(from, axis, c)));
                    if c > 1 && corners.contains(&m) {
                        out.extend([(a, m), (m, b)]);
                    } else {
                        out.push((a, b));
                    }
                }
            }
        }
        out
    })
    .into_iter()
    .flatten()
    .collect();
    par::sort(&mut lines);
    lines.dedup();
    if square.is_some() {
        let sides = |p: P| (0..6).filter(move |s| p[s / 2] == if s % 2 == 1 { end[s / 2] } else { 0 });
        let of_cube = |unit: P| leaves.over(unit, 1, most).map(|q| (number[&pack(q.0)], q));
        // The face of a cube in a side
        let mut there: HashMap<(u32, u8), u32> = HashMap::new();
        for (i, (k, c)) in list.iter().enumerate() {
            let (at, c) = (unpack(*k), *c as i64);
            for (s, (axis, up)) in SIDES.iter().enumerate() {
                if on_side(at, c, *axis, *up).is_some() {
                    let mut p = at.map(|x| x as f64 + 0.5 * c as f64);
                    p[*axis] = (at[*axis] + if *up { c } else { 0 }) as f64;
                    there.insert((i as u32, s as u8), core.rim.faces.len() as u32);
                    core.rim.faces.push(place(p));
                }
            }
        }
        // From a point along an edge of the box: up or down one of the axes
        let mut half: HashMap<(u64, usize, bool), u32> = HashMap::new();
        let mut inner = Vec::with_capacity(lines.len());
        for (a, b) in lines {
            let (p, q) = (unpack(a), unpack(b));
            let axis = (0..3).find(|k| p[*k] != q[*k]).unwrap();
            if !sides(p).any(|s| s / 2 != axis) {
                inner.push((a, b));
                continue;
            }
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            let round = [(0, 0), (-1, 0), (-1, -1), (0, -1)].map(|(x, y)| of_cube(step(step(p, u, x), v, y)));
            let from = (0..4).find(|k| round[*k].is_some() && round[(*k + 3) % 4].is_none())?;
            let n = round.iter().flatten().count();
            let mut middle = || {
                let m = core.rim.halves.len() as u32;
                core.rim.halves.push(place([0, 1, 2].map(|k| 0.5 * (p[k] + q[k]) as f64)));
                half.insert((a, axis, true), m);
                half.insert((b, axis, false), m);
                m
            };
            let mut on = sides(p).filter(|s| s / 2 != axis);
            if let (1, Some(s), None) = (n, on.next(), on.next()) {
                // No cube on the other hand
                let cube = round[from]?.0;
                let m = middle();
                core.rim.bounds.push(([known[&a], known[&b]], cube, *there.get(&(cube, s as u8))?, m));
                continue;
            }
            let mut cubes: Vec<u32> = (0..n).filter_map(|k| Some(round[(from + k) % 4]?.0)).collect();
            // The rays between the four places lie in planes across v, u, v and u
            let face = |ray: usize, cube: u32| {
                let k = if ray % 2 == 0 { v } else { u };
                there.get(&(cube, (2 * k + (p[k] != 0) as usize) as u8)).copied()
            };
            let ends = [face(from, cubes[0])?, face(from + n, *cubes.last().unwrap())?];
            cubes.dedup();
            let bent = (n == 1).then(middle);
            core.rim.edges.push(([known[&a], known[&b]], cubes, ends, bent));
        }
        lines = inner;
        for (k, id) in &known {
            let p = unpack(*k);
            for s in sides(p) {
                let (axis, up) = (s / 2, s % 2 == 1);
                let (u, v) = across(axis, up);
                let inside = step(p, axis, if up { -1 } else { 0 });
                let round = [(0, 0), (-1, 0), (-1, -1), (0, -1)]
                    .map(|(x, y)| of_cube(step(step(inside, u, x), v, y)).map(|q| there[&(q.0, s as u8)]));
                let patch = square.unwrap().patch[s];
                if round.iter().all(|f| f.is_some()) {
                    let mut faces: Vec<u32> = round.iter().flatten().copied().collect();
                    faces.dedup();
                    if faces.len() > 1 && faces[0] == *faces.last().unwrap() {
                        faces.pop();
                    }
                    core.rim.points.push((*id, patch, faces, None));
                    continue;
                }
                for from in (0..4).filter(|k| round[*k].is_some() && round[(*k + 3) % 4].is_none()) {
                    let n = (0..4).take_while(|k| round[(from + k) % 4].is_some()).count();
                    let mut faces: Vec<u32> = (0..n).filter_map(|k| round[(from + k) % 4]).collect();
                    faces.dedup();
                    // Along the edges before the first of them and after the last
                    let ray = |r: usize| half.get(&(*k, if r % 2 == 0 { u } else { v }, r % 4 < 2)).copied();
                    core.rim.points.push((*id, patch, faces, Some([ray(from)?, ray(from + n)?])));
                }
            }
        }
        core.rim.points.sort_unstable_by_key(|x| (x.0, x.1));
    }
    core.edges = par::map(lines.len(), |i| {
        let (a, b) = (unpack(lines[i].0), unpack(lines[i].1));
        let axis = (0..3).find(|k| a[*k] != b[*k]).unwrap();
        // The four places round it, against the clock
        let round = [(0, 0), (-1, 0), (-1, -1), (0, -1)].map(|(u, v)| {
            leaves.over(step(step(a, (axis + 1) % 3, u), (axis + 2) % 3, v), 1, most).map(|q| number[&pack(q.0)])
        });
        let gap = (0..4).find(|k| round[*k].is_none() && round[(*k + 1) % 4].is_some());
        let from = gap.map_or(0, |k| k + 1);
        let mut cubes: Vec<u32> = (0..4).filter_map(|k| round[(from + k) % 4]).collect();
        cubes.dedup();
        if gap.is_none() && cubes.len() > 1 && cubes[0] == *cubes.last().unwrap() {
            cubes.pop();
        }
        ([known[&lines[i].0], known[&lines[i].1]], cubes, gap.is_none())
    });
    Some(core)
}

/// What finer cubes leave of a side, on its grid of three by three points, against the clock and without hollows.
fn rest(there: [bool; 4]) -> Vec<Vec<(i64, i64)>> {
    let open: Vec<i64> = (0..4).filter(|q| !there[*q as usize]).collect();
    let quarter = |q: i64| {
        let (x, y) = (q & 1, q >> 1);
        vec![(x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)]
    };
    match open[..] {
        [a, b] if a ^ b != 3 => {
            // Side by side: one rectangle
            let (x, y) = (a & 1, a >> 1);
            if a ^ b == 1 {
                vec![vec![(0, y), (1, y), (2, y), (2, y + 1), (1, y + 1), (0, y + 1)]]
            } else {
                vec![vec![(x, 0), (x + 1, 0), (x + 1, 1), (x + 1, 2), (x, 2), (x, 1)]]
            }
        }
        [_, _, _] => {
            // Three: cut from the middle to the far corner. Drawn for the finer cube at 0 and turned from there
            let q = (0..4).find(|q| there[*q as usize]).unwrap();
            let turns = [0, 1, 3, 2][q as usize];
            let turned = |p: (i64, i64)| (0..turns).fold(p, |(x, y), _| (2 - y, x));
            [[(1, 1), (1, 0), (2, 0), (2, 1), (2, 2)], [(1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]]
                .map(|r| r.map(turned).to_vec())
                .to_vec()
        }
        _ => open.into_iter().map(quarter).collect(),
    }
}

/// Halve cubes until those that share a face or an edge differ by one halving at most.
fn halve(leaves: &mut Leaves, most: i64) {
    let mut todo: Vec<(u64, u32)> = leaves.0.iter().map(|(k, c)| (*k, *c)).collect();
    // The finest first, so that what they force is seen by the rest
    todo.sort_unstable_by_key(|x| (std::cmp::Reverse(x.1), x.0));
    while let Some((k, c)) = todo.pop() {
        if leaves.0.get(&k) != Some(&c) {
            continue;
        }
        let (at, c) = (unpack(k), c as i64);
        for i in 0..27i64 {
            let d = [i % 3 - 1, i / 3 % 3 - 1, i / 9 - 1];
            if !(1..=2).contains(&d.iter().filter(|x| **x != 0).count()) {
                continue;
            }
            let p = [0, 1, 2].map(|j| at[j] + if d[j] > 0 { c } else { d[j] });
            while let Some((q, s)) = leaves.over(p, 4 * c, most) {
                leaves.0.remove(&pack(q));
                let h = s / 2;
                for i in 0..8i64 {
                    let child = pack([q[0] + h * (i & 1), q[1] + h * (i >> 1 & 1), q[2] + h * (i >> 2)]);
                    leaves.0.insert(child, h as u32);
                    todo.push((child, h as u32));
                }
            }
        }
    }
}

/// Take cubes away where the outside touches itself in an edge or a point.
/// Nothing can be missing round a point that is `amid` cubes from the start.
fn unpinch(leaves: &mut Leaves, most: i64, amid: &(dyn Fn(P) -> bool + Sync)) {
    let one = |set: u8| -> bool {
        // The eight places round a point in one piece, going through faces
        if set == 0 {
            return true;
        }
        let mut seen = 1u8 << set.trailing_zeros();
        loop {
            let mut next = seen;
            for i in 0..8 {
                if seen >> i & 1 == 1 {
                    for b in [1, 2, 4] {
                        next |= 1 << (i ^ b) & set;
                    }
                }
            }
            if next == seen {
                return seen == set;
            }
            seen = next;
        }
    };
    let grid = |at: P, step: i64, n: i64| {
        (0..n * n * n).map(move |i| pack([at[0] + step * (i % n), at[1] + step * (i / n % n), at[2] + step * (i / n / n)]))
    };
    let cubes: Vec<(u64, u32)> = leaves.0.iter().map(|(k, c)| (*k, *c)).collect();
    let mut corners: Vec<u64> =
        par::ranges(cubes.len(), 1024, |r| {
            let all = cubes[r].iter().flat_map(|(k, c)| grid(unpack(*k), *c as i64, 2));
            all.filter(|k| !amid(unpack(*k))).collect::<Vec<u64>>()
        })
        .concat();
    drop(cubes);
    while !corners.is_empty() {
        par::sort(&mut corners);
        corners.dedup();
        let mut gone: Vec<u64> = par::ranges(corners.len(), 1024, |r| {
            let mut out = vec![];
            for k in &corners[r] {
                let corner = unpack(*k);
                let mut set = 0u8;
                let mut round = [(0i64, 0u64); 8];
                let mut n = 0;
                let mut is_corner = false;
                for j in 0..8i64 {
                    let unit = [corner[0] - 1 + (j & 1), corner[1] - 1 + (j >> 1 & 1), corner[2] - 1 + (j >> 2)];
                    if let Some((q, s)) = leaves.over(unit, 1, most) {
                        set |= 1 << j;
                        round[n] = (s, pack(q));
                        n += 1;
                        is_corner |= (0..3).all(|k| (corner[k] - q[k]) % s == 0);
                    }
                }
                if is_corner && !(one(set) && one(!set)) {
                    // The finest of them; taking all would eat into large cubes
                    let finest = round[..n].iter().map(|x| x.0).min();
                    out.extend(round[..n].iter().filter(|x| Some(x.0) == finest).map(|x| x.1));
                }
            }
            out
        })
        .concat();
        gone.sort_unstable();
        gone.dedup();
        // Only corners on the outside of what goes can be different the next time. Those of neighbours half as large
        // are halfway along its edges and sides
        corners.clear();
        for k in &gone {
            let c = leaves.0.remove(k).unwrap() as i64;
            if c > 1 {
                corners.extend(grid(unpack(*k), c / 2, 3));
            } else {
                corners.extend(grid(unpack(*k), 1, 2));
            }
        }
    }
}

/// How far a corner of the grid stands out: of every square, whatever its size, one diagonal's ends more than the others.
fn height(p: P) -> u32 {
    let mut n = 0;
    let mut p = p;
    for _ in 0..21 {
        n += u32::from(p.iter().sum::<i64>() % 2 == 0);
        if p.iter().any(|x| x % 2 != 0) || p == [0; 3] {
            break;
        }
        p = p.map(|x| x / 2);
    }
    n
}

/// A flat polygon in triangles, none of them flat although corners may lie on straight sides: Delaunay's, and where
/// four points lie on a circle the diagonal between those that stand out.
pub fn cut(polygon: &[u32], points: &[V3], high: &[u32]) -> Vec<[u32; 3]> {
    let n = polygon.len();
    let at: Vec<V3> = polygon.iter().map(|p| points[*p as usize]).collect();
    let area = |t: [usize; 3]| norm(cross(sub(at[t[1]], at[t[0]]), sub(at[t[2]], at[t[0]])));
    let mut ring: Vec<usize> = (0..n).collect();
    let mut out: Vec<[usize; 3]> = vec![];
    while ring.len() > 3 {
        let n = ring.len();
        let worth = |i: usize| {
            let t = |a: usize, b: usize, c: usize| area([a, b, c].map(|k| ring[k % n]));
            // The last triangle may not become a flat one
            let after = if n == 4 { t(i + 1, i + 2, i + 3) } else { f64::MAX };
            t(i + n - 1, i, i + 1).min(after)
        };
        let i = (0..n).max_by(|a, b| worth(*a).total_cmp(&worth(*b))).unwrap();
        out.push([ring[(i + n - 1) % n], ring[i], ring[(i + 1) % n]]);
        ring.remove(i);
    }
    out.push([ring[0], ring[1], ring[2]]);
    for _ in 0..20 {
        let mut changed = false;
        for i in 0..out.len() {
            for j in i + 1..out.len() {
                let Some(k) = (0..3).find(|k| !out[j].contains(&out[i][*k]) && out[i].iter().filter(|p| out[j].contains(p)).count() == 2)
                else {
                    continue;
                };
                let (c, a, b) = (out[i][k], out[i][(k + 1) % 3], out[i][(k + 2) % 3]);
                let d = *out[j].iter().find(|p| **p != a && **p != b).unwrap();
                // The two angles that look at the common edge: over half a circle together, the other edge is better
                let look = |p: usize| {
                    let (u, v) = (sub(at[a], at[p]), sub(at[b], at[p]));
                    norm(cross(u, v)).atan2(dot(u, v))
                };
                let sum = look(c) + look(d) - std::f64::consts::PI;
                let other = [[c, a, d], [c, d, b]];
                let sound = other.iter().all(|t| area(*t) > 1e-6 * area([a, b, c]));
                if sound && (sum > 1e-6 || (sum > -1e-6 && high[c] + high[d] > high[a] + high[b])) {
                    out[i] = other[0];
                    out[j] = other[1];
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    out.into_iter().map(|t| t.map(|i| polygon[i])).collect()
}
