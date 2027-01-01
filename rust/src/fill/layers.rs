//! Boundary layers grown inwards from a surface mesh, level by level. Each level follows the normals of the one before
//! (after Garimella and Shephard, International Journal for Numerical Methods in Engineering 49, 2000), its points
//! spread out along the front where a corner crowds them, and where there is no room all levels get thinner. Openings
//! are not grown from: the layers slide along them, and the opening's own triangles make way. Where layers do not fit at
//! all, as in the tip of a wedge, they run out to nothing.

use super::par;
use crate::mesh::Result;
use crate::skin::folds;
use crate::remesh::{Guide, Hold, Work};
use crate::surface::*;
use crate::twins::{self, Twins};
use crate::vec3::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

/// The layers asked for on one wall.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct How {
    pub count: usize,
    pub first: f64,
    pub total: f64,
}

pub struct Wish {
    /// For each solid the layers that grow from it.
    pub walls: Vec<Option<How>>,
    /// Solids that must keep their own triangles: the layers beside them run out before they get there.
    pub held: Vec<bool>,
}

#[derive(Clone)]
pub struct Layers {
    /// Triangles of the walls, by the numbers of their columns.
    pub triangles: Vec<[u32; 3]>,
    pub patch: Vec<u32>,
    /// The points of each column, from the wall to the front. All are as long as the one with the most layers: where
    /// there are fewer the last point is repeated.
    pub columns: Vec<Vec<u32>>,
    /// Per column the share of the thickness asked for.
    pub share: Vec<f64>,
}

impl Layers {
    /// How many layers each column has.
    pub fn high(&self) -> Vec<usize> {
        self.columns.iter().map(|c| c.iter().position(|p| p == c.last().unwrap()).unwrap()).collect()
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum From {
    /// The top of the layers over this wall triangle.
    Layer(u32),
    Patch(u32),
    /// A polygon on the outside of the cubes.
    Core(u32),
}

/// The surface the rest of the volume is filled from, pointing out of it.
#[derive(Clone)]
pub struct Front {
    pub points: Vec<V3>,
    pub triangles: Vec<[u32; 3]>,
    pub from: Vec<From>,
    pub layers: Option<Layers>,
    /// The opening on the other side of each edge between two of them, or between one and the layers.
    pub rims: HashMap<(u32, u32), u32>,
}

/// The two ends of an edge, by their places, whichever comes first.
pub type Edge = [[u64; 3]; 2];

pub fn edge(a: V3, b: V3) -> Edge {
    // Adding zero makes one of the two zeros
    let [a, b] = [a, b].map(|p| p.map(|x| (x + 0.0).to_bits()));
    [a.min(b), a.max(b)]
}

impl Front {
    /// Edges in the middle of the solids `of` where the layers have run out.
    pub fn ends(&self, of: &[bool]) -> Vec<Edge> {
        let Some(l) = &self.layers else { return vec![] };
        let foot = |c: u32| self.points[l.columns[c as usize][0] as usize];
        let mut bare: HashSet<Edge> = HashSet::new();
        for (t, from) in self.triangles.iter().zip(&self.from) {
            if matches!(from, From::Patch(p) if of[*p as usize]) {
                bare.extend((0..3).map(|k| edge(self.points[t[k] as usize], self.points[t[(k + 1) % 3] as usize])));
            }
        }
        let own = l.triangles.iter().zip(&l.patch).filter(|(_, p)| of[**p as usize]);
        own.flat_map(|(t, _)| (0..3).map(|k| edge(foot(t[k]), foot(t[(k + 1) % 3])))).filter(|e| bare.contains(e)).collect()
    }
    pub fn empty() -> Front {
        Front { points: vec![], triangles: vec![], from: vec![], layers: None, rims: HashMap::new() }
    }
    /// The opening the layers end on along this edge of the front. None where they have run out before.
    pub fn rim(&self, a: u32, b: u32) -> Option<u32> {
        self.rims.get(&(a.min(b), a.max(b))).copied()
    }
}

/// `count` heights from `first` that grow evenly and add up to `total`; all alike when `total` leaves no room to grow.
pub fn heights(count: usize, first: f64, total: f64) -> Vec<f64> {
    let sum = |r: f64| (0..count).fold((0.0, first), |(s, h), _| (s + h, h * r)).0;
    if total <= 0.0 {
        return vec![0.0; count];
    }
    if total <= sum(1.0) * (1.0 + 1e-9) {
        return vec![total / count as f64; count];
    }
    if count == 1 {
        return vec![total];
    }
    let (mut low, mut high) = (1.0, 2.0);
    while sum(high) < total {
        high *= 2.0;
    }
    for _ in 0..60 {
        let r = 0.5 * (low + high);
        if sum(r) < total {
            low = r;
        } else {
            high = r;
        }
    }
    (0..count).map(|k| first * low.powi(k as i32)).collect()
}

struct Zone<'a> {
    triangles: Vec<[u32; 3]>,
    /// Triangles round each column.
    around: Vec<Vec<u32>>,
    /// Columns next to each, for smoothing: all, the two along a sharp edge or a rim, or none.
    near: Vec<Vec<u32>>,
    /// Openings each column slides along.
    slides: Vec<Vec<usize>>,
    openings: Vec<Tree<'a>>,
    /// On two sides that are each other's copy: the column that answers each one, and whether that one decides.
    twins: Vec<Option<(u32, bool)>>,
    /// The points behind that, for the surface.
    tied: Option<Twins>,
}

/// The direction that looks away from all of these normals as well as possible.
fn away(normals: &[V3]) -> V3 {
    let mut d = unit(normals.iter().fold([0.0; 3], |s, n| add(s, *n)));
    let mut best = (f64::MIN, d);
    for i in 0..30 {
        let worst = normals.iter().copied().min_by(|a, b| dot(*a, d).total_cmp(&dot(*b, d))).unwrap();
        let least = dot(worst, d);
        if least > best.0 {
            best = (least, d);
        }
        d = unit(add(d, mul(worst, 0.5 / (1.0 + i as f64))));
    }
    best.1
}

/// What one round leaves to the next, which has to redo only what comes out differently.
struct Kept {
    steps: Vec<Vec<f64>>,
    levels: Vec<Vec<V3>>,
    /// How many levels of cells were all right.
    sound: usize,
}

impl Zone<'_> {
    fn inward(&self, at: &[V3], t: usize) -> V3 {
        let [a, b, c] = self.triangles[t].map(|p| at[p as usize]);
        cross(sub(c, a), sub(b, a))
    }

    /// Onto the openings a column slides along.
    fn onto(&self, p: V3, c: usize) -> V3 {
        let mut q = p;
        for _ in 0..if self.slides[c].len() > 1 { 12 } else { 1 } {
            for o in &self.slides[c] {
                q = self.openings[*o].nearest(q, f64::MAX).map_or(q, |x| x.1);
            }
        }
        q
    }

    /// Of the triangles round a column, with those round the one that answers it.
    fn normals(&self, c: usize, all: &[V3]) -> Vec<V3> {
        let mut list: Vec<V3> = self.around[c].iter().map(|t| all[*t as usize]).collect();
        if let (Some((other, follows)), Some(tied)) = (self.twins[c], &self.tied) {
            let turn = |n: V3| if follows { tied.place.way_there(n) } else { tied.place.way_back(n) };
            list.extend(self.around[other as usize].iter().map(|t| turn(all[*t as usize])));
        }
        list
    }

    /// The triangles round these columns, in order.
    fn round(&self, columns: &[u32]) -> Vec<u32> {
        let mut out: Vec<u32> = columns.iter().flat_map(|c| self.around[*c as usize].iter().copied()).collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// These columns and those up to `rings` triangles away, in order.
    fn beside(&self, mut columns: Vec<u32>, rings: usize) -> Vec<u32> {
        for _ in 0..rings {
            columns.extend(self.round(&columns).iter().flat_map(|t| self.triangles[*t as usize]));
            if self.tied.is_some() {
                let twins: Vec<u32> = columns.iter().filter_map(|c| Some(self.twins[*c as usize]?.0)).collect();
                columns.extend(twins);
            }
            columns.sort_unstable();
            columns.dedup();
        }
        columns
    }

    /// All levels for these heights, up to the first with cells that would be turned inside out, and the columns of those.
    fn grow(&self, kept: &mut Kept, steps: Vec<Vec<f64>>) -> BTreeSet<u32> {
        const PASSES: usize = 4;
        // Columns that differ from the round before
        let mut moved: Vec<u32> = vec![];
        for k in 0..steps[0].len() {
            let again = k + 1 < kept.levels.len();
            let (todo, wide) = if again {
                let mut first = self.beside(moved, 1);
                first.extend((0..steps.len() as u32).filter(|c| steps[*c as usize][k] != kept.steps[*c as usize][k]));
                // A pass of smoothing carries a difference one column on, and needs the columns next to it
                let todo = self.beside(first, PASSES);
                let wide = self.beside(todo.clone(), PASSES);
                (todo, wide)
            } else {
                let all: Vec<u32> = (0..steps.len() as u32).collect();
                (all.clone(), all)
            };
            let at = &kept.levels[k];
            let mut normals = vec![[0.0; 3]; self.triangles.len()];
            let near = self.round(&wide);
            for (t, n) in near.iter().zip(par::map(near.len(), |i| unit(self.inward(at, near[i] as usize)))) {
                normals[*t as usize] = n;
            }
            let way: Vec<(V3, f64, f64)> = par::map(wide.len(), |i| {
                let c = wide[i] as usize;
                let list = self.normals(c, &normals);
                // Along openings the best way is one within them: a slanted wall counts there by what is left of its normal
                let sides: Vec<V3> = self.slides[c]
                    .iter()
                    .filter_map(|o| self.openings[*o].nearest(at[c], f64::MAX).map(|x| unit(self.openings[*o].surface.area(x.0 as usize))))
                    .collect();
                let along = |v: V3| (0..2).flat_map(|_| &sides).fold(v, |v, m| sub(v, mul(*m, dot(v, *m))));
                let within: Vec<V3> = list.iter().map(|n| along(*n)).collect();
                let sum = within.iter().fold([0.0; 3], |s, n| add(s, *n));
                let mut d = if sides.is_empty() || norm(sum) < 1e-6 { away(&list) } else { away(&within) };
                for _ in 0..2 {
                    for m in &sides {
                        d = unit(sub(d, mul(*m, dot(d, *m))));
                    }
                }
                let least = list.iter().map(|n| dot(*n, d)).fold(1.0, f64::min);
                (d, 1.0 / least.max(0.5), least)
            });
            let mut new = kept.levels[if again { k + 1 } else { k }].clone();
            let put = |new: &mut Vec<V3>, list: Vec<V3>| {
                wide.iter().zip(list).for_each(|(c, p)| new[*c as usize] = p);
                let Some(tied) = &self.tied else { return };
                for c in &wide {
                    if let Some((leader, true)) = self.twins[*c as usize] {
                        new[*c as usize] = tied.place.there(new[leader as usize]);
                    }
                }
            };
            let list = par::map(wide.len(), |i| {
                let c = wide[i] as usize;
                if steps[c][k] <= 0.0 {
                    return at[c];
                }
                let p = add(at[c], mul(way[i].0, way[i].1 * steps[c][k]));
                if self.slides[c].is_empty() { p } else { self.onto(p, c) }
            });
            put(&mut new, list);
            for _ in 0..PASSES {
                let list = par::map(wide.len(), |i| {
                    let c = wide[i] as usize;
                    if self.near[c].is_empty() || steps[c][k] <= 0.0 {
                        return new[c];
                    }
                    let d = sub(mean(self.near[c].iter().map(|n| new[*n as usize])), new[c]);
                    let d = sub(d, mul(way[i].0, dot(d, way[i].0)));
                    // Slowly, and never so far that the columns lean over
                    let most = 0.15 * steps[c][k];
                    let p = add(new[c], mul(d, 0.4 * (most / (0.4 * norm(d)).max(1e-300)).min(1.0)));
                    let p = if self.slides[c].is_empty() { p } else { self.onto(p, c) };
                    // On a sharp edge a column leans far over already: it must not lie down on one side
                    let e = unit(sub(p, at[c]));
                    let low = way[i].2.min(0.35);
                    if self.normals(c, &normals).iter().any(|n| dot(*n, e) < low) { new[c] } else { p }
                });
                put(&mut new, list);
            }
            if again {
                let level = &mut kept.levels[k + 1];
                moved = todo.iter().copied().filter(|c| new[*c as usize] != level[*c as usize]).collect();
                for c in &moved {
                    level[*c as usize] = new[*c as usize];
                }
            } else {
                moved = vec![];
                kept.levels.push(new);
            }
            let (at, new) = (&kept.levels[k], &kept.levels[k + 1]);
            let look = if k < kept.sound { self.round(&todo) } else { (0..self.triangles.len() as u32).collect() };
            let bad: BTreeSet<u32> = par::map(look.len(), |i| {
                let t = look[i] as usize;
                let top = self.inward(new, t);
                let base = self.inward(at, t);
                let ok = dot(unit(top), unit(base)) > 0.4
                    && norm(top) > 0.05 * norm(base)
                    && self.triangles[t].iter().filter(|c| steps[**c as usize][k] > 0.0).all(|c| {
                        let e = unit(sub(new[*c as usize], at[*c as usize]));
                        dot(e, unit(top)) > 0.2 && dot(e, unit(base)) > 0.2
                    });
                (!ok).then_some(self.triangles[t])
            })
            .into_iter()
            .flatten()
            .flatten()
            .collect();
            if !bad.is_empty() {
                kept.levels.truncate(k + 2);
                (kept.steps, kept.sound) = (steps, k);
                return bad;
            }
        }
        (kept.steps, kept.sound) = (steps, kept.levels.len() - 1);
        BTreeSet::new()
    }
}

/// The triangles round each column in groups, divided where the wall is sharp or another one begins. Each group is a cell
/// of its own when the mesh is made of polyhedra.
fn groups(zone: &Zone, wall: &[V3], solid: impl Fn(u32) -> u32 + Sync) -> Vec<Vec<Vec<u32>>> {
    par::map(zone.around.len(), |c| {
        let mut left = zone.around[c].clone();
        let mut groups = vec![];
        while let Some(t) = left.pop() {
            let mut group = vec![t];
            let mut i = 0;
            while i < group.len() {
                let t = group[i];
                let n = unit(zone.inward(wall, t as usize));
                let beside = |o: u32| {
                    let shared = zone.triangles[o as usize].iter().filter(|p| zone.triangles[t as usize].contains(p)).count();
                    shared == 2 && solid(o) == solid(t) && dot(unit(zone.inward(wall, o as usize)), n) > 0.87
                };
                left.retain(|o| {
                    let with = beside(*o);
                    if with {
                        group.push(*o);
                    }
                    !with
                });
                i += 1;
            }
            groups.push(group);
        }
        groups
    })
}

/// Columns with more layers than any triangle in one of their groups goes on with, and how many are left: the cells above
/// that would have the same face for a top and a bottom, and nothing between.
fn alone(zone: &Zone, groups: &[Vec<Vec<u32>>], mut high: Vec<usize>) -> Vec<(usize, usize)> {
    let old = high.clone();
    loop {
        let lower: Vec<usize> = par::map(high.len(), |c| {
            let others = |t: &u32| zone.triangles[*t as usize].iter().filter(|o| **o as usize != c).map(|o| high[*o as usize]).min().unwrap();
            groups[c].iter().map(|g| g.iter().map(others).max().unwrap()).min().unwrap_or(0).min(high[c])
        });
        if lower == high {
            return (0..high.len()).filter(|c| high[*c] < old[*c]).map(|c| (c, high[c])).collect();
        }
        high = lower;
    }
}

/// Columns whose layers end at a neighbour without any, with a side too skewed for repairs to settle. That is along sharp
/// edges: the cells on both sides of the edge are far apart for a side that low.
fn stubs(zone: &Zone, levels: &[Vec<V3>], share: &[f64]) -> BTreeSet<u32> {
    // The middle of a prism whose three edges may differ in height
    let centre = |t: u32, k: usize| {
        let q = zone.triangles[t as usize].map(|c| [levels[k][c as usize], levels[k + 1][c as usize]]);
        let high = q.map(|[a, b]| dist(a, b));
        let sum: f64 = high.iter().sum();
        (0..3).fold([0.0; 3], |s, i| add(s, mul(add(q[i][0], q[i][1]), 0.125 * (1.0 + high[i] / sum))))
    };
    let mut out = BTreeSet::new();
    for c in (0..share.len() as u32).filter(|c| share[*c as usize] <= 0.0) {
        let around = &zone.around[c as usize];
        for o in around.iter().flat_map(|t| zone.triangles[*t as usize]).filter(|o| share[*o as usize] > 0.0) {
            let both: Vec<u32> = around.iter().copied().filter(|t| zone.triangles[*t as usize].contains(&o)).collect();
            let [s, t] = both[..] else { continue };
            let skewed = (0..levels.len() - 1).any(|k| {
                // As checkMesh has it
                let f = [levels[0][c as usize], levels[k][o as usize], levels[k + 1][o as usize]];
                let (n, m, a) = (cross(sub(f[1], f[0]), sub(f[2], f[0])), mean(f), centre(s, k));
                let d = sub(centre(t, k), a);
                let off = sub(sub(m, a), mul(d, dot(n, sub(m, a)) / (dot(n, d) + 1e-300)));
                let reach = f.iter().map(|p| dot(unit(off), sub(*p, m)).abs()).fold(0.2 * norm(d), f64::max);
                norm(off) > 3.5 * reach
            });
            if skewed {
                out.insert(o);
            }
        }
    }
    out
}

/// Walls with layers that go on, just as flat, as a solid without any: the wall, the solid, and how long the line between
/// them is. The layers cannot slide along such a solid, so they run out before they get there.
pub fn cut_short(surface: &Surface, wish: &Wish) -> Vec<(u32, u32, f64)> {
    let mut found: BTreeMap<(u32, u32), f64> = BTreeMap::new();
    for ((a, b), l) in &surface.edges() {
        let [s, t] = l[..] else { continue };
        let (s, t) = (s.0 as usize, t.0 as usize);
        let on = |t: usize| wish.walls[surface.solid[t] as usize].is_some();
        if on(s) == on(t) || dot(unit(surface.area(s)), unit(surface.area(t))) < 0.866 {
            continue;
        }
        let (wall, other) = if on(s) { (s, t) } else { (t, s) };
        *found.entry((surface.solid[wall], surface.solid[other])).or_default() +=
            dist(surface.points[*a as usize], surface.points[*b as usize]);
    }
    found.into_iter().map(|((w, o), long)| (w, o, long)).collect()
}

/// Without layers the surface is the front itself.
pub fn none(surface: &Surface) -> Front {
    Front {
        points: surface.points.clone(),
        triangles: surface.triangles.clone(),
        from: surface.solid.iter().map(|s| From::Patch(*s)).collect(),
        layers: None,
        rims: HashMap::new(),
    }
}

pub fn grow(surface: &Surface, wish: &Wish, same: Option<(u32, u32)>) -> Result<Front> {
    grow_without(surface, wish, same, &HashSet::new())
}

/// The same with no layers at some of the surface's points.
pub fn grow_without(surface: &Surface, wish: &Wish, same: Option<(u32, u32)>, bare: &HashSet<u32>) -> Result<Front> {
    let tied = same.map(|(a, b)| twins::find(surface, a, b)).transpose()?;
    let exact = tied.as_ref().map(|t| t.exact(surface));
    let surface = exact.as_ref().unwrap_or(surface);
    let edges = surface.edges();
    if let Some(((a, _), l)) = edges.iter().find(|(_, l)| l.len() != 2) {
        let p = surface.points[*a as usize];
        let what = if l.len() < 2 { "is not closed" } else { "touches itself along an edge" };
        return Err(format!("The surface {what} at ({:.6} {:.6} {:.6}); layers cannot grow there", p[0], p[1], p[2]));
    }
    let on = |t: usize| wish.walls[surface.solid[t] as usize].is_some();
    let list: Vec<usize> = (0..surface.triangles.len()).filter(|t| on(*t)).collect();
    if list.is_empty() {
        return Ok(none(surface));
    }
    // Openings, each a surface to slide along
    let solids: BTreeSet<u32> = surface.solid.iter().copied().filter(|s| wish.walls[*s as usize].is_none()).collect();
    let apart: Vec<Surface> = solids
        .iter()
        .map(|s| {
            let mine = |t: &usize| surface.solid[*t] == *s;
            let triangles: Vec<[u32; 3]> =
                (0..surface.triangles.len()).filter(mine).map(|t| surface.triangles[t]).collect();
            Surface {
                points: surface.points.clone(),
                solid: vec![0; triangles.len()],
                triangles,
                names: vec![surface.names[*s as usize].clone()],
            }
        })
        .collect();
    let which: HashMap<u32, usize> = solids.iter().enumerate().map(|(i, s)| (*s, i)).collect();

    let mut column = vec![u32::MAX; surface.points.len()];
    let mut feet: Vec<u32> = vec![];
    let triangles: Vec<[u32; 3]> = list
        .iter()
        .map(|t| {
            surface.triangles[*t].map(|p| {
                if column[p as usize] == u32::MAX {
                    column[p as usize] = feet.len() as u32;
                    feet.push(p);
                }
                column[p as usize]
            })
        })
        .collect();
    let mut around = vec![vec![]; feet.len()];
    for (i, t) in triangles.iter().enumerate() {
        for c in t {
            around[*c as usize].push(i as u32);
        }
    }
    let mut slides: Vec<Vec<usize>> = vec![vec![]; feet.len()];
    for t in (0..surface.triangles.len()).filter(|t| !on(*t)) {
        for p in surface.triangles[t] {
            let c = column[p as usize];
            let o = which[&surface.solid[t]];
            if c != u32::MAX && !slides[c as usize].contains(&o) {
                slides[c as usize].push(o);
            }
        }
    }
    // What each column may even itself out with
    let mut lines: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    let mut rim: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut all: Vec<Vec<u32>> = vec![vec![]; feet.len()];
    for ((a, b), l) in &edges {
        let (s, t) = (l[0].0 as usize, l[1].0 as usize);
        if !on(s) && !on(t) {
            continue;
        }
        let (ca, cb) = (column[*a as usize], column[*b as usize]);
        all[ca as usize].push(cb);
        all[cb as usize].push(ca);
        let sharp = on(s) != on(t) || dot(unit(surface.area(s)), unit(surface.area(t))) < 0.866;
        if on(s) != on(t) {
            rim.insert((*a, *b));
        }
        if sharp {
            lines.entry(ca).or_default().push(cb);
            lines.entry(cb).or_default().push(ca);
        }
    }
    let near: Vec<Vec<u32>> = all
        .into_iter()
        .enumerate()
        .map(|(c, all)| {
            let at = |c: u32| surface.points[feet[c as usize] as usize];
            match lines.get(&(c as u32)).map(Vec::as_slice) {
                None => all,
                Some([a, b]) if slides[c].len() < 2 => {
                    let p = at(c as u32);
                    let straight = dot(unit(sub(at(*a), p)), unit(sub(at(*b), p))) < -0.7;
                    if straight { vec![*a, *b] } else { vec![] }
                }
                _ => vec![],
            }
        })
        .collect();
    let wall: Vec<V3> = feet.iter().map(|p| surface.points[*p as usize]).collect();
    let mut twins = vec![None; feet.len()];
    if let Some(tied) = &tied {
        let which = |s: u32| solids.iter().position(|x| *x == s).unwrap();
        let (leads, follows) = (which(tied.leads), which(tied.follows));
        for (c, p) in feet.iter().enumerate() {
            let Some(other) = tied.of(*p).map(|q| column[q as usize]).filter(|q| *q != u32::MAX) else { continue };
            if slides[c].contains(&follows) {
                twins[c] = Some((other, true));
            } else if slides[c].contains(&leads) {
                twins[c] = Some((other, false));
            }
        }
    }
    let zone = Zone { triangles, around, near, slides, openings: apart.iter().map(Tree::new).collect(), twins, tied };
    // Two columns that answer each other have the smaller of two numbers
    let both = |of: &mut dyn FnMut(usize, usize)| {
        for (c, t) in zone.twins.iter().enumerate() {
            if let Some((leader, true)) = t {
                of(c, *leader as usize);
            }
        }
    };

    // Where walls with different layers meet the fewest go on, and their number grows by one from point to point
    let most = wish.walls.iter().flatten().map(|h| h.count).max().unwrap();
    let hows: Vec<Vec<How>> = zone
        .around
        .iter()
        .map(|l| {
            let own: BTreeSet<u32> = l.iter().map(|t| surface.solid[list[*t as usize]]).collect();
            own.iter().filter_map(|s| wish.walls[*s as usize]).collect()
        })
        .collect();
    let groups = groups(&zone, &wall, |t| surface.solid[list[t as usize]]);
    let mut counts: Vec<usize> = hows.iter().map(|h| h.iter().map(|h| h.count).min().unwrap()).collect();
    if wish.walls.iter().flatten().any(|h| h.count != most) {
        loop {
            let old = counts.clone();
            for t in &zone.triangles {
                let least = t.iter().map(|c| counts[*c as usize]).min().unwrap();
                for c in t {
                    counts[*c as usize] = counts[*c as usize].min(least + 1);
                }
            }
            for (c, n) in alone(&zone, &groups, counts.clone()) {
                counts[c] = n;
            }
            both(&mut |a, b| {
                let least = counts[a].min(counts[b]);
                (counts[a], counts[b]) = (least, least);
            });
            if counts == old {
                break;
            }
        }
    }
    // There the heights go over from those of one wall to those of the other as well. A layer that ends is a wedge next to
    // a whole cell, whose middle lies further to the side of it the thinner they are: so those are to be thick ones
    let (mut first, mut total) = (vec![f64::MAX; feet.len()], vec![f64::MAX; feet.len()]);
    let mut order: Vec<usize> = (0..feet.len()).collect();
    order.sort_by_key(|c| counts[*c]);
    for c in order {
        let n = counts[c];
        for h in hows[c].iter().filter(|h| h.count == n) {
            first[c] = first[c].min(h.first);
            total[c] = total[c].min(h.total);
        }
        if first[c] < f64::MAX {
            continue;
        }
        let mut around: Vec<usize> = zone.around[c].iter().flat_map(|t| zone.triangles[*t as usize]).map(|o| o as usize).collect();
        around.sort_unstable();
        around.dedup();
        let lower: Vec<usize> = around.into_iter().filter(|o| counts[*o] < n).collect();
        let own = hows[c].iter().min_by_key(|h| h.count).unwrap();
        if lower.is_empty() {
            // Fewer than the wall's own, but not for a neighbour: as high in all
            (first[c], total[c]) = (own.first, own.total);
            continue;
        }
        // One of as many steps as are left up to the wall's own number
        let part = 1.0 / (own.count + 1 - n) as f64;
        let mean = |of: &[f64]| lower.iter().map(|o| of[*o]).sum::<f64>() / lower.len() as f64;
        first[c] = mean(&first).powf(1.0 - part) * own.first.powf(part);
        total[c] = mean(&total) * (1.0 - part) + own.total * part;
    }

    both(&mut |a, b| (first[a], total[a]) = (first[b], total[b]));

    // Room up to what lies opposite: two layers and something between them
    let tree = Tree::new(surface);
    let mut share: Vec<f64> = par::map(feet.len(), |c| {
        let normals: Vec<V3> = zone.around[c].iter().map(|t| unit(zone.inward(&wall, *t as usize))).collect();
        let d = away(&normals);
        let least = normals.iter().map(|n| dot(*n, d)).fold(1.0, f64::min).max(0.5);
        let reach = 4.0 * total[c] / least;
        let start = add(wall[c], mul(d, 1e-3 * total[c]));
        match tree.first_between(start, add(wall[c], mul(d, reach))) {
            Some((s, t)) if dot(unit(surface.area(t as usize)), d) > 0.3 => {
                // Something as wide as half a cell has to fit between, or that is no better than having no layers
                let gap = s * reach;
                let own = &zone.around[c];
                let length = mean(own.iter().flat_map(|t| {
                    let q = zone.triangles[*t as usize].map(|c| wall[c as usize]);
                    [[dist(q[0], q[1]), 0.0, 0.0], [dist(q[1], q[2]), 0.0, 0.0], [dist(q[2], q[0]), 0.0, 0.0]]
                }))[0];
                let room = if on(t as usize) { (0.5 * (gap - 0.5 * length)).min(0.35 * gap) } else {
                    // Some room in any case: in an even slot the lengths of the triangles alone would say here yes and
                    // there no, and a wall point without layers among others with ten is a cell of fifty faces
                    (gap - 0.5 * length).max(if gap > 0.25 * length { 0.35 * gap } else { 0.0 })
                };
                let share = room.max(0.0) * least / total[c];
                if share < 0.05 { 0.0 } else { share.min(1.0) }
            }
            _ => 1.0,
        }
    });
    // Neighbours differ little, so that no cell's top is much steeper than its foot
    let even = |share: &mut Vec<f64>| {
        for _ in 0..40 {
            let old = share.clone();
            let mut changed = false;
            for t in &zone.triangles {
                for k in 0..3 {
                    let (a, b) = (t[k] as usize, t[(k + 1) % 3] as usize);
                    for (a, b) in [(a, b), (b, a)] {
                        let most = (old[b] * total[b] + 0.4 * dist(wall[a], wall[b])) / total[a];
                        if share[a] > most * (1.0 + 1e-9) {
                            share[a] = most;
                            changed = true;
                        }
                    }
                }
            }
            both(&mut |a, b| {
                let least = share[a].min(share[b]);
                changed |= share[a] != share[b];
                (share[a], share[b]) = (least, least);
            });
            if !changed {
                break;
            }
        }
    };
    for (c, s) in share.iter_mut().enumerate() {
        if zone.slides[c].iter().any(|o| solids.iter().nth(*o).is_some_and(|s| wish.held[*s as usize])) {
            *s = 0.0;
        }
        if bare.contains(&feet[c]) {
            *s = 0.0;
        }
    }
    even(&mut share);
    let mut kept = Kept { steps: vec![], levels: vec![wall.clone()], sound: 0 };
    let mut last: Vec<f64> = vec![];
    let folded_before = !folds(surface).is_empty();
    // A rough part takes about eighty before all layers fit. Past the limit what still does not is left without any
    let rounds = 300;
    for round in 0.. {
        let steps: Vec<Vec<f64>> = par::map(share.len(), |c| match last.get(c) {
            Some(s) if *s == share[c] => kept.steps[c].clone(),
            _ => {
                let mut list = heights(counts[c], first[c], total[c] * share[c]);
                list.resize(most, 0.0);
                list
            }
        });
        last.clone_from(&share);
        let mut bad = zone.grow(&mut kept, steps);
        let levels = &kept.levels;
        let mut made = None;
        if bad.is_empty() && round < rounds {
            bad = stubs(&zone, levels, &share);
            for c in &bad {
                share[*c as usize] = 0.0;
            }
            let high = (0..share.len()).map(|c| if share[c] > 0.0 { counts[c] } else { 0 }).collect();
            let lower = alone(&zone, &groups, high);
            for (c, n) in &lower {
                if *n == 0 {
                    share[*c] = 0.0;
                } else {
                    counts[*c] = *n;
                }
            }
            if !lower.is_empty() {
                both(&mut |a, b| {
                    let least = counts[a].min(counts[b]);
                    (counts[a], counts[b]) = (least, least);
                });
                even(&mut share);
                last.clear();
                continue;
            }
        }
        if bad.is_empty() {
            let front = close(surface, &zone, levels, &feet, &rim, &on, &wish.held)?;
            let whole = Surface {
                points: front.points.clone(),
                triangles: front.triangles.clone(),
                solid: vec![0; front.triangles.len()],
                names: vec![String::new()],
            };
            let folded = if folded_before { vec![] } else { folds(&whole) };
            for (a, b) in crossing(&whole).into_iter().chain(folded) {
                let of = |t: u32| match front.from[t as usize] {
                    From::Layer(j) => Some(zone.triangles[j as usize]),
                    _ => None,
                };
                let own: Vec<u32> = [a, b].into_iter().filter_map(of).flatten().collect();
                if !own.is_empty() {
                    bad.extend(own);
                    continue;
                }
                // Two of an opening's own triangles: it had to make way for the layers that slide along it beside there
                let at = mean(whole.corners(a as usize));
                let slide = (0..share.len()).filter(|c| share[*c] > 0.0 && !zone.slides[*c].is_empty());
                bad.extend(slide.min_by(|x, y| dist(wall[*x], at).total_cmp(&dist(wall[*y], at))).map(|c| c as u32));
            }
            made = Some(front);
        }
        if bad.is_empty() {
            let mut front = made.unwrap();
            let layers = front.layers.as_mut().unwrap();
            layers.share = share;
            layers.patch = list.iter().map(|t| surface.solid[*t]).collect();
            // Triangles without anything on them are plain wall
            let bare: Vec<bool> =
                layers.triangles.iter().map(|t| t.iter().all(|c| layers.share[*c as usize] <= 0.0)).collect();
            let mut number = vec![u32::MAX; bare.len()];
            let mut n = 0;
            for (i, b) in bare.iter().enumerate() {
                if !b {
                    number[i] = n;
                    n += 1;
                }
            }
            for f in &mut front.from {
                if let From::Layer(j) = f {
                    *f = match number[*j as usize] {
                        u32::MAX => From::Patch(layers.patch[*j as usize]),
                        n => From::Layer(n),
                    };
                }
            }
            let mut keep = bare.iter().map(|b| !b);
            layers.triangles.retain(|_| keep.next().unwrap());
            let mut keep = bare.iter().map(|b| !b);
            layers.patch.retain(|_| keep.next().unwrap());
            return Ok(front);
        }
        if round > 2 * rounds {
            let p = wall[*bad.first().unwrap() as usize];
            return Err(format!(
                "Layers do not fit at ({:.6} {:.6} {:.6}). Make the surface mesh finer there, or the layers thinner",
                p[0], p[1], p[2]
            ));
        }
        for c in &bad {
            let s = &mut share[*c as usize];
            *s = if *s < 0.1 || round > rounds { 0.0 } else { 0.7 * *s };
        }
        even(&mut share);
    }
    unreachable!()
}

/// Points of the openings near enough to the layers' rim for their triangles to make way: as far as it moves and half as
/// far again, and a few triangles more.
fn reached(
    surface: &Surface,
    levels: &[Vec<V3>],
    feet: &[u32],
    rim: &BTreeSet<(u32, u32)>,
    on: &(dyn Fn(usize) -> bool + Sync),
) -> Vec<bool> {
    let mut next: Vec<Vec<u32>> = vec![vec![]; surface.points.len()];
    for t in (0..surface.triangles.len()).filter(|t| !on(*t)) {
        let q = surface.triangles[t];
        for k in 0..3 {
            next[q[k] as usize].push(q[(k + 1) % 3]);
            next[q[(k + 1) % 3] as usize].push(q[k]);
        }
    }
    let long = |a: u32, b: u32| dist(surface.points[a as usize], surface.points[b as usize]);
    let moving: BTreeSet<u32> = rim.iter().flat_map(|e| [e.0, e.1]).collect();
    let mut left = vec![0.0f64; surface.points.len()];
    let mut heap = std::collections::BinaryHeap::new();
    // How much further it may go from each point, the furthest first
    let rank = |x: f64| x.to_bits();
    for (c, p) in feet.iter().enumerate().filter(|(_, p)| moving.contains(p)) {
        let list = &next[*p as usize];
        let edge = list.iter().map(|q| long(*p, *q)).sum::<f64>() / list.len().max(1) as f64;
        left[*p as usize] = 1.5 * dist(levels[levels.len() - 1][c], levels[0][c]) + 4.0 * edge;
        heap.push((rank(left[*p as usize]), *p));
    }
    while let Some((far, p)) = heap.pop() {
        if far != rank(left[p as usize]) {
            continue;
        }
        for q in &next[p as usize] {
            let there = left[p as usize] - long(p, *q);
            if there > left[*q as usize] {
                left[*q as usize] = there;
                heap.push((rank(there), *q));
            }
        }
    }
    left.into_iter().map(|x| x > 0.0).collect()
}

/// The front of the layers with the openings' triangles moved out of their way.
fn close(
    surface: &Surface,
    zone: &Zone,
    levels: &[Vec<V3>],
    feet: &[u32],
    rim: &BTreeSet<(u32, u32)>,
    on: &(dyn Fn(usize) -> bool + Sync),
    held: &[bool],
) -> Result<Front> {
    let mut points = surface.points.clone();
    let mut columns: Vec<Vec<u32>> = feet.iter().map(|p| vec![*p]).collect();
    for level in &levels[1..] {
        for (c, p) in level.iter().enumerate() {
            let below = *columns[c].last().unwrap();
            if points[below as usize] == *p {
                columns[c].push(below);
                continue;
            }
            columns[c].push(points.len() as u32);
            points.push(*p);
        }
    }
    let top = |c: u32| *columns[c as usize].last().unwrap();
    let mut triangles: Vec<[u32; 3]> = zone.triangles.iter().map(|t| t.map(top)).collect();
    let mut from: Vec<From> = (0..triangles.len() as u32).map(From::Layer).collect();

    // Only pieces of opening that the layers reach have to change
    let reached = if zone.tied.is_some() { vec![true; surface.points.len()] } else { reached(surface, levels, feet, rim, on) };
    let mut part = Surface { points: surface.points.clone(), names: surface.names.clone(), ..Default::default() };
    let mut fixed: BTreeSet<(u32, u32)> = BTreeSet::new();
    for t in (0..surface.triangles.len()).filter(|t| !on(*t)) {
        let (q, s) = (surface.triangles[t], surface.solid[t]);
        if held[s as usize] || !q.iter().any(|p| reached[*p as usize]) {
            triangles.push(q);
            from.push(From::Patch(s));
            fixed.extend((0..3).map(|k| (q[k].min(q[(k + 1) % 3]), q[k].max(q[(k + 1) % 3]))));
            continue;
        }
        part.triangles.push(q);
        part.solid.push(s);
    }
    if !rim.is_empty() && !part.triangles.is_empty() {
        let tree = Tree::new(&part);
        let own: Vec<f64> = part
            .triangles
            .iter()
            .map(|t| (0..3).map(|k| dist(part.points[t[k] as usize], part.points[t[(k + 1) % 3] as usize])).sum::<f64>() / 3.0)
            .collect();
        let mut w = Work::new(&part, 30.0);
        if let Some(x) = &zone.tied {
            w.tie(twins::find(surface, x.leads, x.follows)?);
        }
        let lines = w.lines();
        let column: HashMap<u32, usize> = feet.iter().enumerate().map(|(c, p)| (*p, c)).collect();
        let moving: BTreeSet<u32> = rim.iter().flat_map(|e| [e.0, e.1]).collect();
        let still: BTreeSet<u32> = fixed.iter().flat_map(|e| [e.0, e.1]).collect();
        for p in moving.iter().chain(&still) {
            w.hold[*p as usize] = Hold::Corner;
        }
        fixed.extend(rim);
        let reach = own.iter().copied().fold(0.0, f64::max);
        let guide = Guide::new(&tree, lines, reach, |p| tree.nearest(p, f64::MAX).map_or(reach, |x| own[x.0 as usize]));
        let mut finest = f64::MAX;
        for (a, b) in rim {
            finest = finest.min(dist(part.points[*a as usize], part.points[*b as usize]));
        }
        // Moved by the whole of several thin levels at a time
        let mut last = 0;
        for k in 1..levels.len() {
            let far = moving.iter().map(|p| dist(levels[k][column[p]], levels[last][column[p]])).fold(0.0, f64::max);
            if k + 1 < levels.len() && far < 0.3 * finest {
                continue;
            }
            let pieces = (far / (0.3 * finest)).ceil().max(1.0) as usize;
            for s in 1..=pieces {
                let u = s as f64 / pieces as f64;
                for p in &moving {
                    let c = column[p];
                    w.points[*p as usize] = add(mul(levels[last][c], 1.0 - u), mul(levels[k][c], u));
                }
                guide.pass(&mut w, &fixed);
            }
            last = k;
        }
        for _ in 0..3 {
            guide.pass(&mut w, &fixed);
        }
        let mut number: Vec<u32> = vec![u32::MAX; w.points.len()];
        for p in &still {
            number[*p as usize] = *p;
        }
        for p in &moving {
            number[*p as usize] = top(column[p] as u32);
        }
        for t in 0..w.triangles.len() {
            if w.alive[t] {
                triangles.push(w.triangles[t].map(|p| {
                    let n = &mut number[p as usize];
                    if *n == u32::MAX {
                        *n = points.len() as u32;
                        points.push(w.points[p as usize]);
                    }
                    *n
                }));
                from.push(From::Patch(w.solid[t]));
            }
        }
    } else {
        triangles.extend(&part.triangles);
        from.extend(part.solid.iter().map(|s| From::Patch(*s)));
    }
    let layers = Layers { triangles: zone.triangles.clone(), patch: vec![], columns, share: vec![] };
    let mut rims = HashMap::new();
    // Whether each point on top of the layers stands above the wall
    let on_top: BTreeMap<u32, bool> = layers.columns.iter().map(|c| (*c.last().unwrap(), c.last() != c.first())).collect();
    for (t, f) in triangles.iter().zip(&from) {
        if let From::Patch(p) = f {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if let (Some(high), Some(other)) = (on_top.get(&a), on_top.get(&b)) {
                    if !high && !other {
                        continue;
                    }
                    rims.insert((a.min(b), a.max(b)), *p);
                }
            }
        }
    }
    Ok(Front { points, triangles, from, layers: Some(layers), rims })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn levels_that_were_kept_are_those_made_afresh() {
        // A bumpy sheet whose columns get shorter here and there from round to round, as when cells are bad
        let n = 40;
        let at = |i: usize, j: usize| (i * (n + 1) + j) as u32;
        let wall: Vec<V3> = (0..(n + 1) * (n + 1))
            .map(|c| [(c / (n + 1)) as f64, (c % (n + 1)) as f64, ((c * 7919) % 13) as f64 * 0.04])
            .collect();
        let squares = (0..n * n).map(|s| (s / n, s % n));
        let triangles: Vec<[u32; 3]> = squares
            .flat_map(|(i, j)| [[at(i, j), at(i + 1, j + 1), at(i + 1, j)], [at(i, j), at(i, j + 1), at(i + 1, j + 1)]])
            .collect();
        let mut around = vec![vec![]; wall.len()];
        let mut near = vec![vec![]; wall.len()];
        for (i, t) in triangles.iter().enumerate() {
            for k in 0..3 {
                around[t[k] as usize].push(i as u32);
                near[t[k] as usize].push(t[(k + 1) % 3]);
            }
        }
        let zone = Zone { triangles, around, near, twins: vec![None; wall.len()], tied: None, slides: vec![vec![]; wall.len()], openings: vec![] };
        let fresh = || Kept { steps: vec![], levels: vec![wall.clone()], sound: 0 };
        let mut kept = fresh();
        let mut share = vec![1.0; wall.len()];
        let (mut failed, mut passed) = (0, 0);
        for round in 0..30 {
            let steps: Vec<Vec<f64>> = share.iter().map(|s| heights(6, 0.1, 1.6 * s)).collect();
            let mut other = fresh();
            let bad = zone.grow(&mut kept, steps.clone());
            assert_eq!(bad, zone.grow(&mut other, steps), "round {round}");
            assert!(kept.levels == other.levels, "round {round}");
            if bad.is_empty() { passed += 1 } else { failed += 1 }
            for c in bad {
                share[c as usize] *= 0.7;
            }
            share[(round * 271) % wall.len()] *= 0.5;
        }
        assert!(failed > 3 && passed > 3, "{failed} {passed}");
    }
}
