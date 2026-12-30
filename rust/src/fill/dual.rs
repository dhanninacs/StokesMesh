//! Polyhedra: one cell round every point of the tetrahedra, with corners in their middles. In the layers every wall
//! point has a column of cells, with a polygon for a foot. Edges between patches and sharp edges keep their shape: cells
//! are cut along them. Cubes take part like tetrahedra do, so where they are even the cells are cubes again.
//!
//! Some points can stay plain: they get no cell of their own, and what they had is left with the tetrahedra and prisms
//! round them. Such a rest lies within one tetrahedron, so however thin that is no face of the rest is turned over.

use super::assemble::{Parts, PATCH};
use super::core::Core;
use super::layers::{edge, Edge, From, Front};
use super::par;
use super::tets::{Tets, FACE};
use crate::vec3::*;
use std::collections::{BTreeSet, HashMap, HashSet};

/// Triangles round the points of a surface.
struct Fans<'a> {
    triangles: &'a [[u32; 3]],
    /// Across the edge from corner k to the next one: triangle, or none.
    near: Vec<[u32; 3]>,
    start: Vec<u32>,
    list: Vec<u32>,
}

/// What is asked of a triangle where it lies on the wall itself, under any layers.
struct OnWall<'a> {
    /// Its angle at a corner.
    angle: &'a (dyn Fn(u32, usize) -> f64 + Sync),
    place: &'a (dyn Fn(u32) -> V3 + Sync),
}

#[derive(Clone, Copy)]
enum End {
    /// A cut edge: a triangle and the corner it starts from.
    Edge(u32, usize),
    /// The middle of the triangle that this sector shares with the next.
    Middle(u32),
}

/// Part of the triangles round a point, between two cuts, or all of them.
struct Sector {
    triangles: Vec<u32>,
    ends: Option<[End; 2]>,
}

impl<'a> Fans<'a> {
    fn new(triangles: &'a [[u32; 3]], points: usize) -> Fans<'a> {
        let mut edge: Vec<(u32, u32, u32)> = Vec::with_capacity(3 * triangles.len());
        let mut start = vec![0u32; points + 1];
        for (i, t) in triangles.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                edge.push((a.min(b), a.max(b), (3 * i + k) as u32));
                start[t[k] as usize + 1] += 1;
            }
        }
        edge.sort_unstable();
        let mut near = vec![[u32::MAX; 3]; triangles.len()];
        for w in edge.windows(2) {
            if (w[0].0, w[0].1) == (w[1].0, w[1].1) {
                for (e, f) in [(w[0].2, w[1].2), (w[1].2, w[0].2)] {
                    near[e as usize / 3][e as usize % 3] = f / 3;
                }
            }
        }
        for i in 0..points {
            start[i + 1] += start[i];
        }
        let mut next = start.clone();
        let mut list = vec![0; 3 * triangles.len()];
        for (i, t) in triangles.iter().enumerate() {
            for p in t {
                list[next[*p as usize] as usize] = i as u32;
                next[*p as usize] += 1;
            }
        }
        Fans { triangles, near, start, list }
    }

    fn corner(&self, t: u32, p: u32) -> usize {
        self.triangles[t as usize].iter().position(|q| *q == p).unwrap()
    }

    /// The sectors round `p`, their triangles one after the other as seen from outside, against the clock. Every edge
    /// without a triangle behind it counts as cut.
    ///
    /// A sector much wider than half a circle is cut in the middle: its cells would be bent.
    fn round(&self, p: u32, cut: &[[bool; 3]], on: &OnWall) -> Vec<Sector> {
        let own = &self.list[self.start[p as usize] as usize..self.start[p as usize + 1] as usize];
        let is_cut = |t: u32, k: usize| cut[t as usize][k] || self.near[t as usize][k] == u32::MAX;
        let mut left: Vec<u32> = own.to_vec();
        let mut out = vec![];
        // Those that begin at a cut edge first, then what closes on itself
        while !left.is_empty() {
            let i = left.iter().position(|t| is_cut(*t, self.corner(*t, p)));
            let first = left[i.unwrap_or(0)];
            let mut s = Sector { triangles: vec![], ends: None };
            let mut t = first;
            loop {
                s.triangles.push(t);
                left.retain(|x| *x != t);
                // The edge that ends in p
                let k = (self.corner(t, p) + 2) % 3;
                if is_cut(t, k) {
                    s.ends = Some([End::Edge(first, self.corner(first, p)), End::Edge(t, k)]);
                    break;
                }
                t = self.near[t as usize][k];
                if t == first || !left.contains(&t) {
                    break;
                }
            }
            let Some([start, stop]) = s.ends else {
                out.push(s);
                continue;
            };
            let wide: Vec<f64> = s.triangles.iter().map(|t| (on.angle)(*t, self.corner(*t, p))).collect();
            let whole: f64 = wide.iter().sum();
            if whole < 3.5 || s.triangles.len() < 3 {
                out.push(s);
                continue;
            }
            let mut sum = 0.0;
            let mut away = vec![];
            for w in &wide {
                away.push((sum + 0.5 * w - 0.5 * whole).abs());
                sum += w;
            }
            // Of two that are as good, the same one from either side of a shared wall
            let round = |i: usize| ((away[i] * 1e6).round(), (on.place)(s.triangles[i]).map(|x| x as f32));
            let k = (1..wide.len() - 1).min_by(|i, j| round(*i).partial_cmp(&round(*j)).unwrap()).unwrap();
            let middle = End::Middle(s.triangles[k]);
            out.push(Sector { triangles: s.triangles[..=k].to_vec(), ends: Some([start, middle]) });
            out.push(Sector { triangles: s.triangles[k..].to_vec(), ends: Some([middle, stop]) });
        }
        out
    }
}

/// The sectors round every point, and for each corner of each triangle the ones that its two edges there are in: the
/// one that starts at the corner, and the one that ends there.
struct Rounds {
    sectors: Vec<Vec<Sector>>,
    of: Vec<[[u32; 2]; 3]>,
}

impl Rounds {
    fn new(fans: &Fans, cut: &[[bool; 3]], on: &OnWall) -> Rounds {
        let sectors = par::map(fans.start.len() - 1, |p| fans.round(p as u32, cut, on));
        let mut of = vec![[[0; 2]; 3]; fans.triangles.len()];
        for (p, list) in sectors.iter().enumerate() {
            for (i, s) in list.iter().enumerate() {
                for t in &s.triangles {
                    let own = &mut of[*t as usize][fans.corner(*t, p as u32)];
                    match s.ends {
                        Some([End::Middle(m), _]) if m == *t => own[1] = i as u32,
                        Some([_, End::Middle(m)]) if m == *t => own[0] = i as u32,
                        _ => *own = [i as u32; 2],
                    }
                }
            }
        }
        Rounds { sectors, of }
    }
}

/// Middles of the triangles and cut edges of a surface, as points of the new mesh, and of the edges at plain points.
/// Where the surface bends they are put on the curve through its points rather than on the flat triangles, but not
/// beside plain points.
struct Middles {
    centre: Vec<u32>,
    edge: Vec<[u32; 3]>,
}

impl Middles {
    fn new(
        fans: &Fans,
        cut: &[[bool; 3]],
        rounds: &Rounds,
        at: impl Fn(u32) -> V3 + Sync,
        // Where a point of the wall is without its layers, and which triangles are wall. Next to where the layers have run
        // out the wall is as it always was, though its neighbours are lifted
        foot: impl Fn(u32) -> V3 + Sync,
        wall: impl Fn(u32) -> bool + Sync,
        shared: impl Fn(usize) -> bool,
        ends_on: impl Fn(u32, u32) -> bool,
        plain: impl Fn(u32) -> bool + Sync,
        points: &mut Vec<V3>,
    ) -> Middles {
        let mut m = Middles { centre: vec![], edge: vec![[u32::MAX; 3]; fans.triangles.len()] };
        let still = |p: u32| at(p) == foot(p);
        let normal = |t: u32, low: bool| {
            let [a, b, c] = fans.triangles[t as usize].map(|p| if low { foot(p) } else { at(p) });
            cross(sub(b, a), sub(c, a))
        };
        let up: Vec<Vec<V3>> = par::map(rounds.sectors.len(), |p| {
            rounds.sectors[p]
                .iter()
                .map(|s| {
                    let low = wall(s.triangles[0]) && still(p as u32);
                    unit(s.triangles.iter().fold([0.0; 3], |n, t| add(n, unit(normal(*t, low)))))
                })
                .collect()
        });
        let shift = points.len() as u32;
        points.extend(par::map(fans.triangles.len(), |i| {
            let t = fans.triangles[i];
            let flat = mean(t.map(&at));
            if t.iter().any(|p| plain(*p)) {
                return flat;
            }
            // Half of what the tangent planes at the corners say (Boubekeur and Alexa, Phong tessellation, 2008)
            let mut out = flat;
            for k in 0..3 {
                let n = up[t[k] as usize][rounds.of[i][k][0] as usize];
                out = add(out, mul(n, -dot(sub(flat, at(t[k])), n) / 6.0));
            }
            out
        }));
        m.centre = (shift..points.len() as u32).collect();
        // Along a cut edge that runs on smoothly
        let direction = |p: u32, to: u32, low: bool| -> V3 {
            let ahead = unit(sub(at(to), at(p)));
            let mut others: Vec<u32> = vec![];
            for s in &rounds.sectors[p as usize] {
                for e in s.ends.iter().flatten() {
                    let End::Edge(t, k) = e else { continue };
                    let q = fans.triangles[*t as usize];
                    let o = if q[*k] == p { q[(k + 1) % 3] } else { q[*k] };
                    if !others.contains(&o) {
                        others.push(o);
                    }
                }
            }
            match others[..] {
                [a, b] => {
                    let other = if a == to { b } else { a };
                    let back = unit(sub(at(p), if low { foot(other) } else { at(other) }));
                    if dot(ahead, back) > 0.8 { unit(add(ahead, back)) } else { ahead }
                }
                _ => ahead,
            }
        };
        for (i, t) in fans.triangles.iter().enumerate() {
            for k in 0..3 {
                let o = fans.near[i][k];
                let (a, b) = (t[k], t[(k + 1) % 3]);
                let beside = plain(a) || plain(b);
                if (cut[i][k] || o == u32::MAX || beside) && m.edge[i][k] == u32::MAX {
                    let id = points.len() as u32;
                    // On a wall two bodies share the other one has to find the same middle, and it sees other edges here
                    let low = (wall(i as u32) || (o != u32::MAX && wall(o))) && still(a) && still(b);
                    let straight = beside || shared(i) || if o == u32::MAX { ends_on(a, b) } else { shared(o as usize) };
                    let bow = if straight { [0.0; 3] } else { add(direction(a, b, low), direction(b, a, low)) };
                    points.push(add(mul(add(at(a), at(b)), 0.5), mul(bow, dist(at(a), at(b)) / 8.0)));
                    m.edge[i][k] = id;
                    if o != u32::MAX {
                        let j = fans.triangles[o as usize].iter().position(|p| *p == t[(k + 1) % 3]).unwrap();
                        m.edge[o as usize][j] = id;
                    }
                }
            }
        }
        m
    }
    /// The polygon of a sector, `p` being the point it is round.
    fn polygon(&self, fans: &Fans, s: &Sector, p: u32) -> Vec<u32> {
        self.polygon_at(fans, s, p, p)
    }

    /// The same where the point has another number in the mesh than on the surface.
    fn polygon_at(&self, fans: &Fans, s: &Sector, p: u32, point: u32) -> Vec<u32> {
        let mut out = vec![];
        if let Some([first, _]) = s.ends {
            out.push(point);
            if let End::Edge(t, k) = first {
                out.push(self.edge[t as usize][k]);
            }
        }
        for (i, t) in s.triangles.iter().enumerate() {
            out.push(self.centre[*t as usize]);
            // By the middle of an edge to a plain point
            let middle = self.edge[*t as usize][(fans.corner(*t, p) + 2) % 3];
            if middle != u32::MAX && (i + 1 < s.triangles.len() || s.ends.is_none()) {
                out.push(middle);
            }
        }
        if let Some([_, End::Edge(t, k)]) = s.ends {
            out.push(self.edge[t as usize][k]);
        }
        out
    }
}

/// Which way every triangle looks. One that is next to nothing but an edge looks any way: it goes with the triangles
/// round it, those that most look like, or else the one across its middle side. Never with the one across its longest
/// side alone, on which its third corner lies.
fn looks(fans: &Fans, at: impl Fn(usize) -> [V3; 3], group: impl Fn(usize) -> u64, least: f64) -> Vec<V3> {
    let flat = |t: usize| {
        let [a, b, c] = at(t);
        cross(sub(b, a), sub(c, a))
    };
    (0..fans.triangles.len())
        .map(|t| {
            let p = at(t);
            let long = |k: usize| dist(p[k], p[(k + 1) % 3]);
            let mut sides = [0, 1, 2];
            sides.sort_by(|a, b| long(*a).total_cmp(&long(*b)));
            if norm(flat(t)) > 0.02 * long(sides[2]).powi(2) {
                return unit(flat(t));
            }
            let own = |k: &usize| Some(fans.near[t][*k]).filter(|o| *o != u32::MAX && group(t) == group(*o as usize));
            let [short, middle, longest] = sides.map(|k| own(&k).map(|o| unit(flat(o as usize))));
            let alike = |a: Option<V3>, b: Option<V3>| a.zip(b).is_some_and(|(a, b)| dot(a, b) > least);
            let with = if !alike(middle, short) && !alike(middle, longest) && alike(short, longest) { short } else { middle };
            with.unwrap_or(unit(flat(t)))
        })
        .collect()
}

/// Edges that keep their shape: between patches and where the surface turns by more than `angle`.
fn cuts(
    fans: &Fans,
    at: impl Fn(usize) -> [V3; 3],
    group: impl Fn(usize) -> u64,
    also: impl Fn(usize, usize) -> bool,
    angle: f64,
) -> Vec<[bool; 3]> {
    let least = angle.to_radians().cos();
    let looks = looks(fans, at, &group, least);
    let mut cut: Vec<[bool; 3]> = (0..fans.triangles.len())
        .map(|t| {
            [0, 1, 2].map(|k| {
                let o = fans.near[t][k];
                let turns = |o: usize| group(t) != group(o) || dot(looks[t], looks[o]) < least;
                o == u32::MAX || turns(o as usize) || also(t, k)
            })
        })
        .collect();
    // A cut that ends somewhere on a smooth surface divides nothing
    let mut todo: Vec<u32> = (0..fans.start.len() as u32 - 1).collect();
    while let Some(p) = todo.pop() {
        let own = &fans.list[fans.start[p as usize] as usize..fans.start[p as usize + 1] as usize];
        let mut only = None;
        let mut many = 0;
        for t in own {
            // The edges that start and end in p; each inner one is seen from both its triangles
            let k = fans.corner(*t, p);
            for k in [k, (k + 2) % 3] {
                if cut[*t as usize][k] {
                    many += if fans.near[*t as usize][k] == u32::MAX { 2 } else { 1 };
                    only = Some((*t as usize, k));
                }
            }
        }
        if let (2, Some((t, k))) = (many, only) {
            let o = fans.near[t][k];
            if o != u32::MAX {
                let (a, b) = (fans.triangles[t][k], fans.triangles[t][(k + 1) % 3]);
                cut[t][k] = false;
                cut[o as usize][fans.corner(o, b)] = false;
                todo.push(if a == p { b } else { a });
            }
        }
    }
    cut
}

/// How many edges of a surface keep their shape.
#[cfg(test)]
pub fn sharp_edges(triangles: &[[u32; 3]], at: &[V3], angle: f64) -> usize {
    let fans = Fans::new(triangles, at.len());
    let cut = cuts(&fans, |t| triangles[t].map(|p| at[p as usize]), |_| 0, |_, _| false, angle);
    (0..triangles.len()).flat_map(|t| [0, 1, 2].map(|k| (t, k))).filter(|(t, k)| cut[*t][*k] && fans.near[*t][*k] != u32::MAX).count() / 2
}

/// The middles at the top of the layers, which are those of the front. Where a corner has fewer layers, or none, the
/// middles beside it go no higher than it does: the others taper off towards it, and end without a step. `high` is how
/// many layers each column has.
fn run_out(
    front: &Front,
    fans: &Fans,
    wall: &Fans,
    levels: &mut [Middles],
    middles: &mut Middles,
    high: &[usize],
) -> Middles {
    let mut top = Middles { centre: levels[0].centre.clone(), edge: levels[0].edge.clone() };
    let layered = front.from.iter().enumerate().filter_map(|(t, f)| if let From::Layer(j) = f { Some((t, *j as usize)) } else { None });
    for (t, j) in layered {
        let q = wall.triangles[j];
        let least = q.iter().map(|c| high[*c as usize]).min().unwrap();
        if least < levels.len() {
            top.centre[j] = levels[least].centre[j];
            for level in &mut levels[least..] {
                level.centre[j] = top.centre[j];
            }
            middles.centre[t] = top.centre[j];
        } else {
            top.centre[j] = middles.centre[t];
        }
        for e in 0..3 {
            let least = high[q[e] as usize].min(high[q[(e + 1) % 3] as usize]);
            if least == levels.len() {
                top.edge[j][e] = middles.edge[t][e];
                continue;
            }
            top.edge[j][e] = levels[least].edge[j][e];
            for level in &mut levels[least..] {
                level.edge[j][e] = top.edge[j][e];
            }
            // Towards plain wall the layers end, but the front goes on
            if middles.edge[t][e] == u32::MAX {
                continue;
            }
            middles.edge[t][e] = top.edge[j][e];
            let o = fans.near[t][e];
            if o != u32::MAX {
                middles.edge[o as usize][fans.corner(o, fans.triangles[t][(e + 1) % 3])] = top.edge[j][e];
            }
        }
    }
    top
}

/// What a cell is made of.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Of {
    /// All there is round or on a point.
    Point(u32),
    /// What plain points leave of a tetrahedron, or of the prisms over a triangle of the walls.
    Tetrahedron(u32),
    Prism(u32),
}

impl Of {
    /// The points that a cell like this has to do with.
    pub fn points(self, tets: &Tets, front: &Front) -> Vec<u32> {
        match self {
            Of::Point(p) => vec![p],
            Of::Tetrahedron(i) => tets.corners[i as usize].to_vec(),
            Of::Prism(j) => {
                let l = front.layers.as_ref().unwrap();
                l.triangles[j as usize].iter().map(|c| *l.columns[*c as usize].last().unwrap()).collect()
            }
        }
    }
}

/// The part of a triangle that belongs to its plain corners, the same way round. `middle` are those of its edges.
fn part(corner: [u32; 3], plain: [bool; 3], middle: [u32; 3], centre: u32) -> Vec<u32> {
    let mut out = vec![];
    for k in 0..3 {
        if plain[k] {
            out.push(corner[k]);
        } else if plain[(k + 2) % 3] {
            out.push(centre);
        }
        // An edge from one plain point to another has a middle only over layers that keep their cells
        if plain[k] != plain[(k + 1) % 3] || (plain[k] && middle[k] != u32::MAX) {
            out.push(middle[k]);
        }
    }
    out
}

/// The faces of all cells, the new points added to `points`, and what each cell is made of. Those in `plain` are to have no cell of their own: none of them may be on the cubes.
/// Where they are in `above` as well the layers under them keep their cells. Round the points in `even` the corners stay in the
/// middle of their tetrahedra: less flat faces, but the cells there have come out unsound without.
pub fn polyhedra(
    tets: &Tets,
    front: &Front,
    core: Option<&Core>,
    points: &mut Vec<V3>,
    angle: f64,
    shared: &[bool],
    more: &HashSet<Edge>,
    (plain, above, even): (&[bool], &[bool], &[bool]),
) -> (Parts, Vec<Of>) {
    let old = points.len();
    let is_plain = |p: u32| plain[p as usize];
    let n = tets.corners.len();
    let count = front.layers.as_ref().map_or(0, |l| l.columns[0].len() - 1);
    let columns = front.layers.as_ref().map_or(0, |l| l.columns.len());

    let fans = Fans::new(&front.triangles, old);
    let wall = front.layers.as_ref().map(|l| Fans::new(&l.triangles, columns));
    // Sharp edges are those of the wall itself, all the way through the layers
    let mut below: Vec<u32> = (0..old as u32).collect();
    for c in front.layers.iter().flat_map(|l| &l.columns) {
        below[*c.last().unwrap() as usize] = c[0];
    }
    let foot = |p: u32| points[below[p as usize] as usize];
    let group = |t: usize| match front.from[t] {
        From::Patch(p) => p as u64,
        From::Layer(j) => front.layers.as_ref().unwrap().patch[j as usize] as u64,
        From::Core(_) => 1 << 41,
    };
    let both = |t: usize| group(t) < shared.len() as u64 && shared[group(t) as usize];
    let also = |t: usize, k: usize| {
        let q = front.triangles[t];
        both(t) && more.contains(&edge(foot(q[k]), foot(q[(k + 1) % 3])))
    };
    // An opening beside the layers is where it is: under them its triangles would have no room
    let walls: HashSet<u32> = front.layers.iter().flat_map(|l| &l.patch).copied().collect();
    let place = |t: usize| match front.from[t] {
        From::Patch(p) if !walls.contains(&p) => front.triangles[t].map(|p| points[p as usize]),
        _ => front.triangles[t].map(foot),
    };
    let mut cut = cuts(&fans, place, group, also, angle);
    let mut wall_cut = front.layers.as_ref().map(|l| vec![[false; 3]; l.triangles.len()]);
    for (t, f) in front.from.iter().enumerate() {
        if let From::Layer(j) = f {
            wall_cut.as_mut().unwrap()[*j as usize] = cut[t];
        } else if let From::Core(_) = f {
            // But for those that the ground round a body goes on from
            cut[t] = fans.near[t].map(|o| o != u32::MAX && !matches!(front.from[o as usize], From::Core(_)));
        }
    }
    let at: Vec<V3> = points.clone();
    let wide = |p: [V3; 3], k: usize| {
        let (u, v) = (sub(p[(k + 1) % 3], p[k]), sub(p[(k + 2) % 3], p[k]));
        norm(cross(u, v)).atan2(dot(u, v))
    };
    let feet = |j: u32| {
        let l = front.layers.as_ref().unwrap();
        l.triangles[j as usize].map(|c| at[l.columns[c as usize][0] as usize])
    };
    let own = |t: u32| match front.from[t as usize] {
        From::Layer(j) => feet(j),
        _ => front.triangles[t as usize].map(|p| at[p as usize]),
    };
    // The front divides its sectors as the wall below does
    let rounds = Rounds::new(&fans, &cut, &OnWall { angle: &|t, k| wide(own(t), k), place: &|t| mean(own(t)) });
    let on_wall = |t: u32| match front.from[t as usize] {
        From::Patch(p) => walls.contains(&p),
        From::Layer(_) => true,
        From::Core(_) => false,
    };
    let on_foot = |p: u32| at[below[p as usize] as usize];
    let mut middles = Middles::new(&fans, &cut, &rounds, |p| at[p as usize], on_foot, on_wall, both, |_, _| false, is_plain, points);
    // Cells: round the points, then those of the layers, one for each sector so that none is bent round an edge
    let wall_rounds = wall.as_ref().zip(wall_cut.as_ref()).map(|(w, cut)| Rounds::new(w, cut, &OnWall { angle: &|j, k| wide(feet(j), k), place: &|j| mean(feet(j)) }));
    let high = front.layers.as_ref().map_or(vec![], |l| l.high());
    let mut before = vec![0usize; columns + 1];
    if let Some(r) = &wall_rounds {
        for c in 0..columns {
            before[c + 1] = before[c] + r.sectors[c].len();
        }
    }
    // Where a column has no height its cells would be slivers that all end in one point: the cell above it has their room
    let own_point = |c: u32| {
        let column = &front.layers.as_ref().unwrap().columns[c as usize];
        (column[0] == column[count]).then_some(column[0])
    };
    let under = |c: u32, s: usize, k: usize| {
        own_point(c).unwrap_or((old + (before[c as usize] + s) * count + k) as u32)
    };
    let all = old + before[columns] * count;
    // What plain points leave: of tetrahedra, then of the prisms over each triangle of the walls
    let mut rest = vec![u32::MAX; n];
    let mut left: Vec<Of> = vec![];
    for (i, r) in rest.iter_mut().enumerate().filter(|x| tets.corners[x.0].iter().any(|p| is_plain(*p))) {
        *r = (all + left.len()) as u32;
        left.push(Of::Tetrahedron(i as u32));
    }
    let column_plain: Vec<bool> = front.layers.iter().flat_map(|l| &l.columns).map(|c| *c.last().unwrap()).map(|p| is_plain(p) && !above[p as usize]).collect();
    // For each triangle the first of its cells, and how many
    let mut prisms: Vec<(usize, usize)> = vec![];
    for (j, t) in front.layers.iter().flat_map(|l| &l.triangles).enumerate() {
        let many = t.iter().filter(|c| column_plain[**c as usize]).map(|c| high[*c as usize]).max().unwrap_or(0);
        prisms.push((all + left.len(), many));
        left.extend(std::iter::repeat_n(Of::Prism(j as u32), many));
    }
    let total = all + left.len();
    let prism = |j: u32, k: usize| (prisms[j as usize].0 + k) as u32;
    let levels = match (&front.layers, &wall, &wall_cut, &wall_rounds) {
        (Some(l), Some(w), Some(cut), Some(r)) => {
            // Not only `front.rims`: those leave out edges that have no layers over them, beside a triangle that has some
            let beside = front.triangles.iter().zip(&front.from).filter(|x| matches!(x.1, From::Patch(p) if shared[*p as usize]));
            let edges: HashSet<(u32, u32)> =
                beside.flat_map(|(t, _)| [0, 1, 2].map(|k| (t[k].min(t[(k + 1) % 3]), t[k].max(t[(k + 1) % 3])))).collect();
            let ends_on = |a: u32, b: u32| {
                let [a, b] = [a, b].map(|c| *l.columns[c as usize].last().unwrap());
                edges.contains(&(a.min(b), a.max(b)))
            };
            let mut levels: Vec<Middles> = (0..count)
                .map(|k| {
                    let at = &at;
                    move |c: u32| at[l.columns[c as usize][k] as usize]
                })
                .map(|level| Middles::new(w, cut, r, level, level, |_| false, |t| shared[l.patch[t] as usize], ends_on, |c| column_plain[c as usize], points))
                .collect();
            let top = run_out(front, &fans, w, &mut levels, &mut middles, &high);
            levels.push(top);
            levels
        }
        _ => vec![],
    };
    let cubes = points.len() as u32;
    let mut on_cubes: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    if let Some(core) = core {
        points.extend(&core.centres);
        for ([a, b], list, whole) in &core.edges {
            if !whole {
                let ids: Vec<u32> = list.iter().map(|c| cubes + c).collect();
                on_cubes.insert((*b, *a), ids.iter().rev().copied().collect());
                on_cubes.insert((*a, *b), ids);
            }
        }
    }
    let rim = points.len() as u32;
    let halves = rim + core.map_or(0, |c| c.rim.faces.len()) as u32;
    points.extend(core.iter().flat_map(|c| c.rim.faces.iter().chain(&c.rim.halves)));
    let bounds: HashMap<(u32, u32), (u32, u32, u32)> = core
        .iter()
        .flat_map(|c| &c.rim.bounds)
        .map(|([a, b], cube, face, half)| (((*a).min(*b), (*a).max(*b)), (cubes + cube, rim + face, halves + half)))
        .collect();
    let bound = |a: u32, b: u32| bounds.get(&(a.min(b), a.max(b))).copied();
    for (t, q) in front.triangles.iter().enumerate().filter(|_| !bounds.is_empty()) {
        for k in 0..3 {
            if let (From::Patch(_), Some((_, _, half))) = (front.from[t], bound(q[k], q[(k + 1) % 3])) {
                middles.edge[t][k] = half;
            }
        }
    }
    let inside = points.len() as u32;
    // Beside a point without a cell the corner is the top of pyramids too, which need the height the middle gives them. And
    // along an edge, where the cells of the points are divided, flat faces between whole cells are no help
    let divided = |p: u32| rounds.sectors[p as usize].len() > 1;
    points.extend(par::map(n, |i| {
        let own = tets.corners[i];
        let q = own.map(|p| at[p as usize]);
        let along = own.iter().filter(|p| divided(**p)).count() > 1;
        if along || own.iter().any(|p| is_plain(*p) || even[*p as usize]) { mean(q) } else { towards_circumcentre(q, 0.1) }
    }));

    // The middles of what lies between two rests, and of the edges from a plain point to another
    let sorted = |mut t: [u32; 3]| {
        t.sort_unstable();
        t
    };
    let mut centres: HashMap<[u32; 3], u32> = HashMap::new();
    let mut halfway: HashMap<(u32, u32), u32> = HashMap::new();
    if total > all {
        for (t, q) in front.triangles.iter().enumerate().filter(|x| x.1.iter().any(|p| is_plain(*p))) {
            centres.insert(sorted(*q), middles.centre[t]);
            for k in 0..3 {
                let (a, b) = (q[k], q[(k + 1) % 3]);
                if !(is_plain(a) && is_plain(b)) || above[a as usize] || above[b as usize] {
                    halfway.insert((a.min(b), a.max(b)), middles.edge[t][k]);
                }
            }
        }
        for v in tets.corners.iter().zip(&rest).filter(|x| *x.1 != u32::MAX).map(|x| x.0) {
            for f in FACE.map(|f| f.map(|c| v[c])).into_iter().filter(|f| f.iter().any(|p| is_plain(*p))) {
                centres.entry(sorted(f)).or_insert_with(|| {
                    points.push(mean(f.map(|p| at[p as usize])));
                    points.len() as u32 - 1
                });
                for (a, b) in [(f[0], f[1]), (f[1], f[2]), (f[2], f[0])].into_iter().filter(|e| is_plain(e.0) != is_plain(e.1)) {
                    halfway.entry((a.min(b), a.max(b))).or_insert_with(|| {
                        points.push(mul(add(at[a as usize], at[b as usize]), 0.5));
                        points.len() as u32 - 1
                    });
                }
            }
        }
    }
    let half_of = |a: u32, b: u32| halfway.get(&(a.min(b), a.max(b))).copied().unwrap_or(u32::MAX);

    let points_now = &*points;
    let mut parts = Parts::default();
    // Between two points that share an edge: through all tetrahedra round it
    const AROUND: [[usize; 4]; 6] = [[0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2], [1, 2, 0, 3], [1, 3, 2, 0], [2, 3, 0, 1]];
    let end = |t: u32, a: u32, b: u32| -> (u32, Option<u32>) {
        let tri = front.triangles[t as usize];
        let k = (0..3).find(|k| (tri[*k] == a && tri[(k + 1) % 3] == b) || (tri[*k] == b && tri[(k + 1) % 3] == a)).unwrap();
        let m = middles.edge[t as usize][k];
        (middles.centre[t as usize], (m != u32::MAX).then_some(m))
    };
    // What is left of a tetrahedron, over the cells of whole layers and any prisms beside them
    let over = |parts: &mut Parts, f: [u32; 3], j: u32, cell: u32| {
        let l = front.layers.as_ref().unwrap();
        let t = l.triangles[j as usize];
        let centre = centres[&sorted(f)];
        let own = f.map(|p| is_plain(p) && !above[p as usize]);
        let middle = [0, 1, 2].map(|k| half_of(f[k], f[(k + 1) % 3]));
        if own.contains(&true) {
            parts.face(&part(f, own, middle, centre), cell, prism(j, prisms[j as usize].1 - 1));
        }
        for i in (0..3).filter(|i| is_plain(f[*i]) && !own[*i]) {
            let k = (0..3).find(|k| *l.columns[t[*k] as usize].last().unwrap() == f[i]).unwrap();
            let of = wall_rounds.as_ref().unwrap().of[j as usize][k];
            // Where a wide sector is divided in the middle of this triangle each half has a part of its own
            let halves = if of[0] == of[1] {
                vec![(vec![f[i], middle[i], centre, middle[(i + 2) % 3]], of[0])]
            } else {
                // `f` goes round as the wall's triangle does, or the other way
                let same = l.columns[t[(k + 1) % 3] as usize].last() == Some(&f[(i + 1) % 3]);
                let (first, last) = if same { (of[0], of[1]) } else { (of[1], of[0]) };
                vec![(vec![f[i], middle[i], centre], first), (vec![f[i], centre, middle[(i + 2) % 3]], last)]
            };
            for (face, s) in halves {
                parts.face(&face, cell, under(t[k], s as usize, high[t[k] as usize] - 1));
            }
        }
    };
    for part in par::ranges(n, 1024, |r| {
        let mut parts = Parts::default();
        let mut ring: Vec<u32> = vec![];
        for i in r {
            'edge: for e in AROUND {
                let v = tets.corners[i];
                let (a, b) = (v[e[0]], v[e[1]]);
                if is_plain(a) || is_plain(b) {
                    if is_plain(a) != is_plain(b) {
                        let side = |c: u32| centres[&sorted([a, b, c])];
                        let face = [half_of(a, b), side(v[e[2]]), inside + i as u32, side(v[e[3]])];
                        let cell = |p: u32| if is_plain(p) { rest[i] } else { p };
                        parts.face(&face, cell(a), cell(b));
                    }
                    continue 'edge;
                }
                // On from the face opposite `leave`, which is the third point; `turn` goes the other way round
                let walk = |leave: u32, other: u32, ring: &mut Vec<u32>| -> Option<Option<u32>> {
                    let (mut t, mut out, mut stay) = (i, leave, other);
                    loop {
                        let k = tets.corners[t].iter().position(|p| *p == out).unwrap();
                        let next = tets.near[t][k];
                        if next & PATCH != 0 {
                            return Some(Some(next & !PATCH));
                        }
                        if (next as usize) < i {
                            return None;
                        }
                        if is_plain(stay) {
                            ring.push(centres[&sorted([a, b, stay])]);
                        }
                        if next as usize == i {
                            return Some(None);
                        }
                        t = next as usize;
                        ring.push(inside + next);
                        let new = *tets.corners[t].iter().find(|p| **p != a && **p != b && **p != stay).unwrap();
                        out = stay;
                        stay = new;
                    }
                };
                ring.clear();
                ring.push(inside + i as u32);
                let Some(stop) = walk(v[e[2]], v[e[3]], &mut ring) else { continue 'edge };
                if let (Some(t), Some((cube, face, half))) = (stop, bound(a, b)) {
                    // Where the ground round a body goes on from the cubes' sides
                    let mut back = vec![];
                    let Some(Some(s)) = walk(v[e[3]], v[e[2]], &mut back) else { continue 'edge };
                    match front.from[t as usize] {
                        From::Core(_) => ring.extend([cube, face, half, middles.centre[s as usize]]),
                        _ => ring.extend([middles.centre[t as usize], half, face, cube]),
                    }
                    ring.extend(back.iter().rev());
                } else if let Some(t) = stop {
                    if let From::Core(q) = front.from[t as usize] {
                        // On through the cubes, or only the one that two triangles of its side belong to
                        let mut back = vec![];
                        if walk(v[e[3]], v[e[2]], &mut back).is_none() {
                            continue 'edge;
                        }
                        match on_cubes.get(&(a, b)) {
                            Some(list) => ring.extend(list),
                            None => ring.push(cubes + core.unwrap().cell[q as usize]),
                        }
                        ring.extend(back.iter().rev());
                        parts.face(&ring, a, b);
                        continue 'edge;
                    }
                    let (m, half) = end(t, a, b);
                    let mut back = vec![];
                    let Some(Some(s)) = walk(v[e[3]], v[e[2]], &mut back) else { continue 'edge };
                    if let Some(half) = half {
                        // Round an outer edge the face is bent like the cells: cut it along the middle
                        let first = end(s, a, b).0;
                        let list: Vec<u32> = back.iter().rev().chain(&ring).copied().collect();
                        let axis = unit(sub(at[b as usize], at[a as usize]));
                        let from = |q: u32| {
                            let d = sub(points_now[q as usize], points_now[half as usize]);
                            sub(d, mul(axis, dot(d, axis)))
                        };
                        let x = unit(from(first));
                        let y = cross(axis, x);
                        let angle = |q: u32| {
                            let d = from(q);
                            dot(d, y).atan2(dot(d, x)).rem_euclid(std::f64::consts::TAU)
                        };
                        let whole = angle(m);
                        if whole > 3.5 {
                            let away = |q: u32| (angle(q) - 0.5 * whole).abs();
                            let k = (0..list.len()).min_by(|i, j| away(list[*i]).total_cmp(&away(list[*j]))).unwrap();
                            let low: Vec<u32> = [half, first].into_iter().chain(list[..=k].iter().copied()).collect();
                            let high: Vec<u32> = std::iter::once(half).chain(list[k..].iter().copied()).chain([m]).collect();
                            parts.face(&low, a, b);
                            parts.face(&high, a, b);
                            continue 'edge;
                        }
                    }
                    ring.push(m);
                    ring.extend(half);
                    ring.push(end(s, a, b).0);
                    ring.extend(back.iter().rev());
                }
                parts.face(&ring, a, b);
            }
            if rest[i] == u32::MAX {
                continue;
            }
            for (k, f) in FACE.iter().enumerate() {
                let (f, o) = (f.map(|c| tets.corners[i][c]), tets.near[i][k]);
                if !f.iter().any(|p| is_plain(*p)) || (o & PATCH == 0 && (o as usize) < i) {
                    continue;
                }
                let into = match (o & PATCH != 0).then(|| front.from[(o & !PATCH) as usize]) {
                    None => rest[o as usize],
                    Some(From::Patch(p)) => PATCH | p,
                    Some(From::Layer(j)) if f.iter().any(|p| is_plain(*p) && above[*p as usize]) => {
                        over(&mut parts, f, j, rest[i]);
                        continue;
                    }
                    Some(From::Layer(j)) if prisms[j as usize].1 > 0 => prism(j, prisms[j as usize].1 - 1),
                    Some(From::Layer(j)) => PATCH | front.layers.as_ref().unwrap().patch[j as usize],
                    Some(From::Core(_)) => unreachable!("a plain point on the cubes"),
                };
                let middle = [0, 1, 2].map(|k| half_of(f[k], f[(k + 1) % 3]));
                parts.face(&part(f, f.map(is_plain), middle, centres[&sorted(f)]), rest[i], into);
            }
        }
        parts
    }) {
        parts.append(part);
    }
    for ([a, b], list, whole) in core.iter().flat_map(|c| &c.edges) {
        if *whole {
            parts.face(&list.iter().map(|c| cubes + c).collect::<Vec<u32>>(), *a, *b);
        }
    }
    // At the sides of a box that the cubes go up to
    for ([a, b], list, [first, last], half) in core.iter().flat_map(|c| &c.rim.edges) {
        let mut ring = vec![rim + first];
        ring.extend(list.iter().map(|c| cubes + c));
        ring.push(rim + last);
        ring.extend(half.map(|h| halves + h));
        parts.face(&ring, *a, *b);
    }
    for (p, patch, faces, ends) in core.iter().flat_map(|c| &c.rim.points) {
        let mut ring: Vec<u32> = faces.iter().map(|f| rim + f).collect();
        if let Some([before, after]) = ends {
            if faces.len() > 2 {
                // Three quarters of the way round: in two
                parts.face(&[halves + before, ring[0], ring[1], *p], *p, PATCH | patch);
                ring.remove(0);
            } else {
                ring.insert(0, halves + before);
            }
            ring.extend([halves + after, *p]);
        }
        parts.face(&ring, *p, PATCH | patch);
    }
    // On the boundary and towards layers
    let mut edge_points: Vec<u32> = front.triangles.iter().flatten().copied().collect();
    edge_points.sort_unstable();
    edge_points.dedup();
    edge_points.retain(|p| !is_plain(*p));
    for p in edge_points {
        for s in &rounds.sectors[p as usize] {
            let into = match front.from[s.triangles[0] as usize] {
                From::Patch(q) => PATCH | q,
                From::Core(_) => continue,
                From::Layer(j) => {
                    let l = front.layers.as_ref().unwrap();
                    if below[p as usize] == p {
                        parts.face(&middles.polygon(&fans, s, p), p, PATCH | l.patch[j as usize]);
                        continue;
                    }
                    let t = l.triangles[j as usize];
                    let k = (0..3).find(|k| *l.columns[t[*k] as usize].last().unwrap() == p).unwrap();
                    let shared = matches!(s.ends, Some([End::Middle(_), _])) as usize;
                    under(t[k], wall_rounds.as_ref().unwrap().of[j as usize][k][shared] as usize, high[t[k] as usize] - 1)
                }
            };
            parts.face(&middles.polygon(&fans, s, p), p, into);
        }
    }
    let (Some(l), Some(w), Some(wall_cut), Some(r)) = (&front.layers, &wall, &wall_cut, &wall_rounds) else {
        let (parts, new) = split(parts, total, points, &rounds, |p| p);
        let of = (0..old as u32).map(Of::Point).chain(left).chain(new.into_iter().map(Of::Point)).collect();
        return (unbent(parts, points, old), of);
    };

    for c in (0..columns as u32).filter(|c| own_point(*c).is_none() && !column_plain[*c as usize]) {
        let sectors = &r.sectors[c as usize];
        for (k, level) in levels.iter().enumerate().take(high[c as usize]) {
            for (i, s) in sectors.iter().enumerate() {
                let into = if k == 0 { PATCH | l.patch[s.triangles[0] as usize] } else { under(c, i, k - 1) };
                parts.face(&level.polygon_at(w, s, c, l.columns[c as usize][k]), under(c, i, k), into);
            }
        }
        // Where the layers end on an opening: half an edge to either side
        for (i, s) in sectors.iter().enumerate() {
            let Some(ends) = s.ends else { continue };
            // Between the two halves of a wide sector
            if let End::Middle(t) = ends[1] {
                let own = &l.columns[c as usize];
                for k in 0..high[c as usize] {
                    let m = |k: usize| levels[k].centre[t as usize];
                    parts.face(&[m(k + 1), own[k + 1], own[k], m(k)], under(c, i, k), under(c, i + 1, k));
                }
            }
            let [(t0, k0), (t1, k1)] = ends.map(|e| if let End::Edge(t, k) = e { (t, k) } else { (u32::MAX, 0) });
            let rim = |t: u32, k: usize| (t != u32::MAX && w.near[t as usize][k] == u32::MAX).then_some(()).and_then(|_| {
                let q = w.triangles[t as usize];
                let [a, b] = [q[k], q[(k + 1) % 3]].map(|c| *l.columns[c as usize].last().unwrap());
                front.rim(a, b)
            });
            let own = &l.columns[c as usize];
            let (first, last) = (rim(t0, k0), rim(t1, k1));
            for k in 0..high[c as usize] {
                let m0 = |k: usize| levels[k].edge[t0 as usize][k0];
                let m1 = |k: usize| levels[k].edge[t1 as usize][k1];
                match (first, last) {
                    (Some(p), Some(q)) if p == q => parts.face(
                        &[m1(k + 1), own[k + 1], m0(k + 1), m0(k), own[k], m1(k)],
                        under(c, i, k),
                        PATCH | p,
                    ),
                    _ => {
                        if let Some(p) = first {
                            parts.face(&[own[k + 1], m0(k + 1), m0(k), own[k]], under(c, i, k), PATCH | p);
                        }
                        if let Some(p) = last {
                            parts.face(&[m1(k + 1), own[k + 1], own[k], m1(k)], under(c, i, k), PATCH | p);
                        }
                    }
                }
            }
        }
    }
    for (j, t) in w.triangles.iter().enumerate() {
        for k in 0..prisms[j].1 {
            let into = if k == 0 { PATCH | l.patch[j] } else { prism(j as u32, k - 1) };
            let bare = t.map(|c| column_plain[c as usize]);
            let middle = [0, 1, 2].map(|e| if bare[e] && bare[(e + 1) % 3] { u32::MAX } else { levels[k].edge[j][e] });
            let floor = part(t.map(|c| l.columns[c as usize][k]), bare, middle, levels[k].centre[j]);
            parts.face(&floor, prism(j as u32, k), into);
        }
        for e in 0..3 {
            let (a, b) = (t[e], t[(e + 1) % 3]);
            let o = w.near[j][e];
            if o != u32::MAX && a > b {
                continue;
            }
            // The sectors on both sides of the edge, at both its ends
            let own = [r.of[j][e][0] as usize, r.of[j][(e + 1) % 3][1] as usize];
            for k in 0..count {
                let (low, high) = (&levels[k], &levels[k + 1]);
                let m = [low, high].map(|l| l.edge[j][e]);
                let c = [low, high].map(|l| l.centre[j]);
                let bare = [a, b].map(|c| column_plain[c as usize]);
                if bare != [false; 2] {
                    let [p, q] = [a, b].map(|c| [l.columns[c as usize][k], l.columns[c as usize][k + 1]]);
                    let j = j as u32;
                    let whole = [q[0], p[0], p[1], q[1]];
                    let ends = [[m[0], p[0], p[1], m[1]], [q[0], m[0], m[1], q[1]]];
                    // Between a cell of the one point and what the other leaves, on this triangle and the next
                    let cell = |s: usize, tri: u32, i: usize| if bare[i] { prism(tri, k) } else { under([a, b][i], s, k) };
                    if bare != [true; 2] {
                        parts.face(&[m[1], c[1], c[0], m[0]], cell(own[0], j, 0), cell(own[1], j, 1));
                    }
                    if o == u32::MAX {
                        let rim = front.rim(*l.columns[a as usize].last().unwrap(), *l.columns[b as usize].last().unwrap());
                        if let Some(r) = rim {
                            let face = if bare == [true; 2] { whole } else { ends[bare[1] as usize] };
                            parts.face(&face, prism(j, k), PATCH | r);
                        }
                        continue;
                    }
                    if bare == [true; 2] {
                        parts.face(&whole, prism(j, k), prism(o, k));
                        continue;
                    }
                    let f = [low, high].map(|l| l.centre[o as usize]);
                    let i = w.corner(o, b);
                    let other = [r.of[o as usize][(i + 1) % 3][1] as usize, r.of[o as usize][i][0] as usize];
                    parts.face(&[f[1], m[1], m[0], f[0]], cell(other[0], o, 0), cell(other[1], o, 1));
                    for i in (0..2).filter(|i| bare[*i] || wall_cut[j as usize][e]) {
                        parts.face(&ends[i], cell(own[i], j, i), cell(other[i], o, i));
                    }
                    continue;
                }
                if o == u32::MAX {
                    parts.face(&[m[1], c[1], c[0], m[0]], under(a, own[0], k), under(b, own[1], k));
                    continue;
                }
                let f = [low, high].map(|l| l.centre[o as usize]);
                if !wall_cut[j][e] {
                    // By the middle of an edge to a point above that has no cell
                    let between = if m[1] == u32::MAX { c[1] } else { m[1] };
                    parts.face(&[f[1], between, c[1], c[0], f[0]], under(a, own[0], k), under(b, own[1], k));
                    continue;
                }
                let i = w.corner(o, b);
                let other = [r.of[o as usize][(i + 1) % 3][1] as usize, r.of[o as usize][i][0] as usize];
                parts.face(&[m[1], c[1], c[0], m[0]], under(a, own[0], k), under(b, own[1], k));
                parts.face(&[f[1], m[1], m[0], f[0]], under(a, other[0], k), under(b, other[1], k));
                // Between the two sectors at each end
                for (p, own, other, turn) in [(a, own[0], other[0], false), (b, own[1], other[1], true)] {
                    let q = [l.columns[p as usize][k], l.columns[p as usize][k + 1]];
                    let face = if turn { [q[0], m[0], m[1], q[1]] } else { [m[0], q[0], q[1], m[1]] };
                    parts.face(&face, under(p, own, k), under(p, other, k));
                }
            }
        }
    }
    // Low columns with cells that came out bent, as beside those without layers: the cell above has their room too
    let mut joined: HashMap<u32, u32> = HashMap::new();
    let mut feet: HashMap<u32, u32> = HashMap::new();
    let cell_of = |c: u32, s: usize| (before[c as usize] + s) * count;
    let bent = bent(&parts, points, old..all);
    for c in (0..columns as u32).filter(|c| !column_plain[*c as usize]) {
        let own = old + cell_of(c, 0)..old + cell_of(c, 0) + r.sectors[c as usize].len() * count;
        if l.share[c as usize] < 0.2 && bent[own.start - old..own.end - old].contains(&true) {
            let top = *l.columns[c as usize].last().unwrap();
            joined.extend(own.map(|i| (i as u32, top)));
            feet.insert(top, l.columns[c as usize][0]);
        }
    }
    // A column with one layer more than all those round it ends in a cell with a floor and a roof but no sides
    let mut faces = vec![0u8; all - old];
    for c in parts.sides.iter().flat_map(|s| [s.0, s.1]).map(|c| c as usize).filter(|c| (old..all).contains(c)) {
        faces[c - old] = faces[c - old].saturating_add(1);
    }
    for c in (0..columns as u32).filter(|c| high[*c as usize] > 0 && !column_plain[*c as usize]) {
        let column = &l.columns[c as usize];
        let (top, k) = (*column.last().unwrap(), high[c as usize] - 1);
        for i in (0..r.sectors[c as usize].len()).map(|s| cell_of(c, s) + k).filter(|i| faces[*i] < 4) {
            if joined.insert((old + i) as u32, top).is_none() {
                feet.insert(top, column[k]);
            }
        }
    }
    let parts = join(parts, &joined);
    let (parts, new) = split(parts, total, points, &rounds, |p| feet.get(&p).copied().unwrap_or(p));
    let mut of: Vec<Of> = (0..old as u32).map(Of::Point).collect();
    for (c, column) in l.columns.iter().enumerate() {
        of.extend(std::iter::repeat_n(Of::Point(*column.last().unwrap()), r.sectors[c].len() * count));
    }
    of.extend(left);
    of.extend(new.into_iter().map(Of::Point));
    (unbent(parts, points, old), of)
}

/// Faces on the boundary that are far from flat, cut into triangles from their point of the surface, one of the first
/// `old`: those lie on the surface's own triangles, so both sides of a wall get the same.
pub fn unbent(parts: Parts, points: &[V3], old: usize) -> Parts {
    let mut out = Parts::default();
    for (f, (from, into)) in parts.sides.iter().enumerate() {
        let k = parts.corners(f);
        if into & PATCH != 0 && k.len() > 3 && (k[0] as usize) < old {
            let (c, a) = crate::mesh::face_geometry(points, k);
            let off = |p: &u32| dot(unit(a), sub(points[*p as usize], c)).abs();
            if k.iter().any(|p| off(p) > 0.1 * norm(a).sqrt()) {
                k[1..].windows(2).for_each(|e| out.face(&[k[0], e[0], e[1]], *from, *into));
                continue;
            }
        }
        out.face(k, *from, *into);
    }
    out
}

/// Which of these cells have faces that point into them.
fn bent(parts: &Parts, points: &[V3], cells: std::ops::Range<usize>) -> Vec<bool> {
    let own = |c: u32| cells.contains(&(c as usize)).then(|| c as usize - cells.start);
    let mut start = vec![0u32; cells.len() + 1];
    for c in parts.sides.iter().flat_map(|s| [s.0, s.1]).filter_map(own) {
        start[c + 1] += 1;
    }
    for i in 0..cells.len() {
        start[i + 1] += start[i];
    }
    let mut next = start.clone();
    let mut faces = vec![(0, false); start[cells.len()] as usize];
    for (f, (from, into)) in parts.sides.iter().enumerate() {
        for (c, out) in [(from, true), (into, false)] {
            if let Some(c) = own(*c) {
                faces[next[c] as usize] = (f, out);
                next[c] += 1;
            }
        }
    }
    par::map(cells.len(), |c| {
        let faces = &faces[start[c] as usize..start[c + 1] as usize];
        let shape: Vec<(V3, V3)> = faces
            .iter()
            .map(|(f, out)| {
                let (m, a) = crate::mesh::face_geometry(points, parts.corners(*f));
                (m, if *out { a } else { mul(a, -1.0) })
            })
            .collect();
        !shape.is_empty() && depth(&shape) <= 0.0
    })
}

/// The faces left when some cells go into others. A face with the same cell on both sides is none.
fn join(parts: Parts, into: &HashMap<u32, u32>) -> Parts {
    let mut out = Parts::default();
    for (f, (a, b)) in parts.sides.iter().enumerate() {
        let (a, b) = [a, b].map(|c| into.get(c).copied().unwrap_or(*c)).into();
        if a != b {
            out.face(parts.corners(f), a, b);
        }
    }
    out
}

/// How far a cell's middle, as OpenFOAM finds it, is in front of the nearest of its faces, to the cell's size.
pub fn depth(faces: &[(V3, V3)]) -> f64 {
    let (volume, deep) = room(faces);
    if volume <= 0.0 { f64::MIN } else { deep / volume.cbrt() }
}

/// A cell's volume, and how far its middle, as OpenFOAM finds it, is in front of the nearest of its faces.
fn room(faces: &[(V3, V3)]) -> (f64, f64) {
    let rough = mean(faces.iter().map(|s| s.0));
    let (mut volume, mut middle) = (0.0, [0.0; 3]);
    for (c, a) in faces {
        let v = dot(*a, sub(*c, rough)) / 3.0;
        volume += v;
        middle = add(middle, mul(add(mul(*c, 0.75), mul(rough, 0.25)), v));
    }
    if volume <= 0.0 {
        return (volume, f64::MIN);
    }
    let middle = mul(middle, 1.0 / volume);
    let deep = faces.iter().map(|(c, a)| dot(unit(*a), sub(*c, middle))).fold(f64::MAX, f64::min);
    (volume, deep)
}

/// A face of a cell that is being divided, its corners as seen from outside the cell.
#[derive(Clone)]
struct Side {
    corners: Vec<u32>,
    shape: (V3, V3),
    /// The face it is, or the wall between two pieces, and whether that points out of here.
    from: (Origin, bool),
}

#[derive(Clone, Copy, PartialEq)]
enum Origin {
    Face(u32),
    Wall(u32),
}

/// A cut through a cell: which faces are on its second side, the corners of the wall as seen from the first, and how
/// deep the middles of the two pieces are in them.
struct Cut {
    second: Vec<bool>,
    wall: Vec<u32>,
    depth: [f64; 2],
}

/// A cell as faces with a common point, and which of them meet at each edge that does not end there.
struct Bent<'a> {
    points: &'a [V3],
    apex: u32,
    sides: &'a [Side],
    volume: f64,
    /// Both ends, as the first of the two faces has them.
    edges: Vec<(u32, u32, usize, usize)>,
}

impl<'a> Bent<'a> {
    fn new(points: &'a [V3], apex: u32, sides: &'a [Side]) -> Bent<'a> {
        let mut open: HashMap<(u32, u32), usize> = HashMap::new();
        let mut edges = vec![];
        for (k, s) in sides.iter().enumerate() {
            for j in 0..s.corners.len() {
                let (a, b) = (s.corners[j], s.corners[(j + 1) % s.corners.len()]);
                if a == apex || b == apex {
                    continue;
                }
                match open.remove(&(b, a)) {
                    Some(o) => edges.push((b, a, o, k)),
                    None => {
                        open.insert((a, b), k);
                    }
                }
            }
        }
        let (volume, _) = room(&sides.iter().map(|s| s.shape).collect::<Vec<_>>());
        Bent { points, apex, sides, volume, edges }
    }

    /// The cut between these faces and the others. None unless its edges make one line, from an edge of the part to
    /// another, that a single face can close.
    fn cut(&self, second: Vec<bool>) -> Option<Cut> {
        // On from each corner of the line, the first side to the left
        let mut line: Vec<(u32, u32)> = vec![];
        for (a, b, s, t) in &self.edges {
            match (second[*s], second[*t]) {
                (false, true) => line.push((*b, *a)),
                (true, false) => line.push((*a, *b)),
                _ => {}
            }
        }
        let first = line.iter().position(|e| line.iter().all(|o| o.1 != e.0))?;
        let mut wall = vec![self.apex, line[first].0];
        while let Some(e) = line.iter().find(|e| e.0 == *wall.last().unwrap()) {
            if wall.len() > line.len() + 1 {
                return None;
            }
            wall.push(e.1);
        }
        if wall.len() != line.len() + 2 {
            return None;
        }
        let (c, a) = crate::mesh::face_geometry(self.points, &wall);
        // A wall that winds up and down along the edges there are is no better than the bend it takes away
        let flat = norm(a) / crate::improve::surface(|| wall.iter().map(|p| self.points[*p as usize])).max(1e-300);
        let depth = [false, true].map(|side| {
            let mut shape: Vec<(V3, V3)> = self.sides.iter().zip(&second).filter(|x| *x.1 == side).map(|x| x.0.shape).collect();
            shape.push((c, if side { mul(a, -1.0) } else { a }));
            // Three bent faces can close a volume, but OpenFOAM wants four
            let (volume, deep) = room(&shape);
            // Nor is a sliver of the cell a piece, or one without ends, for which one face folds back on itself
            let seen = shape.iter().fold([0.0; 3], |s, x| add(s, x.1.map(f64::abs)));
            let ends = seen.iter().all(|s| *s > 1e-3 * seen.iter().sum::<f64>());
            let deep = deep / volume.cbrt();
            if shape.len() < 4 || !ends || volume < 0.03 * self.volume || flat < 0.3 { f64::MIN } else { deep * (flat / 0.8).min(1.0) }
        });
        Some(Cut { second, wall, depth })
    }

    /// Cuts along planes through the point, between each two of the faces that lie on the part, and the best of those
    /// with single faces put on their other side for as long as that helps.
    fn cuts(&self, worth: impl Fn(&Cut) -> f64) -> Option<Cut> {
        let home = self.points[self.apex as usize];
        let heads: Vec<usize> = (0..self.sides.len()).filter(|k| self.sides[*k].corners.contains(&self.apex)).take(6).collect();
        let mut best: Option<(Cut, [usize; 2])> = None;
        for (i, a) in heads.iter().enumerate() {
            for b in &heads[i + 1..] {
                let [u, v] = [a, b].map(|k| unit(mul(self.sides[*k].shape.1, -1.0)));
                let [between, across] = [unit(add(u, v)), unit(sub(u, v))];
                for turn in -4..=4 {
                    let turn = 0.17 * turn as f64;
                    let n = add(mul(across, turn.cos()), mul(between, turn.sin()));
                    let second = (0..self.sides.len())
                        .map(|k| k == *b || (k != *a && dot(sub(self.sides[k].shape.0, home), n) < 0.0))
                        .collect();
                    let Some(cut) = self.cut(second) else { continue };
                    if best.as_ref().is_none_or(|x| worth(&cut) > worth(&x.0)) {
                        best = Some((cut, [*a, *b]));
                    }
                }
            }
        }
        let (mut best, held) = best?;
        for _ in 0..self.sides.len() {
            let beside: BTreeSet<usize> =
                self.edges.iter().filter(|e| best.second[e.2] != best.second[e.3]).flat_map(|e| [e.2, e.3]).collect();
            let other = beside.into_iter().filter(|k| !held.contains(k)).filter_map(|k| {
                let mut second = best.second.clone();
                second[k] = !second[k];
                self.cut(second)
            });
            match other.max_by(|a, b| worth(a).total_cmp(&worth(b))) {
                Some(c) if worth(&c) > worth(&best) + 1e-3 => best = c,
                _ => break,
            }
        }
        Some(best)
    }
}

/// The pieces of a cell and the walls between them, each with the pieces it points out of and into. None if it is best
/// left whole.
type Pieces = (Vec<Vec<Side>>, Vec<Vec<u32>>);

fn pieces(points: &[V3], apex: u32, sides: Vec<Side>, whole: f64) -> Option<Pieces> {
    // What is only a little better is left to the repairs: they do better with fewer cells
    let least = whole.max(0.03);
    let apart = |sides: &[Side], cut: &Cut, wall: u32| {
        let shape = crate::mesh::face_geometry(points, &cut.wall);
        [false, true].map(|second| {
            let mut own: Vec<Side> = sides.iter().zip(&cut.second).filter(|x| *x.1 == second).map(|x| x.0.clone()).collect();
            let (mut corners, mut shape) = (cut.wall.clone(), shape);
            if second {
                corners[1..].reverse();
                shape.1 = mul(shape.1, -1.0);
            }
            own.push(Side { corners, shape, from: (Origin::Wall(wall), !second) });
            own
        })
    };
    let bent = Bent::new(points, apex, &sides);
    let once = bent.cuts(|c| c.depth[0].min(c.depth[1]));
    let one = once.as_ref().map_or(f64::MIN, |c| c.depth[0].min(c.depth[1]));
    if one > least.max(0.1) {
        let c = once.unwrap();
        return Some((apart(&sides, &c, 0).into(), vec![c.wall]));
    }
    // Where three sides or more meet one sound piece may leave another that has to be cut once more
    if let Some(c) = bent.cuts(|c| c.depth[0].max(c.depth[1]).min(0.15) + 0.01 * c.depth[0].min(c.depth[1]).max(-1.0)) {
        let [a, b] = apart(&sides, &c, 0);
        let (sound, rest) = if c.depth[0] > c.depth[1] { (a, b) } else { (b, a) };
        if let Some(d) = Bent::new(points, apex, &rest).cuts(|c| c.depth[0].min(c.depth[1])) {
            let both = d.depth[0].min(d.depth[1]).min(c.depth[0].max(c.depth[1]));
            if both > least.max(one) {
                let [x, y] = apart(&rest, &d, 1);
                return Some((vec![sound, x, y], vec![c.wall, d.wall]));
            }
        }
    }
    let c = once.filter(|_| one > least)?;
    Some((apart(&sides, &c, 0).into(), vec![c.wall]))
}

/// Cells that wrap round an outer corner of the part, divided along it by faces from the corner's point. Only where that
/// is better. `at` is the point on the part that a cell belongs to. With the faces comes the old cell that each new one
/// is from.
fn split(mut parts: Parts, cells: usize, points: &[V3], rounds: &Rounds, at: impl Fn(u32) -> u32 + Sync) -> (Parts, Vec<u32>) {
    let mut slot: HashMap<u32, usize> = HashMap::new();
    let mut order: Vec<u32> = vec![];
    for (p, _) in rounds.sectors.iter().enumerate().filter(|x| x.1.len() > 1) {
        slot.insert(p as u32, order.len());
        order.push(p as u32);
    }
    let mut lists: Vec<Vec<(u32, bool)>> = vec![vec![]; order.len()];
    for (f, (from, into)) in parts.sides.iter().enumerate() {
        for (c, out) in [(from, true), (into, false)] {
            if let Some(i) = slot.get(c) {
                lists[*i].push((f as u32, out));
            }
        }
    }
    let made = par::map(order.len(), |i| {
        let sides: Vec<Side> = lists[i]
            .iter()
            .map(|(f, out)| {
                let mut corners = parts.corners(*f as usize).to_vec();
                let (c, a) = crate::mesh::face_geometry(points, &corners);
                if !out {
                    corners.reverse();
                }
                Side { corners, shape: (c, if *out { a } else { mul(a, -1.0) }), from: (Origin::Face(*f), *out) }
            })
            .collect();
        let whole = depth(&sides.iter().map(|s| s.shape).collect::<Vec<_>>());
        if whole > 0.2 { None } else { pieces(points, at(order[i]), sides, whole) }
    });
    let mut new: Vec<u32> = vec![];
    for (p, (list, walls)) in order.into_iter().zip(made).filter_map(|(p, m)| m.map(|m| (p, m))) {
        let mut ends = vec![[0; 2]; walls.len()];
        for (i, piece) in list.iter().enumerate() {
            let cell = if i == 0 { p } else { (cells + new.len()) as u32 };
            if i > 0 {
                new.push(p);
            }
            for s in piece {
                let (origin, out) = s.from;
                let ends = match origin {
                    Origin::Face(f) => {
                        let s = &mut parts.sides[f as usize];
                        if out { &mut s.0 } else { &mut s.1 }
                    }
                    Origin::Wall(w) => &mut ends[w as usize][usize::from(!out)],
                };
                *ends = cell;
            }
        }
        for (w, [a, b]) in walls.iter().zip(ends) {
            parts.face(w, a, b);
        }
    }
    (parts, new)
}

/// From a tetrahedron's middle towards the middle of the sphere round it, as far as stays inside: there the faces of the
/// cells round its points are flat. `least` is the part of its height that is left to every side.
fn towards_circumcentre(q: [V3; 4], least: f64) -> V3 {
    let middle = mean(q);
    let [a, b, c] = [1, 2, 3].map(|k| sub(q[k], q[0]));
    let six = dot(a, cross(b, c));
    let long = dot(a, a).max(dot(b, b)).max(dot(c, c)).sqrt();
    if six.abs() < 1e-9 * long.powi(3) {
        return middle;
    }
    let sum = add(add(mul(cross(b, c), dot(a, a)), mul(cross(c, a), dot(b, b))), mul(cross(a, b), dot(c, c)));
    let from = mul(sum, 0.5 / six);
    // Shares of the four corners there
    let [u, v, w] = [dot(from, cross(b, c)) / six, dot(from, cross(c, a)) / six, dot(from, cross(a, b)) / six];
    let far = [1.0 - u - v - w, u, v, w].into_iter().map(|x| if x < least { (0.25 - least) / (0.25 - x) } else { 1.0 }).fold(1.0, f64::min);
    add(middle, mul(sub(add(q[0], from), middle), far))
}
