//! Several bodies filled from one surface mesh. Where two of them touch there is one sheet of triangles that both are
//! filled from, so the cells on either side of the wall have the same faces.

use super::{fill_from, grow, only_surface, par, Wish};
use crate::couple;
use crate::mesh::Result;
use crate::remesh::{self, Work};
use crate::sizes::Sizes;
use crate::skin;
use crate::surface::*;
use crate::vec3::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::Path;
use std::sync::Mutex;

/// One solid of the joined surface: the body it belongs to, its name there, and the body behind it if it is shared.
#[derive(Clone, Debug, PartialEq)]
pub struct Sheet {
    pub body: usize,
    pub name: String,
    pub behind: Option<usize>,
}

pub struct Joined {
    pub surface: Surface,
    pub sheets: Vec<Sheet>,
}

/// Edges that only one of these solids' triangles has.
fn rim(w: &Work, of: impl Fn(u32) -> bool) -> Vec<(u32, u32)> {
    let mut count: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for (t, tri) in w.triangles.iter().enumerate() {
        if w.alive[t] && of(w.solid[t]) {
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                *count.entry((a.min(b), a.max(b))).or_default() += 1;
            }
        }
    }
    count.into_iter().filter(|x| x.1 == 1).map(|x| x.0).collect()
}

/// How far a point is from an edge, and how far along it the nearest place is.
fn beside(w: &Work, e: (u32, u32), p: V3) -> (f64, f64) {
    let (a, b) = (w.points[e.0 as usize], w.points[e.1 as usize]);
    let d = sub(b, a);
    let s = (dot(sub(p, a), d) / dot(d, d).max(1e-300)).clamp(0.0, 1.0);
    (dist(p, add(a, mul(d, s))), s)
}

/// Points in one place become one.
fn weld(w: &mut Work, within: f64) {
    let mut place: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    for p in 0..w.points.len() as u32 {
        if w.around[p as usize].is_empty() {
            continue;
        }
        let q = w.points[p as usize];
        let k = q.map(|x| (x / within).round() as i64);
        let found = (0..27).map(|d| [k[0] + d % 3 - 1, k[1] + d / 3 % 3 - 1, k[2] + d / 9 - 1]).find_map(|n| {
            place.get(&n).into_iter().flatten().copied().find(|o| dist(w.points[*o as usize], q) < within)
        });
        match found {
            Some(o) => {
                let sides = w.on_edge(o, p);
                w.merge(o, p, &sides);
            }
            None => place.entry(k).or_default().push(p),
        }
    }
}

/// Where a point of these triangles lies on an edge beside it, as it does where a face was cut and its neighbour was not,
/// the edge gets that point as well.
fn sew(w: &mut Work, within: f64, of: impl Fn(u32) -> bool) {
    for _ in 0..8 {
        let edges = rim(w, &of);
        let points: Vec<u32> = edges.iter().flat_map(|e| [e.0, e.1]).collect::<BTreeSet<u32>>().into_iter().collect();
        let on: Vec<Vec<(f64, u32)>> = par::map(edges.len(), |i| {
            let e = edges[i];
            let ends = |p: &&u32| **p != e.0 && **p != e.1;
            let near = points.iter().filter(ends).map(|p| (beside(w, e, w.points[*p as usize]), *p));
            let mut on: Vec<(f64, u32)> = near.filter(|x| x.0 .0 < within && x.0 .1 > 0.0 && x.0 .1 < 1.0).map(|x| (x.0 .1, x.1)).collect();
            on.sort_by(|a, b| a.0.total_cmp(&b.0));
            on
        });
        if on.iter().all(Vec::is_empty) {
            return;
        }
        for (e, list) in edges.iter().zip(on) {
            let mut from = e.0;
            for (_, p) in list {
                // A triangle that has the point already is flat
                for t in w.on_edge(from, e.1) {
                    if w.triangles[t as usize].contains(&p) {
                        w.alive[t as usize] = false;
                        for q in w.triangles[t as usize] {
                            w.around[q as usize].remove(&t);
                        }
                    }
                }
                if w.on_edge(from, e.1).is_empty() {
                    break;
                }
                let m = w.split(from, e.1, w.points[p as usize]);
                w.merge(p, m, &[]);
                from = p;
            }
        }
    }
}

/// Give the edge of sheet `to` a point wherever that of `from` has one, and make the two one point.
fn match_points(w: &mut Work, from: u32, to: u32, within: f64) -> Result<()> {
    let mut own: BTreeSet<u32> = rim(w, |s| s == from).iter().flat_map(|e| [e.0, e.1]).collect();
    let mut edges = rim(w, |s| s == to);
    let mut there: BTreeSet<u32> = edges.iter().flat_map(|e| [e.0, e.1]).collect();
    for p in own.clone() {
        if there.contains(&p) {
            continue;
        }
        let at = w.points[p as usize];
        let far = edges.iter().map(|e| (beside(w, *e, at), *e)).min_by(|a, b| a.0 .0.total_cmp(&b.0 .0));
        let Some(((far, s), e)) = far else { return Ok(()) };
        if far > within {
            return Err(format!(
                "The outlines of a wall that two bodies share are {far:.2e} apart at ({:.6} {:.6} {:.6})",
                at[0], at[1], at[2]
            ));
        }
        // Close to an end the two are one point, unless that has its own already
        let long = dist(w.points[e.0 as usize], w.points[e.1 as usize]);
        let close = 1e-3 * long.max(within);
        let end = if s * long < close { Some(e.0) } else { ((1.0 - s) * long < close).then_some(e.1) };
        let new = match end.filter(|q| !own.contains(q)) {
            Some(q) => q,
            None => {
                let m = w.split(e.0, e.1, at);
                edges.retain(|x| *x != e);
                edges.extend([(e.0.min(m), e.0.max(m)), (e.1.min(m), e.1.max(m))]);
                m
            }
        };
        w.merge(new, p, &[]);
        own.remove(&p);
        own.insert(new);
        there.insert(new);
    }
    Ok(())
}

/// The bodies' closed surfaces as one. A wall two bodies share is a solid `a_to_b` in the first and `b_to_a` in the
/// second; the first one's triangles stand for both, and the edges they end on get the same points on either side.
pub fn join(names: &[&str], bodies: &[Surface], within: f64) -> Result<Joined> {
    let mut all = Surface::default();
    let mut sheets: Vec<Sheet> = vec![];
    let mut twice: Vec<(u32, u32)> = vec![];
    for (i, body) in bodies.iter().enumerate() {
        let shift = all.points.len() as u32;
        all.points.extend(&body.points);
        let first = sheets.len() as u32;
        for name in &body.names {
            let behind = name.strip_prefix(&format!("{}_to_", names[i])).and_then(|o| names.iter().position(|n| *n == o));
            sheets.push(Sheet { body: i, name: name.clone(), behind });
        }
        all.triangles.extend(body.triangles.iter().map(|t| t.map(|p| p + shift)));
        all.solid.extend(body.solid.iter().map(|s| s + first));
    }
    all.names = (0..sheets.len()).map(|s| s.to_string()).collect();
    for (s, sheet) in sheets.iter().enumerate() {
        if let Some(j) = sheet.behind.filter(|j| *j < sheet.body) {
            let other = sheets.iter().position(|o| o.body == j && o.behind == Some(sheet.body));
            let other = other.ok_or(format!("{} has the wall {}, but {} has none for it", names[sheet.body], sheet.name, names[j]))?;
            twice.push((s as u32, other as u32));
        }
    }
    let mut w = Work::new(&all, 30.0);
    weld(&mut w, 1e-3 * within);
    for i in 0..bodies.len() {
        sew(&mut w, 1e-3 * within, |s| sheets[s as usize].body == i);
    }
    for (gone, kept) in &twice {
        match_points(&mut w, *gone, *kept, within)?;
        match_points(&mut w, *kept, *gone, within)?;
    }
    for (gone, _) in &twice {
        for t in 0..w.triangles.len() {
            if w.solid[t] == *gone {
                w.alive[t] = false;
            }
        }
    }
    // What is left of each body has to be closed again with the other's sheet
    let surface = w.surface(&all);
    let joined = Joined { surface, sheets };
    for (i, name) in names.iter().enumerate() {
        let (shell, _) = joined.shell(i, names);
        let open: Vec<(u32, u32)> = shell.edges().into_iter().filter(|(_, l)| l.len() == 1).map(|x| x.0).collect();
        if let Some((a, _)) = open.first() {
            let p = shell.points[*a as usize];
            return Err(format!(
                "The surface of {name} is not closed where it meets another body: {} open edges, first at ({:.6} {:.6} {:.6})",
                open.len(), p[0], p[1], p[2]
            ));
        }
    }
    Ok(joined)
}

impl Joined {
    /// One body's closed surface, pointing out of it, and which of its solids are shared.
    pub fn shell(&self, body: usize, names: &[&str]) -> (Surface, Vec<bool>) {
        let mut out = Surface { points: self.surface.points.clone(), ..Default::default() };
        let mut shared = vec![];
        let mut number: BTreeMap<u32, u32> = BTreeMap::new();
        for (t, s) in self.surface.triangles.iter().zip(&self.surface.solid) {
            let sheet = &self.sheets[*s as usize];
            let own = sheet.body == body;
            if !own && sheet.behind != Some(body) {
                continue;
            }
            let n = *number.entry(*s).or_insert_with(|| {
                out.names.push(if own { sheet.name.clone() } else { format!("{}_to_{}", names[body], names[sheet.body]) });
                shared.push(sheet.behind.is_some());
                out.names.len() as u32 - 1
            });
            out.triangles.push(if own { *t } else { [t[0], t[2], t[1]] });
            out.solid.push(n);
        }
        (out, shared)
    }
}

pub struct Order<'a> {
    pub names: Vec<&'a str>,
    pub triangles: remesh::Wish,
    /// Lengths on solids: `solid` in every body that has one so named, or `body/solid`.
    pub on: Vec<(String, f64)>,
    /// Places with smaller cells, as `Sizes::add` takes them.
    pub finer: Vec<(String, f64)>,
    pub only_surface: bool,
    /// Names that have to be a body or a solid of one: a slip of the pen here would change the mesh and say nothing.
    pub known: Vec<&'a str>,
}

/// Whether a solid of a body is meant: by its name, or by `body/solid` where others have one of that name as well.
pub fn named(body: &str, solid: &str, word: &str) -> bool {
    word.split_once('/').map_or(word == solid, |(b, s)| b == body && s == solid)
}

/// Mesh all the bodies of a case from `constant/geometry/body_<name>.stl`, and couple them. `wish` makes each body's own
/// settings from its surface and which of its solids are shared.
pub fn mesh(case: &Path, order: &Order, wish: impl Fn(&str, &Surface, &[bool]) -> Result<Wish>) -> Result<String> {
    if order.names.len() < 2 {
        return Err("Sharing walls takes two bodies or more".into());
    }
    let mut bodies = vec![];
    let mut turned = String::new();
    for name in &order.names {
        couple::region(case, name)?;
        let mut body = Surface::read(&case.join(format!("constant/geometry/body_{name}.stl")))?;
        // Neighbours that face different ways look like a fold, and layers would grow out of the body
        let n = orient(&mut body);
        if n > 0 {
            turned += &format!("{name}: {n} triangles faced the wrong way and were turned round\n");
        }
        bodies.push(body);
    }
    let mut joined = join(&order.names, &bodies, 0.1 * order.triangles.length)?;
    // The other side's name of a shared wall is as good as this side's
    let is = |s: &Sheet, name: &str| {
        let (own, other) = (order.names[s.body], s.behind.map(|j| order.names[j]));
        named(own, &s.name, name) || other.is_some_and(|o| named(o, &format!("{o}_to_{own}"), name))
    };
    if let Some(name) = order.known.iter().find(|n| !order.names.contains(n) && !joined.sheets.iter().any(|s| is(s, n))) {
        return Err(format!("There is no body or solid {name}"));
    }
    let mut lengths = order.triangles.on.clone();
    for (name, length) in &order.on {
        let own = joined.sheets.iter().enumerate();
        lengths.extend(own.filter(|(_, s)| is(s, name)).map(|(i, _)| (i as u32, *length)));
    }
    let mut finer = Sizes::new(order.triangles.growth);
    for (text, size) in &order.finer {
        if !finer.add(text, *size, &joined.surface, |s, name| is(&joined.sheets[s as usize], name))? {
            return Err(format!("--finer {text}: there is no solid of that name"));
        }
    }
    // Flow meets the walls between bodies; where the bodies were cut off, narrow faces do no harm
    let across_on = Some(joined.sheets.iter().map(|s| s.behind.is_some()).collect());
    let triangles = remesh::Wish { on: lengths, across_on, finer: finer.clone(), ..order.triangles.clone() };
    let even = remesh::remesh(&joined.surface, &triangles)?;
    let (even, folds) = skin::unfold(&even);
    joined.surface = even;
    // To be looked at: every wall by the names it has
    let names = joined.sheets.iter().map(|s| format!("{}_{}", order.names[s.body], s.name)).collect();
    Surface { names, ..joined.surface.clone() }.write(&case.join("constant/geometry/filled.stl"))?;
    let mut said = turned + &format!("One surface mesh of {} triangles for {} bodies\n", joined.surface.triangles.len(), order.names.len());
    if folds > 0 {
        said += &format!("{folds} pairs of triangles are folded onto each other\n");
    }
    // The layers of all first: a wall is divided the same way on both sides, where either's end
    let mut shells = vec![];
    for (i, name) in order.names.iter().enumerate() {
        let (shell, shared) = joined.shell(i, &order.names);
        let own = Wish { finer: finer.clone(), ..wish(name, &shell, &shared)? };
        if order.only_surface {
            only_surface(&shell, &own.kinds).write_to(&couple::region(case, name)?.join("polyMesh"))?;
            continue;
        }
        shells.push((name, shell, own, shared));
    }
    let fronts = par::abreast(shells.len(), |i| grow(&shells[i].1, &shells[i].2).map_err(|e| format!("{}: {e}", shells[i].0)));
    let mut grown = vec![];
    let mut ends = HashSet::new();
    for ((name, shell, own, shared), front) in shells.into_iter().zip(fronts) {
        let front = front?;
        ends.extend(front.ends(&shared));
        grown.push((name, shell, own, front));
    }
    // Every body by itself, side by side: each has times when only one thread has something to do
    let grown: Vec<_> = grown.into_iter().map(|x| Mutex::new(Some(x))).collect();
    let made = par::abreast(grown.len(), |i| -> Result<String> {
        let (name, shell, own, front) = grown[i].lock().unwrap().take().unwrap();
        let to = couple::region(case, name)?.join("polyMesh");
        let folder = case.join("constant/fill").join(name);
        let (mesh, words) = fill_from(&folder, &shell, front, &ends, &own, false).map_err(|e| format!("{name}: {e}"))?;
        mesh.write_to(&to)?;
        Ok(format!("{name}: {} cells\n{}{words}", mesh.n_cells(), super::cut_short(&shell, &own, name)))
    });
    for words in made {
        said += &words?;
    }
    Ok(said + "\n" + &couple::couple(case, &order.names)?)
}
