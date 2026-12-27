//! Details smaller than a size pinched out of a surface: its short edges closed up, its narrow faces folded onto their
//! long side. Everything else stays where it is, and nothing moves further than the size. A move after which the surface
//! would fold back on or pass through itself is not made.

use crate::remesh::Work;
use crate::surface::{bounds, crosses, crossing, Surface, Tree};
use crate::vec3::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};

#[derive(Default, Debug)]
pub struct Said {
    pub edges: usize,
    pub narrow: usize,
    /// Edges and narrow triangles still under the size.
    pub short: usize,
    pub thin: usize,
    /// Places where the surface passes through itself and did not before. None should be left; it is counted to be sure.
    pub crossings: Vec<V3>,
}

/// The least height of a triangle and the corner it stands on.
fn height(w: &Work, t: [u32; 3]) -> (f64, usize) {
    let x = t.map(|i| w.points[i as usize]);
    let long = (0..3).max_by(|a, b| dist(x[*a], x[(a + 1) % 3]).total_cmp(&dist(x[*b], x[(b + 1) % 3]))).unwrap();
    let base = dist(x[long], x[(long + 1) % 3]);
    (norm(w.normal(t)) / base.max(1e-300), (long + 2) % 3)
}

/// Which triangles are near a place while the surface changes: those of the surface it began as, found in a tree, and
/// what has become of each. None is ever further from where it began than the furthest any has moved.
struct Near<'a> {
    tree: Tree<'a>,
    /// The triangle each one was cut from, and all that were cut from one.
    from: Vec<u32>,
    now: Vec<Vec<u32>>,
    moved: Vec<f64>,
    most: f64,
    /// Points something changed at, and when: the number of moves made.
    touched: HashMap<u32, u32>,
    time: u32,
}

impl Near<'_> {
    fn new(surface: &Surface) -> Near<'_> {
        let n = surface.triangles.len();
        let now = (0..n as u32).map(|t| vec![t]).collect();
        let (tree, from) = (Tree::new(surface), (0..n as u32).collect());
        Near { tree, from, now, moved: vec![0.0; n], most: 0.0, touched: HashMap::new(), time: 0 }
    }
    /// The next triangle of the surface was cut from this one.
    fn cut(&mut self, from: u32) {
        let first = self.from[from as usize];
        self.now[first as usize].push(self.from.len() as u32);
        self.from.push(first);
        self.moved.push(self.moved[from as usize]);
    }
    fn moves(&mut self, t: u32, by: f64) {
        self.moved[t as usize] += by;
        self.most = self.most.max(self.moved[t as usize]);
    }
    fn of(&self, corners: &[V3; 3]) -> impl Iterator<Item = u32> + '_ {
        let (low, high) = bounds(corners.iter().copied());
        let list = self.tree.in_box(low.map(|x| x - self.most), high.map(|x| x + self.most));
        list.into_iter().flat_map(|t| self.now[t as usize].iter().copied())
    }
}

/// Whether two triangles pass through each other, also where they have a corner in common.
fn meet(a: ([u32; 3], [V3; 3]), b: ([u32; 3], [V3; 3])) -> bool {
    let common = a.0.iter().filter(|i| b.0.contains(i)).count();
    // The edges of one that do not start at a corner of the other
    let through = |a: &([u32; 3], [V3; 3]), b: &([u32; 3], [V3; 3])| {
        (0..3).any(|k| {
            let l = (k + 1) % 3;
            !b.0.contains(&a.0[k]) && !b.0.contains(&a.0[l]) && crosses(a.1[k], a.1[l], &b.1, 1e-9).is_some()
        })
    };
    match common {
        0 | 1 => through(&a, &b) || through(&b, &a),
        2 => false, // side by side: a fold, if anything
        _ => true,
    }
}

/// The surface turns by more than 107 degrees from one triangle to the next: a wrinkle, unless it was drawn so.
const WRINKLE: f64 = -0.3;

/// Edges of some triangles where the surface turns back on itself.
fn folds(w: &Work, list: &BTreeMap<u32, ([u32; 3], [V3; 3])>, gone: &[u32]) -> usize {
    let mut edges: BTreeMap<(u32, u32), Vec<V3>> = BTreeMap::new();
    let mut put = |ids: [u32; 3], x: [V3; 3], only: bool| {
        let n = unit(cross(sub(x[1], x[0]), sub(x[2], x[0])));
        for k in 0..3 {
            let e = (ids[k].min(ids[(k + 1) % 3]), ids[k].max(ids[(k + 1) % 3]));
            if !only || edges.contains_key(&e) {
                edges.entry(e).or_default().push(n);
            }
        }
    };
    for (ids, x) in list.values() {
        put(*ids, *x, false);
    }
    let round: BTreeSet<u32> = list
        .values()
        .flat_map(|x| x.0)
        .flat_map(|p| w.around[p as usize].iter().copied())
        .filter(|t| !list.contains_key(t) && !gone.contains(t))
        .collect();
    for t in round {
        let ids = w.triangles[t as usize];
        put(ids, ids.map(|i| w.points[i as usize]), true);
    }
    edges.values().filter(|l| l.len() == 2 && dot(l[0], l[1]) < WRINKLE).count()
}

/// Close the edge (a, b), unless the surface would wrinkle or pass through itself there or a face larger than `size`
/// would turn.
fn close(w: &mut Work, near: &mut Near, a: u32, b: u32, size: f64) -> bool {
    let sides = w.on_edge(a, b);
    if sides.is_empty() || w.neighbours(a).intersection(&w.neighbours(b)).count() != sides.len() {
        return false;
    }
    let (stay, go) = if w.hold[a as usize] >= w.hold[b as usize] { (a, b) } else { (b, a) };
    let (p, q) = (w.points[stay as usize], w.points[go as usize]);
    let same = w.hold[stay as usize] == w.hold[go as usize];
    let places = if same { vec![mul(add(p, q), 0.5), p, q] } else { vec![p] };
    let here = |t: u32| {
        let ids = w.triangles[t as usize];
        (ids, ids.map(|i| w.points[i as usize]))
    };
    let old: BTreeMap<u32, _> = [stay, go]
        .iter()
        .flat_map(|x| &w.around[*x as usize])
        .filter(|t| !sides.contains(t))
        .map(|t| (*t, here(*t)))
        .collect();
    let folded = folds(w, &old, &[]);
    let fits = |to: V3| {
        let new: BTreeMap<u32, ([u32; 3], [V3; 3])> = old
            .iter()
            .map(|(t, (ids, x))| {
                let moves = ids.map(|i| i == stay || i == go);
                let x = [0, 1, 2].map(|k| if moves[k] { to } else { x[k] });
                (*t, (ids.map(|i| if i == go { stay } else { i }), x))
            })
            .collect();
        let turns = old.iter().any(|(t, (ids, _))| {
            let [a, b, c] = new[t].1;
            // A narrow one is on its way out itself
            height(w, *ids).0 >= size && dot(unit(w.normal(*ids)), unit(cross(sub(b, a), sub(c, a)))) <= 0.5
        });
        if turns || folds(w, &new, &sides) > folded {
            return false;
        }
        !new.iter().any(|(t, x)| {
            near.of(&x.1).any(|u| {
                if u == *t || !w.alive[u as usize] || sides.contains(&u) || (u < *t && new.contains_key(&u)) {
                    return false;
                }
                let was = here(u);
                meet(*x, new.get(&u).copied().unwrap_or(was)) && !meet(old[t], was)
            })
        })
    };
    let Some(to) = places.into_iter().find(|to| fits(*to)) else { return false };
    let (far, other) = (dist(p, to), dist(q, to));
    for (t, (ids, _)) in &old {
        near.moves(*t, if ids.contains(&go) { other.max(far) } else { far });
    }
    near.time += 1;
    near.touched.extend(old.values().flat_map(|x| x.0).map(|p| (p, near.time)));
    w.points[stay as usize] = to;
    w.merge(stay, go, &sides);
    true
}

pub fn pinch(surface: &Surface, size: f64, angle: f64) -> (Surface, Said) {
    let mut w = Work::new(surface, angle);
    let mut near = Near::new(surface);
    let mut said = Said::default();
    // Moves refused, and when: not tried again until something at their corners has changed
    let mut refused: HashMap<[u32; 3], u32> = HashMap::new();
    let still = |refused: &HashMap<[u32; 3], u32>, near: &Near, k: [u32; 3]| {
        refused.get(&k).is_some_and(|then| k.iter().all(|p| near.touched.get(p).map_or(true, |t| t <= then)))
    };
    for _ in 0..30 {
        let mut changed = false;
        let mut short: Vec<(f64, (u32, u32))> = w
            .edges()
            .into_iter()
            .map(|(a, b)| (dist(w.points[a as usize], w.points[b as usize]), (a, b)))
            .filter(|x| x.0 < size)
            .collect();
        short.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for (_, (a, b)) in short {
            if still(&refused, &near, [a, b, b]) {
                continue;
            }
            let short = !w.on_edge(a, b).is_empty() && dist(w.points[a as usize], w.points[b as usize]) < size;
            if short && close(&mut w, &mut near, a, b, size) {
                said.edges += 1;
                changed = true;
            } else if short {
                refused.insert([a, b, b], near.time);
            }
        }
        // A narrow triangle without a short edge: a point on its long side, where the corner across is closed onto it
        for t in 0..w.triangles.len() {
            if !w.alive[t] {
                continue;
            }
            let tri = w.triangles[t];
            let (h, k) = height(&w, tri);
            let (top, a, b) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
            if h >= size || still(&refused, &near, [top, a, b]) || w.on_edge(a, b).len() != 2 {
                continue;
            }
            let [p, x, y] = [top, a, b].map(|i| w.points[i as usize]);
            let d = sub(y, x);
            let s = dot(sub(p, x), d) / dot(d, d).max(1e-300);
            if s * norm(d) < 0.01 * size || (1.0 - s) * norm(d) < 0.01 * size {
                continue; // its short edge would not close
            }
            // The edge goes from (a, b) to one from here to the corner beyond. Only for two triangles higher than those two
            // were, or a shorter edge among flat ones: a strip of needles would be turned round and round
            let sides = w.on_edge(a, b);
            let past = sides.iter().flat_map(|t| w.triangles[*t as usize]).find(|p| ![top, a, b].contains(p));
            let Some(past) = past else { continue };
            let m = add(x, mul(d, s));
            let z = w.points[past as usize];
            let least = [x, y]
                .iter()
                .map(|e| norm(cross(sub(m, *e), sub(z, *e))) / dist(*e, m).max(dist(m, z)).max(dist(z, *e)).max(1e-300))
                .fold(f64::MAX, f64::min);
            let was = sides.iter().map(|t| height(&w, w.triangles[*t as usize]).0).fold(h, f64::min);
            if least < 1.05 * was || (least < 1e-3 * size && dist(m, z) > 0.9 * norm(d)) {
                continue;
            }
            for side in w.on_edge(a, b) {
                near.cut(side);
            }
            let m = w.split(a, b, m);
            if close(&mut w, &mut near, top, m, size) {
                said.narrow += 1;
                changed = true;
            } else {
                // As if it had not been cut
                let sides = w.on_edge(a, m);
                w.merge(a, m, &sides);
                refused.insert([top, a, b], near.time);
            }
        }
        if !changed {
            break;
        }
    }
    said.short = w.edges().into_iter().filter(|(a, b)| dist(w.points[*a as usize], w.points[*b as usize]) < size).count();
    said.thin = (0..w.triangles.len()).filter(|t| w.alive[*t] && height(&w, w.triangles[*t]).0 < size).count();
    let new = w.surface(surface);
    let through = crossing(&new);
    if through.len() > crossing(surface).len() {
        said.crossings = through.iter().map(|(t, _)| mean(new.corners(*t as usize))).collect();
    }
    (new, said)
}
