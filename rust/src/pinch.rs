//! Details smaller than a size pinched out of a surface: its short edges closed up, its narrow faces folded onto their
//! long side. Everything else stays where it is, and nothing moves further than the size.

use crate::remesh::Work;
use crate::surface::Surface;
use crate::vec3::*;
use std::collections::BTreeSet;

#[derive(Default, Debug)]
pub struct Said {
    pub edges: usize,
    pub narrow: usize,
    /// Edges and narrow triangles still under the size.
    pub left: usize,
}

/// The least height of a triangle and the corner it stands on.
fn height(w: &Work, t: [u32; 3]) -> (f64, usize) {
    let x = t.map(|i| w.points[i as usize]);
    let long = (0..3).max_by(|a, b| dist(x[*a], x[(a + 1) % 3]).total_cmp(&dist(x[*b], x[(b + 1) % 3]))).unwrap();
    let base = dist(x[long], x[(long + 1) % 3]);
    (norm(w.normal(t)) / base.max(1e-300), (long + 2) % 3)
}

/// Close the edge (a, b), unless the surface would fold there or a face larger than `size` would turn.
fn close(w: &mut Work, a: u32, b: u32, size: f64) -> bool {
    let sides = w.on_edge(a, b);
    if sides.is_empty() || w.neighbours(a).intersection(&w.neighbours(b)).count() != sides.len() {
        return false;
    }
    let (stay, go) = if w.hold[a as usize] >= w.hold[b as usize] { (a, b) } else { (b, a) };
    let (p, q) = (w.points[stay as usize], w.points[go as usize]);
    let to = if w.hold[stay as usize] == w.hold[go as usize] { mul(add(p, q), 0.5) } else { p };
    let good = [stay, go].iter().all(|x| {
        w.around[*x as usize].iter().filter(|t| !sides.contains(t)).all(|t| {
            let old = w.triangles[*t as usize];
            if height(w, old).0 < size {
                return true; // on its way out itself
            }
            let [a, b, c] = old.map(|i| if i == *x { to } else { w.points[i as usize] });
            dot(unit(w.normal(old)), unit(cross(sub(b, a), sub(c, a)))) > 0.5
        })
    });
    if !good {
        return false;
    }
    w.points[stay as usize] = to;
    w.merge(stay, go, &sides);
    true
}

pub fn pinch(surface: &Surface, size: f64, angle: f64) -> (Surface, Said) {
    let mut w = Work::new(surface, angle);
    let mut said = Said::default();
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
            let near = !w.on_edge(a, b).is_empty() && dist(w.points[a as usize], w.points[b as usize]) < size;
            if near && close(&mut w, a, b, size) {
                said.edges += 1;
                changed = true;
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
            if h >= size || w.on_edge(a, b).len() != 2 {
                continue;
            }
            let [p, x, y] = [top, a, b].map(|i| w.points[i as usize]);
            let d = sub(y, x);
            let s = dot(sub(p, x), d) / dot(d, d).max(1e-300);
            if s * norm(d) < 0.01 * size || (1.0 - s) * norm(d) < 0.01 * size {
                continue; // its short edge would not close
            }
            let m = w.split(a, b, add(x, mul(d, s)));
            if close(&mut w, top, m, size) {
                said.narrow += 1;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let short = w.edges().into_iter().filter(|(a, b)| dist(w.points[*a as usize], w.points[*b as usize]) < size).count();
    let thin: BTreeSet<usize> =
        (0..w.triangles.len()).filter(|t| w.alive[*t] && height(&w, w.triangles[*t]).0 < size).collect();
    said.left = short + thin.len();
    (w.surface(surface), said)
}
