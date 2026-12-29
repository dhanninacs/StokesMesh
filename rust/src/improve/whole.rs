//! Making all of a mesh better and not only its faults: the angle between faces and the lines that join cells, skewness,
//! how bent faces are and how much neighbours differ in size, weighed against each other and lowered as one number by
//! moving points. After Vartziotis and Himpel (arXiv:1302.6066) and *Minimizing finite-volume discretization errors on
//! polyhedral meshes* (APS DFD, 2017).

use super::*;
use crate::layered;
use crate::quality;

/// What each measure counts for. A face with all of them at one, times these, is the sum that is lowered.
#[derive(Clone, Copy, Debug)]
pub struct Weights {
    pub angle: f64,
    pub skewness: f64,
    pub bent: f64,
    pub ratio: f64,
}

/// Values that count as one: degrees, skewness, how bent over the root of the area, and the larger volume over the smaller.
const ONE: [f64; 4] = [30.0, 0.5, 0.1, 3.0];

/// The four that are lowered, and then others that may only not get worse, each so that more is worse.
const MANY: usize = 10;

/// None of the measures may get worse than the worst it was.
#[derive(Clone, Copy, Debug)]
pub struct Goal {
    weights: Weights,
    worst: [f64; MANY],
}

impl Goal {
    /// The measures of a face.
    fn measures<I: ExactSizeIterator<Item = V3> + Clone>(
        (c, a): (V3, V3),
        own: (V3, f64),
        other: Option<(V3, f64)>,
        outline: bool,
        corners: impl Fn() -> I,
    ) -> [f64; MANY] {
        let size = norm(a).max(1e-300);
        let n = mul(a, 1.0 / size);
        let from = sub(c, own.0);
        let bent = corners().map(|p| dot(n, sub(p, c)).abs()).fold(0.0, f64::max) / size.sqrt();
        let (mut angle, mut ratio) = (0.0, 1.0);
        let d = match other {
            Some(o) => {
                let d = sub(o.0, own.0);
                angle = (dot(d, n) / norm(d).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees();
                ratio = own.1.max(o.1) / own.1.min(o.1).max(1e-300);
                d
            }
            None => mul(n, dot(n, from)),
        };
        let off = sub(from, mul(d, dot(a, from) / (dot(a, d) + 1e-300)));
        let to = unit(off);
        let least = if other.is_some() { 0.2 } else { 0.4 } * norm(d) + 1e-300;
        let reach = corners().map(|p| dot(to, sub(p, c)).abs()).fold(least, f64::max);
        // How far the face is off square from where the cells see it, and how flat their pyramids on it are
        let (mut away, mut flat, mut near) = (0.0f64, 0.0f64, 0.0);
        for (side, sign) in [(Some(own), 1.0), (other, -1.0)] {
            if let Some((m, v)) = side {
                let to = mul(sub(c, m), sign);
                let up = dot(to, n);
                away = away.max(1.0 - up / norm(to).max(1e-300));
                flat = flat.max(v.abs() / (up * size).max(1e-300));
            }
        }
        if let Some(o) = other {
            let (x, y) = (dot(from, n).abs(), dot(sub(o.0, c), n).abs());
            near = x.max(y) / x.min(y).max(1e-300);
        }
        if !outline {
            return [angle, norm(off) / reach, bent, ratio, away, flat, near, 0.0, 0.0, 0.0];
        }
        let (mut wide, mut sharp, mut long, mut short) = (0.0f64, 0.0f64, 0.0f64, f64::MAX);
        let k = corners().len();
        let round = || corners().cycle();
        for ((p, q), r) in round().zip(round().skip(1)).zip(round().skip(2)).take(k) {
            let (x, y) = (sub(r, q), sub(p, q));
            let turn = dot(cross(x, y), n).atan2(dot(x, y)).to_degrees();
            let turn = if turn < 0.0 { turn + 360.0 } else { turn };
            (wide, sharp) = (wide.max(turn), sharp.max(180.0 - turn));
            (long, short) = (long.max(norm(x)), short.min(norm(x)));
        }
        [angle, norm(off) / reach, bent, ratio, away, flat, near, wide, sharp, long / short.max(1e-300)]
    }

    pub fn of<I: ExactSizeIterator<Item = V3> + Clone>(
        &self,
        shape: (V3, V3),
        own: (V3, f64),
        other: Option<(V3, f64)>,
        outline: bool,
        corners: impl Fn() -> I,
    ) -> f64 {
        let m = Goal::measures(shape, own, other, outline, corners);
        let w = &self.weights;
        // The logarithm, so that half and double are the same
        let part = [m[0] / ONE[0], m[1] / ONE[1], m[2] / ONE[2], m[3].ln() / ONE[3].ln()];
        let sum: f64 = part.iter().zip([w.angle, w.skewness, w.bent, w.ratio]).map(|(x, w)| w * x * x).sum();
        let over: f64 = m.iter().zip(&self.worst).map(|(x, most)| (x / most - 1.0).max(0.0)).sum();
        sum + 1e6 * over
    }
}

/// No edge gets shorter than this part of what is usual round its points.
const SHORT: f64 = 0.4;

/// An edge of a cell with the places in the cell's list of the two faces at it.
type Edge = (u32, u32, usize, usize);

fn edges(mesh: &Mesh, cell: &[(u32, bool)]) -> Vec<Edge> {
    let mut all: Vec<(u32, u32, usize)> = Vec::with_capacity(64);
    for (i, (f, _)) in cell.iter().enumerate() {
        let f = &mesh.faces[*f as usize];
        for k in 0..f.len() {
            let (p, q) = (f[k], f[(k + 1) % f.len()]);
            all.push((p.min(q), p.max(q), i));
        }
    }
    all.sort_unstable();
    all.windows(2).filter(|w| (w[0].0, w[0].1) == (w[1].0, w[1].1)).map(|w| (w[0].0, w[0].1, w[0].2, w[1].2)).collect()
}

/// The largest corner between faces of a cell, one over its determinant, its longest edge over its shortest, its
/// aspect ratio as checkMesh has it, and one over its volume.
fn shape_of_cell(edges: &[Edge], cell: &[(u32, bool)], at: impl Fn(u32) -> V3, volume: f64, shape: impl Fn(u32) -> (V3, V3)) -> [f64; 5] {
    let side = |i: usize| {
        let (f, out) = cell[i];
        let (c, a) = shape(f);
        (c, mul(unit(a), if out { 1.0 } else { -1.0 }))
    };
    let (mut corner, mut long, mut short) = (0.0f64, 0.0f64, f64::MAX);
    for (p, q, i, j) in edges {
        let l = dist(at(*p), at(*q));
        (long, short) = (long.max(l), short.min(l));
        let ((c, n), (d, m)) = (side(*i), side(*j));
        let turn = dot(n, m).clamp(-1.0, 1.0).acos().to_degrees();
        let folded = dot(n, sub(d, c)).max(dot(m, sub(c, d))) > 1e-12 * l;
        corner = corner.max(if folded { 180.0 + turn } else { 180.0 - turn });
    }
    let (mut t, mut shadow, mut all) = ([[0.0; 3]; 3], [0.0f64; 3], 0.0);
    for (f, _) in cell {
        let a = shape(*f).1;
        shadow = std::array::from_fn(|k| shadow[k] + a[k].abs());
        all += norm(a);
        for j in 0..3 {
            for k in 0..3 {
                t[j][k] += a[j] * a[k];
            }
        }
    }
    let det = dot(t[0], cross(t[1], t[2]));
    let middle = (t[0][0] + t[1][1] + t[2][2]) / 3.0;
    let (high, low) = (shadow[0].max(shadow[1]).max(shadow[2]), shadow[0].min(shadow[1]).min(shadow[2]));
    let aspect = (high / low.max(1e-300)).max(all / 6.0 / volume.abs().max(1e-300).powf(2.0 / 3.0));
    [corner, middle.powi(3) / det.max(1e-300), long / short.max(1e-300), aspect, 1.0 / volume.max(1e-300)]
}

impl Near<'_> {
    /// A better place for the point, found down the slope of the sum.
    fn descend(&mut self, hold: &Hold, most: &[f64; 5]) -> Option<V3> {
        const ALL: Cost = (usize::MAX, f64::MAX);
        let mesh = self.work.mesh;
        let start = self.work.points[self.point as usize];
        let others: BTreeSet<u32> =
            self.faces.iter().filter(|f| f.2).flat_map(|f| &mesh.faces[f.0 as usize]).copied().filter(|q| *q != self.point).collect();
        let others: Vec<V3> = others.iter().map(|q| self.work.points[*q as usize]).collect();
        let nearest = |p: V3| others.iter().map(|q| dist(*q, p)).fold(f64::MAX, f64::min);
        let reach = nearest(start);
        let least = reach.min(SHORT * others.iter().map(|q| dist(*q, start)).sum::<f64>() / others.len() as f64);
        let first = self.cost(start, ALL);
        let upright = self.upright().min(0.3);
        let turned = self.turned(start);
        let own: Vec<(Vec<Edge>, Vec<(u32, bool)>)> = self
            .work
            .around
            .of(self.point)
            .iter()
            .zip(&self.cells)
            .map(|(c, here)| (edges(mesh, &self.work.cells[*c as usize]), here.clone()))
            .collect();
        let (mut here, mut now) = (start, first);
        let mut step = 0.2 * reach;
        for _ in 0..3 {
            let h = 0.01 * reach;
            let slope: V3 = std::array::from_fn(|k| {
                let mut at = |d: f64| {
                    let mut q = here;
                    q[k] += d;
                    self.cost(q, ALL).1
                };
                at(h) - at(-h)
            });
            if norm(slope) <= 1e-300 {
                break;
            }
            let way = mul(unit(slope), -1.0);
            // Longer while that helps, else shorter
            let mut best: Option<(Cost, V3)> = None;
            let mut length = step;
            for _ in 0..5 {
                let mut q = add(here, mul(way, length));
                if let Hold::Slides(wall) = hold {
                    q = wall.to(q);
                }
                let than = best.map_or(now, |b| b.0);
                let c = self.cost(q, than);
                let less = c.0 < than.0 || (c.0 == than.0 && c.1 < than.1 * (1.0 - 1e-4));
                let fits = less && nearest(q) >= least && self.upright() >= upright && self.turned(q) <= turned && {
                    let at = |p: u32| if p == self.point { q } else { self.work.points[p as usize] };
                    own.iter().zip(&self.middle).all(|((edges, cell), middle)| {
                        let is = shape_of_cell(edges, cell, at, middle.1, |f| self.shape[f as usize]);
                        is.iter().zip(most).all(|(x, most)| x <= most)
                    })
                };
                if fits {
                    best = Some((c, q));
                    length *= 2.0;
                } else if best.is_some() {
                    break;
                } else {
                    length *= 0.35;
                }
            }
            let Some((c, q)) = best else { break };
            let gain = (now.1 - c.1) / now.1;
            (step, here, now) = (dist(q, here), q, c);
            if gain < 0.01 {
                break;
            }
        }
        // Not worth it for next to nothing
        (now.0 < first.0 || now.1 < first.1 * (1.0 - 1e-3)).then_some(here)
    }
}

pub fn angle_and_skewness<I: ExactSizeIterator<Item = V3> + Clone>(
    shape: (V3, V3),
    own: (V3, f64),
    other: Option<(V3, f64)>,
    corners: impl Fn() -> I,
) -> [f64; 2] {
    let m = Goal::measures(shape, own, other, false, corners);
    [m[0], m[1]]
}

pub struct Wish {
    pub weights: Weights,
    pub limits: Limits,
    pub rounds: usize,
    /// Points on the boundary may slide along it, and layers may change.
    pub walls_too: bool,
}

/// The mesh with its points where the sum is lower, and how many of them moved.
pub fn settle(mesh: &Mesh, wish: &Wish) -> (Mesh, usize) {
    let g = mesh.geometry();
    let mut w = Work::new(mesh, &g, wish.limits);
    w.cells = mesh.cells();
    w.around = Around::new(mesh, &w.cells);
    let side = |c: u32| (g.cell_centre[c as usize], g.cell_volume[c as usize]);
    let of_face = |f: usize| {
        let corners = || mesh.faces[f].iter().map(|p| mesh.points[*p as usize]);
        Goal::measures((g.face_centre[f], g.face_area[f]), side(mesh.owner[f]), mesh.neighbour.get(f).map(|c| side(*c)), true, corners)
    };
    let worst = par::map(mesh.faces.len(), of_face).into_iter().fold([1e-3; MANY], |a, b| std::array::from_fn(|k| f64::max(a[k], b[k])));
    w.whole = Some(Goal { weights: wish.weights, worst });
    let shape = |f: u32| (g.face_centre[f as usize], g.face_area[f as usize]);
    let of_cell = |c: usize| shape_of_cell(&edges(mesh, &w.cells[c]), &w.cells[c], |p| mesh.points[p as usize], g.cell_volume[c], shape);
    let most = par::map(w.cells.len(), of_cell).into_iter().fold([0.0; 5], |a, b| std::array::from_fn(|k| f64::max(a[k], b[k])));

    let mut fixed = vec![false; mesh.points.len()];
    if !wish.walls_too {
        for (c, _) in layered::in_layers(mesh, &g, &w.cells).iter().enumerate().filter(|x| *x.1) {
            for (f, _) in &w.cells[c] {
                mesh.faces[*f as usize].iter().for_each(|p| fixed[*p as usize] = true);
            }
        }
    }
    let rim = Rim::new(mesh);
    let holds: Vec<Hold> = par::map(mesh.points.len(), |p| {
        let used = !w.around.of(p as u32).is_empty();
        if fixed[p] || !used { Hold::Fixed } else { rim.hold(mesh, &g, p as u32, &|_| !wish.walls_too) }
    });
    let turns = in_turns(&w, (0..mesh.points.len() as u32).filter(|p| !matches!(holds[*p as usize], Hold::Fixed)));
    let mut moved = vec![false; mesh.points.len()];
    // Points whose surroundings have stayed as they were have nothing new to find
    let mut awake = vec![true; w.cells.len()];
    for _ in 0..wish.rounds {
        let mut stirred = vec![false; w.cells.len()];
        let mut any = false;
        for turn in &turns {
            let turn: Vec<u32> = turn.iter().copied().filter(|p| w.around.of(*p).iter().any(|c| awake[*c as usize])).collect();
            let new = par::ranges(turn.len(), 4, |r| {
                r.map(|i| if late() { None } else { Near::new(&w, turn[i]).descend(&holds[turn[i] as usize], &most) }).collect::<Vec<_>>()
            });
            for (p, q) in turn.iter().zip(new.into_iter().flatten()) {
                if let Some(q) = q {
                    w.points[*p as usize] = q;
                    w.refresh(*p);
                    w.around.of(*p).iter().for_each(|c| stirred[*c as usize] = true);
                    (moved[*p as usize], any) = (true, true);
                }
            }
        }
        awake = stirred;
        if !any {
            break;
        }
    }
    let mut new = mesh.clone();
    new.points = std::mem::take(&mut w.points);
    (new, moved.iter().filter(|m| **m).count())
}

/// The mean, the 99th percentile and the worst of what is lowered, before and after.
pub fn compare(before: &Mesh, after: &Mesh) -> String {
    let (a, b) = (quality::measure(before), quality::measure(after));
    let spread = |m: &quality::Measure| {
        let mut v = m.values.clone();
        v.sort_unstable_by(f64::total_cmp);
        [v.iter().sum::<f64>() / v.len() as f64, v[(v.len() - 1) * 99 / 100], v[v.len() - 1]]
    };
    let mut out = format!("{:24}{:>11}{:>22}{:>22}\n", "", "mean", "99th percentile", "worst");
    for name in ["non-orthogonality", "skewness", "face warpage", "volume ratio"] {
        let find = |l: &[quality::Measure]| spread(l.iter().find(|m| m.name == name).unwrap());
        let (x, y) = (find(&a), find(&b));
        out += &format!("{name:18}");
        for k in 0..3 {
            out += &format!("{:>10.3} -> {:<8.3}", x[k], y[k]);
        }
        out.push('\n');
    }
    out
}
