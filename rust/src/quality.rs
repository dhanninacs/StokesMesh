//! How good a mesh is, by many measures, and where it is worst.

use crate::build::outward;
use crate::fill::par;
use crate::improve::flatness;
use crate::mesh::*;
use crate::vec3::*;
use std::fmt::Write as _;

pub struct Measure {
    pub name: &'static str,
    /// Is a small number the bad one?
    pub low_is_bad: bool,
    pub on_faces: bool,
    pub values: Vec<f64>,
}

impl Measure {
    pub fn worst(&self, n: usize) -> Vec<(usize, f64)> {
        let order = |a: &(usize, f64), b: &(usize, f64)| {
            let by = if self.low_is_bad { a.1.total_cmp(&b.1) } else { b.1.total_cmp(&a.1) };
            by.then(a.0.cmp(&b.0))
        };
        let mut all: Vec<(usize, f64)> = self.values.iter().copied().enumerate().collect();
        if n > 0 && n < all.len() {
            all.select_nth_unstable_by(n - 1, order);
        }
        all.truncate(n);
        all.sort_unstable_by(order);
        all
    }
}

/// The faces of every cell, as `Mesh::cells` lists them.
pub type Cells = [Vec<(u32, bool)>];

pub fn measure(mesh: &Mesh) -> Vec<Measure> {
    measure_with(mesh, &mesh.geometry(), &mesh.cells())
}

/// The same, for one who has the geometry and the cells already.
pub fn measure_with(mesh: &Mesh, g: &Geometry, cells: &Cells) -> Vec<Measure> {
    let inner = mesh.n_internal();
    let nf = mesh.faces.len();
    let at = |p: u32| mesh.points[p as usize];
    let mut out: Vec<Measure> = vec![];

    let of_faces = par::map(nf, |i| {
        let (mut angle, mut weight, mut growth) = (0.0, 0.5, 1.0);
        let f = &mesh.faces[i];
        let (c, a) = (g.face_centre[i], g.face_area[i]);
        let n = unit(a);
        let o = g.cell_centre[mesh.owner[i] as usize];
        let d = if i < inner {
            sub(g.cell_centre[mesh.neighbour[i] as usize], o)
        } else {
            mul(n, dot(n, sub(c, o)))
        };
        if i < inner {
            let nb = mesh.neighbour[i] as usize;
            angle = (dot(d, n) / norm(d).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees();
            let (x, y) = (dot(n, sub(c, o)).abs(), dot(n, sub(g.cell_centre[nb], c)).abs());
            weight = x.min(y) / (x + y).max(1e-300);
            let (v, w) = (g.cell_volume[mesh.owner[i] as usize].abs(), g.cell_volume[nb].abs());
            growth = v.max(w) / v.min(w).max(1e-300);
        }
        // Distance from where the line between the centres crosses the face to the middle of the face,
        // over the size of the face in that direction, as checkMesh has it
        let from = sub(c, o);
        let off = sub(from, mul(d, dot(a, from) / (dot(a, d) + 1e-300)));
        let to = unit(off);
        let mut reach = if i < inner { 0.2 } else { 0.4 } * norm(d) + 1e-300;
        for p in f {
            reach = reach.max(dot(to, sub(at(*p), c)).abs());
        }
        let skew = norm(off) / reach;

        let k = f.len();
        let edge = |j: usize| sub(at(f[(j + 1) % k]), at(f[j % k]));
        let size = norm(a).sqrt().max(1e-300);
        let warp = f.iter().map(|p| dot(n, sub(at(*p), c)).abs()).fold(0.0, f64::max) / size;
        let (mut low, mut high) = (f64::MAX, 0.0f64);
        let (mut long, mut short) = (0.0f64, f64::MAX);
        for j in 0..k {
            let (x, y) = (edge(j), mul(edge(j + k - 1), -1.0));
            let turn = dot(cross(x, y), n).atan2(dot(x, y)).to_degrees();
            let turn = if turn < 0.0 { turn + 360.0 } else { turn };
            (low, high) = (low.min(turn), high.max(turn));
            let length = norm(x);
            (long, short) = (long.max(length), short.min(length));
        }
        let flat = flatness(norm(a), || f.iter().map(|p| at(*p)));
        [angle, skew, weight, growth, warp, low, high, long / short.max(1e-300), flat]
    });

    let n = mesh.n_cells();
    let of_cells = par::map(n, |c| {
        let cell = &cells[c];
        let mut orthogonal = 1.0f64;
        let (mut total, mut size, mut low) = ([0.0; 3], [0.0; 3], f64::MAX);
        let mut tensor = [[0.0; 3]; 3];
        let mut sum = 0.0;
        for (f, out) in cell {
            let sign = if *out { 1.0 } else { -1.0 };
            let a = mul(g.face_area[*f as usize], sign);
            total = add(total, a);
            sum += norm(a);
            for k in 0..3 {
                size[k] += a[k].abs();
            }
            let to_face = sub(g.face_centre[*f as usize], g.cell_centre[c]);
            low = low.min(dot(a, to_face) / 3.0);
            let along = |to: V3| sign * dot(unit(g.face_area[*f as usize]), to) / norm(to).max(1e-300);
            orthogonal = orthogonal.min(along(to_face));
            if (*f as usize) < inner {
                let other = if *out { mesh.neighbour[*f as usize] } else { mesh.owner[*f as usize] };
                orthogonal = orthogonal.min(along(sub(g.cell_centre[other as usize], g.cell_centre[c])));
            }
            for (j, row) in tensor.iter_mut().enumerate() {
                for (k, x) in row.iter_mut().enumerate() {
                    *x += a[j] * a[k];
                }
            }
        }
        let v = g.cell_volume[c].abs().max(1e-300);
        let pyramid = low / v;
        let openness = norm(total) / sum.max(1e-300);
        // As checkMesh: the cell's shadow in each direction, and its surface against that of a cube
        let (hi, lo) = (size[0].max(size[1]).max(size[2]), size[0].min(size[1]).min(size[2]));
        let aspect = (hi / lo.max(1e-300)).max(sum / 6.0 / v.powf(2.0 / 3.0));
        let t = tensor;
        let det = t[0][0] * (t[1][1] * t[2][2] - t[1][2] * t[2][1]) - t[0][1] * (t[1][0] * t[2][2] - t[1][2] * t[2][0])
            + t[0][2] * (t[1][0] * t[2][1] - t[1][1] * t[2][0]);
        let mean_square = (t[0][0] + t[1][1] + t[2][2]) / 3.0;
        let determinant = det / mean_square.powi(3).max(1e-300);

        let loops = outward(mesh, cell);
        let (mut long, mut short) = (0.0f64, f64::MAX);
        let mut along: Vec<(u32, u32, usize)> = Vec::with_capacity(32);
        let mut dihedral = 0.0f64;
        for (j, f) in loops.iter().enumerate() {
            for k in 0..f.len() {
                let (p, q) = (f[k], f[(k + 1) % f.len()]);
                let l = dist(at(p), at(q));
                long = long.max(l);
                short = short.min(l);
                along.push((p, q, j));
                if let Some(other) = along.iter().rev().find(|e| (e.0, e.1) == (q, p)).map(|e| e.2) {
                    let normal = |x: usize| {
                        let (f, out) = cell[x];
                        mul(unit(g.face_area[f as usize]), if out { 1.0 } else { -1.0 })
                    };
                    let turn = dot(normal(j), normal(other)).clamp(-1.0, 1.0).acos().to_degrees();
                    let middle = |x: usize| g.face_centre[cell[x].0 as usize];
                    let folded = dot(normal(j), sub(middle(other), middle(j))) > 1e-12 * long;
                    dihedral = dihedral.max(if folded { 180.0 + turn } else { 180.0 - turn });
                }
            }
        }
        [orthogonal, aspect, determinant, pyramid, openness, dihedral, long / short.max(1e-300), cell.len() as f64]
    });
    let face = |k: usize| of_faces.iter().map(|v| v[k]).collect::<Vec<f64>>();
    let cell = |k: usize| of_cells.iter().map(|v| v[k]).collect::<Vec<f64>>();

    let mut push = |name, low_is_bad, on_faces, values| out.push(Measure { name, low_is_bad, on_faces, values });
    push("non-orthogonality", false, true, face(0));
    push("skewness", false, true, face(1));
    push("interpolation weight", true, true, face(2));
    push("volume ratio", false, true, face(3));
    push("face warpage", false, true, face(4));
    push("smallest face corner", true, true, face(5));
    push("largest face corner", false, true, face(6));
    push("face edge ratio", false, true, face(7));
    push("face flatness", true, true, face(8));
    push("orthogonal quality", true, false, cell(0));
    push("aspect ratio", false, false, cell(1));
    push("determinant", true, false, cell(2));
    push("smallest pyramid", true, false, cell(3));
    push("openness", false, false, cell(4));
    push("largest corner between faces", false, false, cell(5));
    push("cell edge ratio", false, false, cell(6));
    push("faces per cell", false, false, cell(7));
    push("volume", true, false, g.cell_volume.clone());
    out
}

/// What flow solvers ask of a mesh: a measure, its limit, how many faces or cells miss it, and the worst.
#[derive(Clone)]
pub struct Target {
    pub name: &'static str,
    pub limit: f64,
    pub least: bool,
    pub on_faces: bool,
    pub missed: usize,
    pub worst: f64,
}

/// The limits in use for finite volumes on any kind of cell. `checkMesh` looks at the first two alone.
const ASKED: [(&str, f64); 5] =
    [("non-orthogonality", 70.0), ("skewness", 4.0), ("orthogonal quality", 0.1), ("volume ratio", 100.0), ("face flatness", crate::solver::BENT)];

/// The same as `targets` of all measures, without the others: a small part of the time.
pub fn asked(mesh: &Mesh) -> Vec<Target> {
    let g = mesh.geometry();
    let inner = mesh.n_internal();
    let of_faces = par::map(mesh.faces.len(), |i| {
        let (c, a) = (g.face_centre[i], g.face_area[i]);
        let n = unit(a);
        let o = mesh.owner[i] as usize;
        let from = sub(c, g.cell_centre[o]);
        let along = |to: V3| dot(n, to) / norm(to).max(1e-300);
        let (mut angle, mut growth, mut own, mut other) = (0.0, 1.0, along(from), f64::MAX);
        let d = if i < inner {
            let nb = mesh.neighbour[i] as usize;
            let d = sub(g.cell_centre[nb], g.cell_centre[o]);
            let turn = along(d);
            angle = turn.clamp(-1.0, 1.0).acos().to_degrees();
            own = own.min(turn);
            other = along(sub(g.cell_centre[nb], c)).min(turn);
            let (v, w) = (g.cell_volume[o].abs(), g.cell_volume[nb].abs());
            growth = v.max(w) / v.min(w).max(1e-300);
            d
        } else {
            mul(n, dot(n, from))
        };
        let off = sub(from, mul(d, dot(a, from) / (dot(a, d) + 1e-300)));
        let to = unit(off);
        let mut reach = if i < inner { 0.2 } else { 0.4 } * norm(d) + 1e-300;
        for p in &mesh.faces[i] {
            reach = reach.max(dot(to, sub(mesh.points[*p as usize], c)).abs());
        }
        let flat = flatness(norm(a), || mesh.faces[i].iter().map(|p| mesh.points[*p as usize]));
        [angle, norm(off) / reach, growth, own, other, flat]
    });
    let mut cells = vec![1.0f64; mesh.n_cells()];
    for (i, x) in of_faces.iter().enumerate() {
        let c = &mut cells[mesh.owner[i] as usize];
        *c = c.min(x[3]);
        if i < inner {
            let c = &mut cells[mesh.neighbour[i] as usize];
            *c = c.min(x[4]);
        }
    }
    let face = |k: usize| of_faces.iter().map(|v| v[k]).collect::<Vec<f64>>();
    let of = |name, low_is_bad, on_faces, values| Measure { name, low_is_bad, on_faces, values };
    targets(&[
        of("non-orthogonality", false, true, face(0)),
        of("skewness", false, true, face(1)),
        of("volume ratio", false, true, face(2)),
        of("face flatness", true, true, face(5)),
        of("orthogonal quality", true, false, cells),
    ])
}

pub fn targets(measures: &[Measure]) -> Vec<Target> {
    let of = |(name, limit): &(&'static str, f64)| {
        let m = measures.iter().find(|m| m.name == *name)?;
        let over = |x: &&f64| if m.low_is_bad { **x < *limit } else { **x > *limit };
        let worst = m.worst(1).first()?.1;
        Some(Target { name, limit: *limit, least: m.low_is_bad, on_faces: m.on_faces, missed: m.values.iter().filter(over).count(), worst })
    };
    ASKED.iter().filter_map(of).collect()
}

/// The same in words, a line for each.
pub fn against(targets: &[Target]) -> String {
    let mut s = String::new();
    for t in targets {
        let (end, side) = if t.least { ("lowest", "under") } else { ("highest", "over") };
        let what = if t.on_faces { "faces" } else { "cells" };
        let many = if t.missed == 0 { "none".into() } else { t.missed.to_string() };
        let _ = writeln!(s, "  {:<28} {end} {:.3}, {many} of the {what} {side} {}", t.name, t.worst, t.limit);
    }
    s
}

fn number(x: f64) -> String {
    if x.is_finite() {
        format!("{x:.6e}")
    } else {
        "null".into()
    }
}

/// Every measure with its range, its spread and the places where it is worst, as JSON.
pub fn report(mesh: &Mesh, worst: usize) -> String {
    let g = mesh.geometry();
    let mut s = format!(
        "{{\n \"cells\": {},\n \"faces\": {},\n \"points\": {},\n \"volume\": {},\n \"shapes\": {{",
        mesh.n_cells(),
        mesh.faces.len(),
        mesh.points.len(),
        number(g.cell_volume.iter().sum())
    );
    for (i, (name, n)) in crate::convert::count_shapes(mesh).iter().enumerate() {
        let _ = write!(s, "{}\"{name}\": {n}", if i > 0 { ", " } else { "" });
    }
    s.push_str("},\n \"measures\": [");
    let measures = measure_with(mesh, &g, &mesh.cells());
    for (i, m) in measures.iter().enumerate() {
        let mut sorted = m.values.clone();
        sorted.sort_by(f64::total_cmp);
        let at = |q: f64| number(sorted[((sorted.len() - 1) as f64 * q) as usize]);
        let _ = write!(
            s,
            "{}\n  {{\"name\": \"{}\", \"of\": \"{}\", \"bad\": \"{}\", \"min\": {}, \"mean\": {}, \"max\": {}, \"p05\": {}, \"p50\": {}, \"p95\": {}, \"worst\": [",
            if i > 0 { "," } else { "" },
            m.name,
            if m.on_faces { "faces" } else { "cells" },
            if m.low_is_bad { "low" } else { "high" },
            at(0.0),
            number(sorted.iter().sum::<f64>() / sorted.len() as f64),
            at(1.0),
            at(0.05),
            at(0.5),
            at(0.95)
        );
        for (j, (k, v)) in m.worst(worst).iter().enumerate() {
            let p = if m.on_faces { g.face_centre[*k] } else { g.cell_centre[*k] };
            let _ = write!(
                s,
                "{}{{\"index\": {k}, \"value\": {}, \"at\": [{}, {}, {}]}}",
                if j > 0 { ", " } else { "" },
                number(*v),
                number(p[0]),
                number(p[1]),
                number(p[2])
            );
        }
        s.push_str("]}");
    }
    s.push_str("\n ],\n \"targets\": [");
    for (i, t) in targets(&measures).iter().enumerate() {
        let _ = write!(
            s,
            "{}\n  {{\"name\": \"{}\", \"of\": \"{}\", \"{}\": {}, \"missed\": {}, \"worst\": {}}}",
            if i > 0 { "," } else { "" },
            t.name,
            if t.on_faces { "faces" } else { "cells" },
            if t.least { "least" } else { "most" },
            t.limit,
            t.missed,
            number(t.worst)
        );
    }
    s.push_str("\n ]\n}\n");
    s
}
