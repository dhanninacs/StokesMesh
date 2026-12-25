//! How good a mesh is, by many measures, and where it is worst.

use crate::build::outward;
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
        let mut all: Vec<(usize, f64)> = self.values.iter().copied().enumerate().collect();
        all.sort_by(|a, b| if self.low_is_bad { a.1.total_cmp(&b.1) } else { b.1.total_cmp(&a.1) });
        all.truncate(n);
        all
    }
}

pub fn measure(mesh: &Mesh) -> Vec<Measure> {
    let g = mesh.geometry();
    let inner = mesh.n_internal();
    let nf = mesh.faces.len();
    let at = |p: u32| mesh.points[p as usize];
    let mut out: Vec<Measure> = vec![];

    let (mut angle, mut skew, mut weight, mut growth) = (vec![0.0; nf], vec![0.0; nf], vec![0.5; nf], vec![1.0; nf]);
    let (mut warp, mut corner_low, mut corner_high) = (vec![0.0; nf], vec![0.0; nf], vec![0.0; nf]);
    let mut stretch = vec![1.0; nf];
    let mut orthogonal = vec![1.0f64; mesh.n_cells()];
    for i in 0..nf {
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
            angle[i] = (dot(d, n) / norm(d).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees();
            let (x, y) = (dot(n, sub(c, o)).abs(), dot(n, sub(g.cell_centre[nb], c)).abs());
            weight[i] = x.min(y) / (x + y).max(1e-300);
            let (v, w) = (g.cell_volume[mesh.owner[i] as usize].abs(), g.cell_volume[nb].abs());
            growth[i] = v.max(w) / v.min(w).max(1e-300);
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
        skew[i] = norm(off) / reach;

        let k = f.len();
        let edges: Vec<V3> = (0..k).map(|j| sub(at(f[(j + 1) % k]), at(f[j]))).collect();
        let size = norm(a).sqrt().max(1e-300);
        warp[i] = f.iter().map(|p| dot(n, sub(at(*p), c)).abs()).fold(0.0, f64::max) / size;
        let corners: Vec<f64> = (0..k)
            .map(|j| {
                let (x, y) = (edges[j], mul(edges[(j + k - 1) % k], -1.0));
                let turn = dot(cross(x, y), n).atan2(dot(x, y)).to_degrees();
                if turn < 0.0 {
                    turn + 360.0
                } else {
                    turn
                }
            })
            .collect();
        corner_low[i] = corners.iter().copied().fold(f64::MAX, f64::min);
        corner_high[i] = corners.iter().copied().fold(0.0, f64::max);
        let lengths = edges.iter().map(|e| norm(*e));
        stretch[i] = lengths.clone().fold(0.0, f64::max) / lengths.fold(f64::MAX, f64::min).max(1e-300);

        let mut see = |cell: usize, sign: f64, other: Option<V3>| {
            let here = g.cell_centre[cell];
            let to_face = sub(c, here);
            let mut q = sign * dot(n, to_face) / norm(to_face).max(1e-300);
            if let Some(there) = other {
                let across = sub(there, here);
                q = q.min(sign * dot(n, across) / norm(across).max(1e-300));
            }
            orthogonal[cell] = orthogonal[cell].min(q);
        };
        let nb = (i < inner).then(|| mesh.neighbour[i] as usize);
        see(mesh.owner[i] as usize, 1.0, nb.map(|x| g.cell_centre[x]));
        if let Some(x) = nb {
            see(x, -1.0, Some(o));
        }
    }

    let n = mesh.n_cells();
    let (mut aspect, mut pyramid, mut openness) = (vec![1.0; n], vec![0.0; n], vec![0.0; n]);
    let (mut determinant, mut faces_per_cell, mut edge_ratio) = (vec![1.0; n], vec![0.0; n], vec![1.0; n]);
    let mut dihedral = vec![0.0; n];
    for (c, cell) in mesh.cells().iter().enumerate() {
        faces_per_cell[c] = cell.len() as f64;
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
            low = low.min(dot(a, sub(g.face_centre[*f as usize], g.cell_centre[c])) / 3.0);
            for (j, row) in tensor.iter_mut().enumerate() {
                for (k, x) in row.iter_mut().enumerate() {
                    *x += a[j] * a[k];
                }
            }
        }
        let v = g.cell_volume[c].abs().max(1e-300);
        pyramid[c] = low / v;
        openness[c] = norm(total) / sum.max(1e-300);
        // As checkMesh: the cell's shadow in each direction, and its surface against that of a cube
        let (hi, lo) = (size[0].max(size[1]).max(size[2]), size[0].min(size[1]).min(size[2]));
        aspect[c] = (hi / lo.max(1e-300)).max(sum / 6.0 / v.powf(2.0 / 3.0));
        let t = tensor;
        let det = t[0][0] * (t[1][1] * t[2][2] - t[1][2] * t[2][1]) - t[0][1] * (t[1][0] * t[2][2] - t[1][2] * t[2][0])
            + t[0][2] * (t[1][0] * t[2][1] - t[1][1] * t[2][0]);
        let mean_square = (t[0][0] + t[1][1] + t[2][2]) / 3.0;
        determinant[c] = det / mean_square.powi(3).max(1e-300);

        let loops = outward(mesh, cell);
        let (mut long, mut short) = (0.0f64, f64::MAX);
        let mut along: std::collections::HashMap<(u32, u32), usize> = Default::default();
        for (j, f) in loops.iter().enumerate() {
            for k in 0..f.len() {
                let (p, q) = (f[k], f[(k + 1) % f.len()]);
                let l = dist(at(p), at(q));
                long = long.max(l);
                short = short.min(l);
                along.insert((p, q), j);
                if let Some(other) = along.get(&(q, p)).copied() {
                    let normal = |x: usize| {
                        let (f, out) = cell[x];
                        mul(unit(g.face_area[f as usize]), if out { 1.0 } else { -1.0 })
                    };
                    let turn = dot(normal(j), normal(other)).clamp(-1.0, 1.0).acos().to_degrees();
                    let middle = |x: usize| g.face_centre[cell[x].0 as usize];
                    let folded = dot(normal(j), sub(middle(other), middle(j))) > 1e-12 * long;
                    dihedral[c] = f64::max(dihedral[c], if folded { 180.0 + turn } else { 180.0 - turn });
                }
            }
        }
        edge_ratio[c] = long / short.max(1e-300);
    }

    let mut push = |name, low_is_bad, on_faces, values| out.push(Measure { name, low_is_bad, on_faces, values });
    push("non-orthogonality", false, true, angle);
    push("skewness", false, true, skew);
    push("interpolation weight", true, true, weight);
    push("volume ratio", false, true, growth);
    push("face warpage", false, true, warp);
    push("smallest face corner", true, true, corner_low);
    push("largest face corner", false, true, corner_high);
    push("face edge ratio", false, true, stretch);
    push("orthogonal quality", true, false, orthogonal);
    push("aspect ratio", false, false, aspect);
    push("determinant", true, false, determinant);
    push("smallest pyramid", true, false, pyramid);
    push("openness", false, false, openness);
    push("largest corner between faces", false, false, dihedral);
    push("cell edge ratio", false, false, edge_ratio);
    push("faces per cell", false, false, faces_per_cell);
    push("volume", true, false, g.cell_volume.clone());
    out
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
    for (i, m) in measure(mesh).iter().enumerate() {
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
    s.push_str("\n ]\n}\n");
    s
}
