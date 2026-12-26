//! A part turned so that one of its flat patches faces along an axis, and its mesh turned back afterwards: cells cut
//! from a grid then lie along that patch, however the part is tilted.

use crate::mesh::{Mesh, Result};
use crate::surface::Surface;
use crate::vec3::*;
use std::path::Path;

/// The directions that become x, y and z.
pub type Frame = [V3; 3];

fn turned(p: V3, f: &Frame) -> V3 {
    f.map(|e| dot(e, p))
}

/// Of the ways the patch's normal and its longest straight side can go along the axes, the one that turns least.
pub fn align(s: &Surface, patch: &str) -> Result<(Surface, Frame)> {
    let solid = s.names.iter().position(|n| n == patch).ok_or_else(|| format!("The surface has no patch {patch}"))? as u32;
    let its: Vec<usize> = (0..s.triangles.len()).filter(|t| s.solid[*t] == solid).collect();
    let whole = its.iter().fold([0.0; 3], |a, t| add(a, s.area(*t)));
    let sum: f64 = its.iter().map(|t| norm(s.area(*t))).sum();
    if sum <= 0.0 || norm(whole) < 0.9999 * sum {
        return Err(format!("The patch {patch} is not flat, so no cells can lie along it"));
    }
    let n = unit(whole);
    // Its rim, each direction with the length that runs along it or square to it
    let mut sides: Vec<V3> = vec![];
    for ((a, b), list) in s.edges() {
        if list.iter().filter(|(t, _)| s.solid[*t as usize] == solid).count() == 1 {
            let d = sub(s.points[b as usize], s.points[a as usize]);
            sides.push(sub(d, mul(n, dot(n, d))));
        }
    }
    let along = |d: V3| -> f64 {
        let (u, v) = (unit(d), unit(cross(n, d)));
        sides.iter().filter(|x| dot(unit(**x), u).abs().max(dot(unit(**x), v).abs()) > 0.9999).map(|x| norm(*x)).sum()
    };
    let best = sides.iter().filter(|d| norm(**d) > 0.0).map(|d| (along(*d), *d)).max_by(|a, b| a.0.total_cmp(&b.0));
    let d = unit(best.ok_or("The patch has no rim")?.1);
    let e = cross(n, d);
    let mut frame = None;
    for (i, sign) in (0..3).flat_map(|i| [(i, 1.0), (i, -1.0)]) {
        for (x, y) in [(d, e), (e, mul(d, -1.0)), (mul(d, -1.0), mul(e, -1.0)), (mul(e, -1.0), d)] {
            // n, x, y are right-handed, and stay so when the axis is taken backwards with x and y exchanged
            let (a, b) = if sign > 0.0 { (x, y) } else { (y, x) };
            let mut f = [[0.0; 3]; 3];
            f[i] = mul(n, sign);
            f[(i + 1) % 3] = a;
            f[(i + 2) % 3] = b;
            let trace = f[0][0] + f[1][1] + f[2][2];
            if frame.as_ref().is_none_or(|(t, _)| trace > *t + 1e-9) {
                frame = Some((trace, f));
            }
        }
    }
    let frame = frame.unwrap().1;
    let mut new = s.clone();
    for p in &mut new.points {
        *p = turned(*p, &frame);
    }
    Ok((new, frame))
}

pub fn angle(f: &Frame) -> f64 {
    ((f[0][0] + f[1][1] + f[2][2] - 1.0) / 2.0).clamp(-1.0, 1.0).acos().to_degrees()
}

pub fn back(mesh: &mut Mesh, f: &Frame) {
    for p in &mut mesh.points {
        let q = *p;
        *p = (0..3).fold([0.0; 3], |a, k| add(a, mul(f[k], q[k])));
    }
}

pub fn save(path: &Path, f: &Frame) -> Result<()> {
    let text: String = f.iter().map(|e| format!("{:e} {:e} {:e}\n", e[0], e[1], e[2])).collect();
    std::fs::write(path, text).map_err(|e| format!("Cannot write {}: {e}", path.display()))
}

pub fn load(path: &Path) -> Result<Frame> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("Cannot read {}: {e}", path.display()))?;
    let x: Vec<f64> = text.split_whitespace().filter_map(|w| w.parse().ok()).collect();
    let bad = || format!("{} does not hold three directions square to each other", path.display());
    let [a, b, c, d, e, f, g, h, i] = x[..] else { return Err(bad()) };
    let frame = [[a, b, c], [d, e, f], [g, h, i]];
    let square = (0..3).all(|i| (0..3).all(|j| (dot(frame[i], frame[j]) - f64::from(i == j)).abs() < 1e-9));
    square.then_some(frame).ok_or_else(bad)
}
