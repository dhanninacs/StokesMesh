//! Swept meshes: a body with the same outline all the way through is meshed in the plane by cartesian2DMesh and
//! carried along it in as many layers as wanted.
//!
//! `prepare` looks for the direction, turns it upright and writes the outline as the ribbon cartesian2DMesh takes.
//! `finish` turns the mesh of one layer it makes into the whole body and puts it back in its place.

use crate::build::*;
use crate::mesh::*;
use crate::surface::*;
use crate::vec3::*;
use std::collections::{BTreeMap, HashMap};
use std::path::Path;

/// How a body is swept.
#[derive(Clone, Debug, PartialEq)]
pub struct Sweep {
    pub direction: V3,
    /// Heights of the two ends along the direction.
    pub from: f64,
    pub to: f64,
}

const FLAT: f64 = 1e-4;

/// Is every triangle either a part of one of two ends or along the direction?
fn fits(s: &Surface, normals: &[V3], d: V3) -> Option<Sweep> {
    let mut levels: Vec<f64> = vec![];
    let (low, high) = bounds(s.points.iter().copied());
    let near = 1e-6 * dist(low, high);
    for (t, n) in s.triangles.iter().zip(normals) {
        let c = dot(*n, d).abs();
        if c > 1.0 - FLAT {
            for p in t {
                let h = dot(s.points[*p as usize], d);
                if !levels.iter().any(|l| (l - h).abs() < near) {
                    levels.push(h);
                }
            }
            if levels.len() > 2 {
                return None;
            }
        } else if c > 1e-3 {
            return None;
        }
    }
    levels.sort_by(f64::total_cmp);
    match levels[..] {
        [from, to] => Some(Sweep { direction: d, from, to }),
        _ => None,
    }
}

/// The direction a body can be swept in. Of several, the longest way through, or the shortest for thin parts.
pub fn find(s: &Surface, wanted: Option<V3>, thin: bool) -> Result<Sweep> {
    let normals: Vec<V3> = (0..s.triangles.len()).map(|t| unit(s.area(t))).collect();
    let mut ways: Vec<V3> = vec![];
    if let Some(d) = wanted {
        ways.push(unit(d));
    } else {
        for n in &normals {
            // One of each pair of opposite directions
            let sign = if n.iter().find(|x| x.abs() > 1e-6).copied().unwrap_or(1.0) < 0.0 { -1.0 } else { 1.0 };
            let n = mul(*n, sign);
            if !ways.iter().any(|w| dot(*w, n) > 1.0 - FLAT) {
                ways.push(n);
            }
            if ways.len() > 500 {
                break;
            }
        }
    }
    let found = ways.into_iter().filter_map(|d| fits(s, &normals, d));
    let length = |w: &Sweep| if thin { w.from - w.to } else { w.to - w.from };
    found.max_by(|a, b| length(a).total_cmp(&length(b))).ok_or_else(|| {
        "This body cannot be swept: no direction has the same outline from one flat end to the other".into()
    })
}

/// Turn the direction upright, and back.
pub fn upright(d: V3) -> (V3, f64) {
    let z = [0.0, 0.0, 1.0];
    let axis = cross(d, z);
    if norm(axis) < 1e-12 {
        ([1.0, 0.0, 0.0], if d[2] > 0.0 { 0.0 } else { std::f64::consts::PI })
    } else {
        (axis, norm(axis).atan2(dot(d, z)))
    }
}

/// The outline as a ribbon standing on the plane, as high as `thickness`.
pub fn ribbon(s: &Surface, sweep: &Sweep, thickness: f64) -> Result<Surface> {
    let (axis, angle) = upright(sweep.direction);
    let near = 1e-6 * (sweep.to - sweep.from).max(1e-300) + 1e-9 * norm(s.points[0]);
    let low = |p: u32| (dot(s.points[p as usize], sweep.direction) - sweep.from).abs() < near.max(1e-12);
    let mut out = Surface { names: s.names.clone(), ..Default::default() };
    let mut number: BTreeMap<u32, u32> = BTreeMap::new();
    for (i, t) in s.triangles.iter().enumerate() {
        if dot(unit(s.area(i)), sweep.direction).abs() > 0.5 {
            continue;
        }
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            if !(low(a) && low(b)) {
                continue;
            }
            let [a, b] = [a, b].map(|p| {
                *number.entry(p).or_insert_with(|| {
                    let mut q = turn(s.points[p as usize], axis, angle);
                    q[2] = 0.0;
                    out.points.push(q);
                    q[2] = thickness;
                    out.points.push(q);
                    out.points.len() as u32 - 2
                })
            });
            out.triangles.extend([[a, b, b + 1], [a, b + 1, a + 1]]);
            out.solid.extend([s.solid[i]; 2]);
        }
    }
    if out.triangles.is_empty() {
        return Err("The sides of this body have no edges along its end".into());
    }
    Ok(out)
}

/// Heights of the layers from 0 to 1. Cells grow by `ratio` away from the first end, or from both.
pub fn heights(n: usize, ratio: f64, both: bool) -> Vec<f64> {
    let size = |i: usize| ratio.powi(if both { i.min(n - 1 - i) } else { i } as i32);
    let total: f64 = (0..n).map(size).sum();
    let mut at = vec![0.0];
    for i in 0..n {
        at.push(at[i] + size(i) / total);
    }
    at[n] = 1.0;
    at
}

/// The body from its mesh of one layer. `original` is the surface it was prepared from, which names the two ends.
/// With `flat` both ends go to that patch, of type `empty`: a mesh for a run in two dimensions.
pub fn finish(mesh: &Mesh, original: &Surface, sweep: &Sweep, at: &[f64], flat: Option<&str>) -> Result<Mesh> {
    // Points at the foot of the one layer
    let top = mesh.points.iter().map(|p| p[2]).fold(f64::MIN, f64::max);
    let foot = mesh.points.iter().map(|p| p[2]).fold(f64::MAX, f64::min);
    let middle = 0.5 * (top + foot);
    let (axis, angle) = upright(sweep.direction);
    let mut b = Builder { patches: vec![], ..Default::default() };
    let mut id: HashMap<u32, u32> = HashMap::new();
    for (i, p) in mesh.points.iter().enumerate() {
        if p[2] < middle {
            id.insert(i as u32, b.points.len() as u32);
            for z in at {
                let h = sweep.from + (sweep.to - sweep.from) * z;
                b.points.push(turn([p[0], p[1], h], axis, -angle));
            }
        }
    }
    let is_foot = |f: &[u32]| f.iter().all(|p| id.contains_key(p));
    let names: Vec<String> = original.names.clone();
    let patch = |b: &mut Builder, name: &str, kind: &str| {
        b.patches.iter().position(|p| p.name == name).unwrap_or_else(|| {
            b.patches.push(Patch { name: name.into(), kind: kind.into(), extra: vec![], start: 0, size: 0 });
            b.patches.len() - 1
        })
    };
    // Which patch each outer edge of the foot is on
    let mut side: HashMap<(u32, u32), usize> = HashMap::new();
    for f in mesh.n_internal()..mesh.faces.len() {
        let q = &mesh.faces[f];
        let low: Vec<u32> = q.iter().copied().filter(|p| id.contains_key(p)).collect();
        if low.len() == 2 {
            let own = &mesh.patches[mesh.patch_of(f)];
            let p = patch(&mut b, &own.name, if own.kind == "empty" { "patch" } else { &own.kind });
            side.insert((low[0].min(low[1]), low[0].max(low[1])), p);
        }
    }
    let tree = Tree::new(original);
    let n = at.len() as u32 - 1;
    let mut columns = 0;
    for f in mesh.n_internal()..mesh.faces.len() {
        let q = &mesh.faces[f];
        if !is_foot(q) {
            continue;
        }
        columns += 1;
        // This face points down, out of its cell
        let base: Vec<u32> = q.iter().map(|p| id[p]).collect();
        for l in 0..n {
            let down: Vec<u32> = base.iter().map(|p| p + l).collect();
            let up = reversed(&base.iter().map(|p| p + l + 1).collect::<Vec<_>>());
            for (end, face) in [(l == 0, &down), (l + 1 == n, &up)] {
                if let (true, Some(name)) = (end, flat) {
                    let p = patch(&mut b, name, "empty");
                    b.boundary(face, p);
                } else if end {
                    let c = face_geometry(&b.points, face).0;
                    let t = tree.nearest(c, f64::MAX).ok_or("the surface has no triangles")?.0;
                    let name = &names[original.solid[t as usize] as usize];
                    let p = patch(&mut b, name, "patch");
                    b.boundary(face, p);
                }
            }
            let mut cell = vec![down, up];
            for k in 0..base.len() {
                let (i, j) = (k, (k + 1) % base.len());
                let quad = vec![base[j] + l, base[i] + l, base[i] + l + 1, base[j] + l + 1];
                if let Some(p) = side.get(&(q[i].min(q[j]), q[i].max(q[j]))) {
                    b.boundary(&quad, *p);
                }
                cell.push(quad);
            }
            b.cells.push(cell);
        }
    }
    if columns == 0 {
        return Err("The mesh to sweep is not one cartesian2DMesh made: it has no faces at its foot".into());
    }
    b.finish()
}

/// What `finish` needs to know, kept beside the surface.
pub fn save(path: &Path, w: &Sweep) -> Result<()> {
    let d = w.direction;
    let text = format!("{:.17e} {:.17e} {:.17e} {:.17e} {:.17e}\n", d[0], d[1], d[2], w.from, w.to);
    std::fs::write(path, text).map_err(|e| format!("Cannot write {}: {e}", path.display()))
}

pub fn load(path: &Path) -> Result<Sweep> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("Cannot read {}: {e}", path.display()))?;
    let v: Vec<f64> = text.split_whitespace().filter_map(|x| x.parse().ok()).collect();
    match v[..] {
        [a, b, c, from, to] if to > from => Ok(Sweep { direction: unit([a, b, c]), from, to }),
        _ => Err(format!("{} is not from sweep-prepare", path.display())),
    }
}
