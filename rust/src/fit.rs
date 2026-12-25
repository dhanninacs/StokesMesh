//! How well a mesh keeps the sharp edges and corners of the part it was made from.

use crate::mesh::{face_geometry, Mesh, Result};
use crate::surface::{Surface, Tree};
use crate::vec3::*;

pub struct Fit {
    /// Points tried along the part's sharp edges, and how many the mesh misses.
    pub tried: usize,
    pub missed: usize,
    /// The worst: how far as a share of the cell there, how far, and where.
    pub worst: (f64, f64, V3),
    /// The worst places, one for every edge that is missed somewhere.
    pub places: Vec<(f64, V3)>,
}

/// The mesh's boundary as triangles, each with the size of the face it is from.
fn skin(mesh: &Mesh) -> (Surface, Vec<f64>) {
    let mut skin = Surface { points: mesh.points.clone(), names: vec!["skin".into()], ..Default::default() };
    let mut sizes = vec![];
    for f in mesh.n_internal()..mesh.faces.len() {
        let f = &mesh.faces[f];
        let (c, a) = face_geometry(&mesh.points, f);
        skin.points.push(c);
        for i in 0..f.len() {
            skin.triangles.push([skin.points.len() as u32 - 1, f[i], f[(i + 1) % f.len()]]);
            skin.solid.push(0);
            sizes.push(norm(a).sqrt());
        }
    }
    (skin, sizes)
}

/// Measure the distance from the part's sharp edges to the mesh. An edge cut off or rounded by the mesh lies away from
/// it; one the mesh follows lies on it.
pub fn check(mesh: &Mesh, part: &Surface, degrees: f64, within: f64) -> Result<Fit> {
    let (skin, sizes) = skin(mesh);
    let tree = Tree::new(&skin);
    let sharp = degrees.to_radians().cos();
    let mean_size = sizes.iter().sum::<f64>() / sizes.len().max(1) as f64;
    let mut fit = Fit { tried: 0, missed: 0, worst: (0.0, 0.0, [0.0; 3]), places: vec![] };
    for ((a, b), at) in part.edges() {
        if at.len() != 2 || dot(unit(part.area(at[0].0 as usize)), unit(part.area(at[1].0 as usize))) > sharp {
            continue;
        }
        let (a, b) = (part.points[a as usize], part.points[b as usize]);
        let n = (2.0 * dist(a, b) / mean_size).ceil().clamp(1.0, 1000.0) as usize;
        let mut worst: (f64, V3) = (0.0, a);
        for i in 0..=n {
            let p = add(a, mul(sub(b, a), i as f64 / n as f64));
            let (t, _, d) = tree.nearest(p, f64::MAX).ok_or("The mesh has no boundary")?;
            let share = d / sizes[t as usize].max(1e-300);
            fit.tried += 1;
            if share > within {
                fit.missed += 1;
            }
            if share > fit.worst.0 {
                fit.worst = (share, d, p);
            }
            if share > worst.0 {
                worst = (share, p);
            }
        }
        if worst.0 > within {
            fit.places.push(worst);
        }
    }
    fit.places.sort_by(|x, y| y.0.total_cmp(&x.0));
    Ok(fit)
}
