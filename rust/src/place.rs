//! Repairs by place. Numbers of points and cells are another mesh's after the next run; a place in the part stays.

use crate::mesh::{Mesh, Result};
use crate::vec3::*;

fn nearest(all: impl Iterator<Item = V3>, at: V3) -> u32 {
    all.enumerate().min_by(|a, b| dist(a.1, at).total_cmp(&dist(b.1, at))).map_or(0, |x| x.0 as u32)
}

pub fn point(mesh: &Mesh, at: V3) -> u32 {
    nearest(mesh.points.iter().copied(), at)
}

/// The cell with its middle nearest: the place that `quality` and `advise` give of a bad one.
pub fn cell(mesh: &Mesh, at: V3) -> u32 {
    nearest(mesh.geometry().cell_centre.into_iter(), at)
}

/// The other end of the shortest edge at a point.
pub fn closest(mesh: &Mesh, p: u32) -> Option<u32> {
    let mut found: Option<(f64, u32)> = None;
    for f in (0..mesh.faces.len()).map(|f| &mesh.faces[f]) {
        for (i, q) in f.iter().enumerate() {
            if *q != p {
                continue;
            }
            for r in [f[(i + 1) % f.len()], f[(i + f.len() - 1) % f.len()]] {
                let d = dist(mesh.points[p as usize], mesh.points[r as usize]);
                if found.is_none_or(|(least, _)| d < least) {
                    found = Some((d, r));
                }
            }
        }
    }
    found.map(|x| x.1)
}

/// Faces that do not look away from the middle of their cell: what checkMesh fails a mesh for. A cell can keep a volume
/// above zero with a corner pulled right through it, so its volume alone does not tell.
fn turned(m: &Mesh) -> usize {
    let g = m.geometry();
    let away = |f: usize, c: u32| dot(sub(g.face_centre[f], g.cell_centre[c as usize]), g.face_area[f]);
    (0..m.faces.len()).filter(|f| away(*f, m.owner[*f]) <= 0.0 || m.neighbour.get(*f).is_some_and(|c| away(*f, *c) >= 0.0)).count()
}

/// An error if an edit turned faces the wrong way that were not so before.
pub fn sound(before: &Mesh, after: &Mesh) -> Result<()> {
    let (was, is) = (turned(before), turned(after));
    if is > was {
        return Err(format!("That would turn {} faces the wrong way; nothing is changed. Try a smaller move", is - was));
    }
    Ok(())
}
