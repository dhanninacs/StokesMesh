//! How many layers each wall really has, how high the first is, and how much of the wall has them: read off the finished
//! mesh, whichever mesher made it.

use crate::fill::par;
use crate::mesh::{Geometry, Mesh};
use crate::quality::Cells;
use crate::vec3::*;
use std::fmt::Write as _;

pub struct Wall {
    pub name: String,
    pub faces: usize,
    /// Share of its area with one layer or more.
    pub covered: f64,
    /// The usual number of layers where there are any, and the least and most.
    pub layers: [usize; 3],
    /// Height of the first cell and of all layers together, at the middle one.
    pub first: f64,
    pub total: f64,
    /// A place on the largest part without layers, when some of the wall has them.
    pub bare_at: Option<V3>,
}

/// Flatter than this, height over width, a cell on a wall is a layer. A cube is 1.
const FLAT: f64 = 0.7;
/// The first one is flatter still: polyhedra without layers stand about half as high on a wall as they are wide.
const FIRST: f64 = 0.45;
/// And one alone has to be flatter than one of several.
const ALONE: f64 = 0.3;

/// The cell on the other side of a face, if there is one.
fn beyond(mesh: &Mesh, face: usize, cell: usize) -> Option<usize> {
    (face < mesh.n_internal()).then(|| {
        let (a, b) = (mesh.owner[face] as usize, mesh.neighbour[face] as usize);
        if a == cell { b } else { a }
    })
}

/// Up through the cells over one face for as long as they are flat and stand on each other: the height of each, and
/// the cells.
fn stack(mesh: &Mesh, cells: &Cells, centre: &[V3], area: &[V3], start: usize) -> (Vec<f64>, Vec<usize>) {
    let (mut face, mut cell) = (start, mesh.owner[start] as usize);
    let (mut out, mut been): (Vec<f64>, Vec<usize>) = (vec![], vec![]);
    let outwards = area[start];
    // Never through the same cell twice: cells folded over each other can lead round in a circle
    while !been.contains(&cell) {
        been.push(cell);
        let corners = &mesh.faces[face];
        // The face over it has as many corners and none of the same
        let over = cells[cell].iter().map(|f| f.0 as usize).find(|f| {
            let g = &mesh.faces[*f];
            *f != face && g.len() == corners.len() && !g.iter().any(|p| corners.contains(p))
        });
        // Halves of a side made one leave a face with other corners than the one below: then the one that is as large
        let over = over.or_else(|| {
            let of = |f: usize| dot(area[f], area[face]).abs() / dot(area[face], area[face]);
            let free = |f: &usize| *f != face && !mesh.faces[*f].iter().any(|p| corners.contains(p));
            let all = cells[cell].iter().map(|f| f.0 as usize).filter(free);
            all.max_by(|a, b| of(*a).total_cmp(&of(*b))).filter(|f| (0.7..1.4).contains(&of(*f)))
        });
        let Some(over) = over else { break };
        let height = dot(sub(centre[over], centre[face]), unit(area[face])).abs();
        // Still away from the wall, whose own faces point out of the mesh
        let away = dot(sub(centre[over], centre[face]), outwards) < 0.0;
        if !away || height > (if out.is_empty() { FIRST } else { FLAT }) * norm(area[face]).sqrt() || out.last().is_some_and(|h| height < 0.4 * h || height > 4.0 * h) {
            break;
        }
        out.push(height);
        let Some(next) = beyond(mesh, over, cell) else { break };
        (face, cell) = (over, next);
    }
    if out.len() == 1 && out[0] > ALONE * norm(outwards).sqrt() {
        out.clear();
    }
    been.truncate(out.len());
    (out, been)
}

/// Every cell that is in a layer on the boundary.
pub fn in_layers(mesh: &Mesh, g: &Geometry, cells: &Cells) -> Vec<bool> {
    let mut out = vec![false; cells.len()];
    let outer = mesh.n_internal();
    for list in par::map(mesh.faces.len() - outer, |i| stack(mesh, cells, &g.face_centre, &g.face_area, outer + i).1) {
        for c in list {
            out[c] = true;
        }
    }
    out
}

pub fn walls(mesh: &Mesh, g: &Geometry, cells: &Cells) -> Vec<Wall> {
    let mut out = vec![];
    for p in mesh.patches.iter().filter(|p| p.size > 0 && matches!(p.kind.as_str(), "wall" | "mappedWall")) {
        let stacks: Vec<Vec<f64>> = par::map(p.size, |i| stack(mesh, cells, &g.face_centre, &g.face_area, p.start + i).0);
        let size = |i: usize| norm(g.face_area[p.start + i]);
        let all: f64 = (0..p.size).map(size).sum();
        let bare: Vec<usize> = (0..p.size).filter(|i| stacks[*i].is_empty()).collect();
        let with: f64 = all - bare.iter().map(|i| size(*i)).sum::<f64>();
        let mut counts: Vec<usize> = stacks.iter().map(Vec::len).filter(|n| *n > 0).collect();
        counts.sort_unstable();
        let mut heights: Vec<(f64, f64)> = stacks.iter().filter(|s| !s.is_empty()).map(|s| (s[0], s.iter().sum())).collect();
        let mut middle = |second: bool| {
            let of = |x: &(f64, f64)| if second { x.1 } else { x.0 };
            heights.sort_by(|a, b| of(a).total_cmp(&of(b)));
            heights.get(heights.len() / 2).map_or(0.0, of)
        };
        let (first, total) = (middle(false), middle(true));
        let largest = bare.iter().copied().max_by(|a, b| size(*a).total_cmp(&size(*b)));
        out.push(Wall {
            name: p.name.clone(),
            faces: p.size,
            covered: if all > 0.0 { with / all } else { 0.0 },
            layers: counts.get(counts.len() / 2).map_or([0; 3], |m| [*m, counts[0], counts[counts.len() - 1]]),
            first,
            total,
            bare_at: largest.filter(|_| !counts.is_empty()).map(|i| g.face_centre[p.start + i]),
        });
    }
    out
}

/// The same as JSON rows, or as lines to read.
pub fn report(mesh: &Mesh, json: bool) -> String {
    said(&walls(mesh, &mesh.geometry(), &mesh.cells()), json)
}

pub fn said(list: &[Wall], json: bool) -> String {
    let mut s = String::new();
    if json {
        let one = |w: &Wall| {
            let at = w.bare_at.map_or("null".into(), |p| format!("[{:.6e}, {:.6e}, {:.6e}]", p[0], p[1], p[2]));
            format!(
                "{{\"wall\": \"{}\", \"faces\": {}, \"covered\": {:.4}, \"layers\": {}, \"fewest\": {}, \"most\": {}, \"first\": {:.6e}, \"total\": {:.6e}, \"bare_at\": {at}}}",
                w.name, w.faces, w.covered, w.layers[0], w.layers[1], w.layers[2], w.first, w.total
            )
        };
        // One to a line: a reader of logs may cut long ones
        return format!("[{}]", list.iter().map(one).collect::<Vec<_>>().join(",\n  "));
    }
    if list.is_empty() {
        s.push_str("No patch of this mesh is of type wall; set it with patch-type\n");
    }
    for w in list {
        let _ = write!(s, "{:<24}{:>9} faces", w.name, w.faces);
        if w.layers[0] == 0 {
            let _ = writeln!(s, "  no layers");
            continue;
        }
        let _ = write!(
            s,
            "  layers on {:.1} %, {} of them ({} to {}), the first {:.3e}, all {:.3e}",
            100.0 * w.covered, w.layers[0], w.layers[1], w.layers[2], w.first, w.total
        );
        if let Some(p) = w.bare_at {
            let _ = write!(s, "; none at ({:.6} {:.6} {:.6})", p[0], p[1], p[2]);
        }
        s.push('\n');
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::block;

    #[test]
    fn layers_are_counted_and_measured() {
        // A block of 8 x 8 x 8 cells whose first three rows are pressed flat
        let mut m = block(8);
        let rows = [0.0, 0.01, 0.022, 0.0364, 0.5, 0.625, 0.75, 0.875, 1.0];
        for p in &mut m.points {
            p[0] = rows[(p[0] * 8.0).round() as usize];
        }
        m.patches.iter_mut().filter(|p| p.name == "x0").for_each(|p| p.kind = "wall".into());
        let found = walls(&m, &m.geometry(), &m.cells());
        assert_eq!(found.len(), 1);
        let w = &found[0];
        assert_eq!((w.faces, w.layers), (64, [3, 3, 3]));
        assert!((w.covered - 1.0).abs() < 1e-9 && w.bare_at.is_none());
        assert!((w.first - 0.01).abs() < 1e-12 && (w.total - 0.0364).abs() < 1e-12, "{} {}", w.first, w.total);
        assert!(report(&m, true).starts_with("[{\"wall\": "));
        // With one more corner on every side the faces between the layers still have the ones below under them
        let mut more = m.clone();
        let (old, inside) = (m.faces.iter().map(|f| f.to_vec()).collect::<Vec<_>>(), m.n_internal());
        more.faces = crate::mesh::Faces::new();
        for (i, mut f) in old.into_iter().enumerate() {
            let x = m.points[f[0] as usize][0];
            if i < inside && (x - 0.022).abs() < 1e-9 && f.iter().all(|p| (m.points[*p as usize][0] - x).abs() < 1e-9) {
                more.points.push(mul(add(m.points[f[0] as usize], m.points[f[1] as usize]), 0.5));
                f.insert(1, more.points.len() as u32 - 1);
            }
            more.faces.push(&f);
        }
        let w = &walls(&more, &more.geometry(), &more.cells())[0];
        assert_eq!((w.layers, w.covered), ([3, 3, 3], 1.0));
        // Even cells are no layers
        let mut plain = block(8);
        plain.patches.iter_mut().for_each(|p| p.kind = "wall".into());
        assert!(walls(&plain, &plain.geometry(), &plain.cells()).iter().all(|w| w.layers == [0; 3] && w.covered == 0.0 && w.bare_at.is_none()));
        assert!(report(&plain, false).contains("no layers"));
    }
}
