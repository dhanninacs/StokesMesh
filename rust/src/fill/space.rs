//! Who fills the space that is left with tetrahedra: Gmsh, our own way, or that one when Gmsh is not there or cannot.

use super::tets::Tets;
use super::{gmsh, own, volumes, Front};
use crate::mesh::Result;
use crate::sizes::Sizes;
use crate::surface::Surface;
use crate::vec3::*;
use std::path::Path;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Filler {
    Automatic,
    Gmsh,
    Own,
}

impl Filler {
    pub fn named(name: Option<&str>) -> Result<Filler> {
        match name.unwrap_or("automatic") {
            "automatic" => Ok(Filler::Automatic),
            "gmsh" => Ok(Filler::Gmsh),
            "own" => Ok(Filler::Own),
            other => Err(format!("--filler {other}: choose automatic, gmsh or own")),
        }
    }
}

/// The tetrahedra between the triangles of `front`; their new points are added to `points`, which starts as the front's.
/// `nudge` moves some of them, as far as the filling goes. With a line to tell where it was not as usual.
pub fn fill(
    folder: &Path,
    (filler, program): (Filler, &str),
    points: &mut Vec<V3>,
    front: &Front,
    nudge: &[(u32, V3)],
    finer: &Sizes,
    sizes: Option<&str>,
) -> Result<(Tets, String)> {
    let old = points.len();
    // Which way round a cell is depends on where the filler had its corners
    let moved = |points: &[V3]| {
        let mut seen = points.to_vec();
        for (p, by) in nudge {
            seen[*p as usize] = add(seen[*p as usize], *by);
        }
        seen
    };
    let (shells, volumes) = volumes(front)?;
    let mut said = String::new();
    if filler != Filler::Own {
        let made = gmsh::fill(folder, program, points, &shells, &volumes, nudge, sizes);
        match made.and_then(|made| Tets::new(&moved(points), made, &front.triangles)) {
            Ok(tets) => return Ok((tets, said)),
            Err(e) if filler == Filler::Gmsh => return Err(e),
            Err(e) => said = e,
        }
        points.truncate(old);
    }
    let surface = Surface {
        points: moved(points),
        triangles: front.triangles.clone(),
        solid: vec![0; front.triangles.len()],
        names: vec![String::new()],
    };
    let made = own::fill(&surface, points, &|p, reach| finer.within(p, reach));
    match made.and_then(|made| Tets::new(&moved(points), made, &front.triangles)) {
        Ok(tets) if said.is_empty() => Ok((tets, said)),
        Ok(tets) => Ok((tets, format!("  {said}; filled our own way instead\n"))),
        Err(e) => {
            points.truncate(old);
            Err(if said.is_empty() { e } else { format!("{said}. {e}") })
        }
    }
}
