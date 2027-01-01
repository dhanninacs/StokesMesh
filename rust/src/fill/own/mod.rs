//! Our own way to fill the space between closed surfaces of triangles with tetrahedra, for when Gmsh is not there or
//! cannot. The triangles are kept as they are, all steps share the work among the threads, and the mesh is the same for
//! any number of them.

pub mod better;
pub mod delaunay;
pub mod exact;
pub mod keep;
pub mod pocket;
pub mod seeds;

use crate::mesh::Result;
use crate::surface::{bounds, Surface, Tree};
use crate::vec3::*;
use exact::{Grid, P};
use seeds::Sizes;

/// How much longer edges get with every unit away from the surface.
const GROWTH: f64 = 0.3;

/// The tetrahedra inside `surface`, which points out of them; their new points are added to `points`, whose first ones
/// are the surface's. `finer` gives the longest edge there may be within a distance of a place.
pub fn fill(surface: &Surface, points: &mut Vec<V3>, finer: &(dyn Fn(V3, f64) -> f64 + Sync)) -> Result<Vec<[u32; 4]>> {
    let old = points.len();
    let tree = Tree::new(surface);
    let at = seeds::edges(surface);
    let most = at.iter().copied().fold(0.0, f64::max);
    let sizes = Sizes { at, growth: GROWTH, most, finer };
    let mut seen = surface.points.clone();
    let mut ids: Vec<u32> = surface.triangles.iter().flatten().copied().collect();
    ids.sort_unstable();
    ids.dedup();
    let (low, high) = bounds(ids.iter().map(|p| seen[*p as usize]));
    let grid = Grid::new(low, high);
    seen.extend(seeds::points(surface, &tree, &sizes));
    ids.extend(old as u32..seen.len() as u32);
    let mut whole: Vec<P> = seen.iter().map(|p| grid.put(*p)).collect();
    let within = |t: [u32; 4]| tree.winding(mean(t.iter().map(|p| seen[*p as usize]))) > 0.5;
    let say = |e: String| format!("Our own filling does not work here: {e}");
    let mut made = Err(String::new());
    for all in [false, true] {
        // In blocks, and if they should not match at once
        made = delaunay::tetrahedra(&whole, &ids, within, all).and_then(|cells| keep::inside(&mut whole, &cells, &surface.triangles, within));
        if made.is_ok() || ids.len() > 400_000 {
            break;
        }
        whole.truncate(seen.len());
    }
    let mut cells = made.map_err(say)?;
    for p in &whole[seen.len()..] {
        seen.push(grid.back(p.map(|x| x as f64)));
    }
    let mut fixed = vec![false; seen.len()];
    surface.triangles.iter().flatten().for_each(|p| fixed[*p as usize] = true);
    better::improve(&mut seen, &mut cells, &fixed, &surface.triangles);
    // Points that nothing uses any more are left out
    let mut number = vec![u32::MAX; seen.len()];
    for p in cells.iter_mut().flatten() {
        if (*p as usize) < old {
            continue;
        }
        if number[*p as usize] == u32::MAX {
            number[*p as usize] = points.len() as u32;
            points.push(seen[*p as usize]);
        }
        *p = number[*p as usize];
    }
    Ok(cells)
}
