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
/// Edges inside may be this much longer than the longest outside.
const WIDER: f64 = 1.4;

/// The tetrahedra inside `surface`, which points out of them; their new points are added to `points`, whose first ones
/// are the surface's. `finer` gives the longest edge there may be within a distance of a place.
pub fn fill(surface: &Surface, points: &mut Vec<V3>, finer: &(dyn Fn(V3, f64) -> f64 + Sync)) -> Result<Vec<[u32; 4]>> {
    let old = points.len();
    let tree = Tree::new(surface);
    let at = seeds::edges(surface);
    let most = WIDER * at.iter().copied().fold(0.0, f64::max);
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
        made = delaunay::tetrahedra(&whole, &ids, within, all).and_then(|cells| keep::inside(&grid, &mut whole, &cells, &surface.triangles, within));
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fill::{par, tets::Tets};

    /// A box of `n` squares along each edge, from `low` and as long as `long`; facing inwards if `hole`.
    fn skin(n: u32, low: f64, long: f64, hole: bool) -> Surface {
        let mut s = Surface { names: vec!["box".into()], ..Default::default() };
        let mut number = std::collections::HashMap::new();
        for k in 0..3 {
            for end in [0, n] {
                for (i, j) in (0..n * n).map(|x| (x % n, x / n)) {
                    let mut corner = |di: u32, dj: u32| {
                        let mut at = [0; 3];
                        (at[k], at[(k + 1) % 3], at[(k + 2) % 3]) = (end, i + di, j + dj);
                        *number.entry(at).or_insert_with(|| {
                            s.points.push(at.map(|x| low + long * x as f64 / n as f64));
                            s.points.len() as u32 - 1
                        })
                    };
                    let q = [corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)];
                    for t in [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] {
                        s.triangles.push(if (end == n) != hole { t } else { [t[0], t[2], t[1]] });
                        s.solid.push(0);
                    }
                }
            }
        }
        s
    }

    fn with(mut a: Surface, b: Surface) -> Surface {
        let n = a.points.len() as u32;
        a.points.extend(b.points);
        a.triangles.extend(b.triangles.iter().map(|t| t.map(|p| p + n)));
        a.solid.extend(b.solid);
        a
    }

    fn filled(s: &Surface) -> (Vec<V3>, Vec<[u32; 4]>) {
        let mut points = s.points.clone();
        let cells = fill(s, &mut points, &|_, _| f64::MAX).unwrap();
        let size: f64 = cells.iter().map(|t| {
            let [a, b, c, d] = t.map(|p| points[p as usize]);
            let v = dot(cross(sub(b, a), sub(c, a)), sub(d, a)) / 6.0;
            assert!(v > 0.0);
            v
        }).sum();
        assert!((size - s.volume()).abs() < 1e-9, "{size} {}", s.volume());
        Tets::new(&points, cells.clone(), &s.triangles).unwrap();
        (points, cells)
    }

    #[test]
    fn a_box_with_a_hole_is_filled_the_same_by_any_number_of_threads() {
        let s = with(skin(8, 0.0, 1.0, false), skin(5, 0.3, 0.4, true));
        let before = par::threads();
        par::use_threads(1);
        let one = filled(&s);
        par::use_threads(4);
        let four = filled(&s);
        par::use_threads(before);
        assert!(one == four);
        assert!(one.1.iter().all(|t| better::shape(t.map(|p| one.0[p as usize])) > 0.2));
    }

    #[test]
    fn a_thin_gap_is_filled() {
        // One fiftieth of the edges beside it
        filled(&with(skin(4, 0.0, 1.0, false), skin(4, 0.005, 0.99, true)));
    }

    #[test]
    fn cells_are_smaller_where_asked() {
        let s = skin(4, 0.0, 1.0, false);
        let near = |p: V3, reach: f64| 0.05 + 0.3 * (dist(p, [0.5; 3]) - 0.1 - reach).max(0.0);
        let mut points = s.points.clone();
        let cells = fill(&s, &mut points, &near).unwrap();
        assert!(cells.len() > 5 * filled(&s).1.len());
    }

    #[test]
    fn a_piece_that_faces_the_wrong_way_is_told() {
        let s = with(skin(6, 0.0, 1.0, false), skin(4, 0.3, 0.4, false));
        assert!(fill(&s, &mut s.points.clone(), &|_, _| f64::MAX).unwrap_err().contains("surface-orient"));
    }
}
