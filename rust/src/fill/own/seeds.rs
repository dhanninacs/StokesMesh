//! Points inside, spaced as the surface is near it and wider away from it: the corners and middles of the cubes of an
//! octree, which even out to the tetrahedra of a body-centred lattice. After Labelle and Shewchuk, "Isosurface stuffing"
//! (2007), with the surface's own points in place of a cut one.

use crate::fill::par;
use crate::surface::{bounds, Surface, Tree};
use crate::vec3::*;

/// The finest cubes are this many halvings of the whole.
const DEEPEST: u32 = 20;
/// A cube's side for edges of length one: those of the lattice are 1 and 0.87 of it, and there are more of the short.
const CUBE: f64 = 1.1;
/// No point nearer to the surface than this share of the edges there: a little less than the height of an even one.
const NEAR: f64 = 0.64;

pub struct Sizes<'a> {
    /// For each of the surface's points the length of the edges there.
    pub at: Vec<f64>,
    /// How much longer edges may be with every unit away from the surface.
    pub growth: f64,
    pub most: f64,
    /// Less than that round a place of a given radius.
    pub finer: &'a (dyn Fn(V3, f64) -> f64 + Sync),
}

pub fn edges(surface: &Surface) -> Vec<f64> {
    let mut sum = vec![(0.0, 0.0); surface.points.len()];
    for t in &surface.triangles {
        for k in 0..3 {
            let (a, b) = (t[k] as usize, t[(k + 1) % 3] as usize);
            let long = dist(surface.points[a], surface.points[b]);
            for p in [a, b] {
                sum[p] = (sum[p].0 + long, sum[p].1 + 1.0);
            }
        }
    }
    sum.iter().map(|(s, n)| s / f64::max(*n, 1.0)).collect()
}

pub fn points(surface: &Surface, tree: &Tree, sizes: &Sizes) -> Vec<V3> {
    let (low, high) = bounds(surface.triangles.iter().flatten().map(|p| surface.points[*p as usize]));
    let long = 1.0001 * (0..3).map(|k| high[k] - low[k]).fold(0.0, f64::max);
    // Halved a number of times it is right for the surface's usual edges
    let mut usual: Vec<f64> = surface.triangles.iter().map(|t| sizes.at[t[0] as usize]).collect();
    let middle = usual.len() / 2;
    let usual = CUBE * *usual.select_nth_unstable_by(middle, f64::total_cmp).1;
    let whole = usual * 2f64.powi((long / usual).log2().ceil() as i32);
    let start = [0, 1, 2].map(|k| 0.5 * (low[k] + high[k] - whole));
    let place = |p: [u32; 3], unit: f64| [0, 1, 2].map(|k| start[k] + unit * p[k] as f64);
    // The nearest of the surface, how long its edges are and how far it is
    let wall = |p: V3| {
        let (t, _, away) = tree.nearest(p, f64::MAX).unwrap();
        (surface.triangles[t as usize].iter().map(|c| sizes.at[*c as usize]).sum::<f64>() / 3.0, away)
    };
    let mut now: Vec<([u32; 3], bool)> = vec![([0; 3], false)];
    // Corners and middles on the finest grid there can be, and whether they are known to be inside
    let mut found: Vec<([u32; 3], bool)> = vec![];
    for level in 0..DEEPEST {
        let side = whole / (1u32 << level) as f64;
        let up = 1u32 << (DEEPEST - level);
        let made = par::map(now.len(), |i| {
            let (at, mut inside) = now[i];
            let middle = place([0, 1, 2].map(|k| 2 * at[k] + 1), 0.5 * side);
            let round = 0.867 * side;
            let (long, away) = wall(middle);
            if away > round && !inside {
                if tree.winding(middle) < 0.5 {
                    return (vec![], vec![]);
                }
                inside = true;
            }
            let size = (long + sizes.growth * (away - round).max(0.0)).min(sizes.most).min((sizes.finer)(middle, round));
            let half = |j: u32| [at[0] * 2 + (j & 1), at[1] * 2 + (j >> 1 & 1), at[2] * 2 + (j >> 2)];
            if side > 1.4 * CUBE * size && level + 1 < DEEPEST {
                return ((0..8).map(|j| (half(j), inside)).collect(), vec![]);
            }
            let mut out: Vec<([u32; 3], bool)> = (0..8u32).map(|j| ([at[0] + (j & 1), at[1] + (j >> 1 & 1), at[2] + (j >> 2)].map(|x| x * up), inside)).collect();
            out.push((at.map(|x| x * up + up / 2), inside));
            (vec![], out)
        });
        now.clear();
        for (next, points) in made {
            now.extend(next);
            found.extend(points);
        }
    }
    par::sort(&mut found);
    // Of the same point the one that is known to be inside is last
    let last: Vec<([u32; 3], bool)> = (0..found.len()).filter(|i| found.get(i + 1).is_none_or(|n| n.0 != found[*i].0)).map(|i| found[i]).collect();
    let unit = whole / (1u32 << DEEPEST) as f64;
    let kept = par::map(last.len(), |i| {
        let p = place(last[i].0, unit);
        let (long, away) = wall(p);
        (away >= NEAR * long && (last[i].1 || tree.winding(p) > 0.5)).then_some(p)
    });
    kept.into_iter().flatten().collect()
}
