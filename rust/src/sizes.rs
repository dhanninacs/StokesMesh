//! Places where cells are to be smaller: boxes, balls, cylinders, cones, and the space near some solids. Away from them
//! the size grows with the distance.

use crate::fill::par;
use crate::mesh::Result;
use crate::surface::*;
use crate::vec3::*;
use std::path::Path;
use std::sync::Arc;

#[derive(Clone)]
enum Shape {
    Box(V3, V3),
    /// Between two points, with a radius at each. A ball is one of no length.
    Cone(V3, V3, f64, f64),
    /// Up to this far from a surface.
    Near(Arc<Tree<'static>>, f64),
}

#[derive(Clone)]
struct Finer {
    shape: Shape,
    size: f64,
}

#[derive(Clone, Default)]
pub struct Sizes {
    list: Vec<Finer>,
    growth: f64,
}

/// How far `p` is from the piece of a line between `a` and `b`, in a plane.
fn from_line(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let (u, v) = ([b[0] - a[0], b[1] - a[1]], [p[0] - a[0], p[1] - a[1]]);
    let long = u[0] * u[0] + u[1] * u[1];
    let t = if long > 0.0 { ((u[0] * v[0] + u[1] * v[1]) / long).clamp(0.0, 1.0) } else { 0.0 };
    (v[0] - t * u[0]).hypot(v[1] - t * u[1])
}

impl Finer {
    /// How far `p` is outside; zero inside.
    fn away(&self, p: V3) -> f64 {
        match &self.shape {
            Shape::Box(low, high) => norm([0, 1, 2].map(|k| (low[k] - p[k]).max(p[k] - high[k]).max(0.0))),
            Shape::Cone(a, b, r0, r1) => {
                let axis = sub(*b, *a);
                let long = norm(axis);
                let v = sub(p, *a);
                if long == 0.0 {
                    return (norm(v) - r0).max(0.0);
                }
                let along = dot(v, axis) / long;
                let out = norm(sub(v, mul(axis, along / long)));
                if (0.0..=long).contains(&along) && out <= r0 + (r1 - r0) * along / long {
                    return 0.0;
                }
                let q = [along, out];
                let corners = [[0.0, 0.0], [0.0, *r0], [long, *r1], [long, 0.0]];
                corners.windows(2).map(|w| from_line(q, w[0], w[1])).fold(f64::MAX, f64::min)
            }
            Shape::Near(tree, within) => tree.nearest(p, f64::MAX).map_or(f64::MAX, |x| (x.2 - within).max(0.0)),
        }
    }

    fn bounds(&self) -> (V3, V3) {
        let wide = |(low, high): (V3, V3), r: f64| (low.map(|x| x - r), high.map(|x| x + r));
        match &self.shape {
            Shape::Box(low, high) => (*low, *high),
            Shape::Cone(a, b, r0, r1) => wide(bounds([*a, *b].into_iter()), r0.max(*r1)),
            Shape::Near(tree, within) => {
                let s = tree.surface;
                wide(bounds(s.triangles.iter().flatten().map(|p| s.points[*p as usize])), *within)
            }
        }
    }
}

impl Sizes {
    pub fn new(growth: f64) -> Sizes {
        Sizes { list: vec![], growth: growth.max(1e-3) }
    }

    pub fn is_empty(&self) -> bool {
        self.list.is_empty()
    }

    /// One more, as `box:x,y,z,x,y,z`, `ball:x,y,z,r`, `cylinder:x,y,z,x,y,z,r`, `cone:x,y,z,x,y,z,r,r` or
    /// `near:solid,distance`. False when `is` finds no solid of that name.
    pub fn add(&mut self, text: &str, size: f64, surface: &Surface, is: impl Fn(u32, &str) -> bool) -> Result<bool> {
        const WAYS: &str = "box:x0,y0,z0,x1,y1,z1, ball:x,y,z,r, cylinder:x0,y0,z0,x1,y1,z1,r, \
                            cone:x0,y0,z0,x1,y1,z1,r0,r1 or near:solid,distance";
        let bad = || format!("--finer {text}: expected {WAYS}");
        if size.is_nan() || size <= 0.0 {
            return Err(format!("--finer {text}: the size has to be above zero"));
        }
        let (kind, rest) = text.split_once(':').ok_or_else(bad)?;
        let words: Vec<&str> = rest.split(',').map(str::trim).collect();
        let number = |w: &&str| w.parse().ok().filter(|x: &f64| x.is_finite()).ok_or_else(bad);
        if kind == "near" {
            let [name, within] = words[..] else { return Err(bad()) };
            let within = number(&within)?;
            let own: Vec<usize> = (0..surface.triangles.len()).filter(|t| is(surface.solid[*t], name)).collect();
            if within < 0.0 {
                return Err(bad());
            }
            if own.is_empty() {
                return Ok(false);
            }
            // Kept for as long as the program runs, which is no longer than it is of use
            let part: &'static Surface = Box::leak(Box::new(Surface {
                points: surface.points.clone(),
                triangles: own.iter().map(|t| surface.triangles[*t]).collect(),
                solid: vec![0; own.len()],
                names: vec![String::new()],
            }));
            self.list.push(Finer { shape: Shape::Near(Arc::new(Tree::new(part)), within), size });
            return Ok(true);
        }
        let n: Vec<f64> = words.iter().map(number).collect::<Result<_>>()?;
        let at = |i: usize| [n[i], n[i + 1], n[i + 2]];
        let shape = match (kind, n.len()) {
            ("box", 6) => Shape::Box([0, 1, 2].map(|k| n[k].min(n[k + 3])), [0, 1, 2].map(|k| n[k].max(n[k + 3]))),
            ("ball", 4) => Shape::Cone(at(0), at(0), n[3], n[3]),
            ("cylinder", 7) => Shape::Cone(at(0), at(3), n[6], n[6]),
            ("cone", 8) => Shape::Cone(at(0), at(3), n[6], n[7]),
            _ => return Err(bad()),
        };
        if let Shape::Cone(a, b, r0, r1) = &shape {
            if *r0 < 0.0 || *r1 < 0.0 || r0.max(*r1) == 0.0 || (kind != "ball" && a == b) {
                return Err(format!("--finer {text}: there is nothing inside"));
            }
        }
        self.list.push(Finer { shape, size });
        Ok(true)
    }

    pub fn smallest(&self) -> f64 {
        self.list.iter().map(|f| f.size).fold(f64::MAX, f64::min)
    }

    /// The size wanted at a place, without a limit where nothing was asked for.
    pub fn at(&self, p: V3) -> f64 {
        self.within(p, 0.0)
    }

    /// The smallest wanted up to `reach` from a place.
    pub fn within(&self, p: V3, reach: f64) -> f64 {
        self.list.iter().map(|f| f.size + self.growth * (f.away(p) - reach).max(0.0)).fold(f64::MAX, f64::min)
    }

    /// The same for Gmsh: files with the sizes on a grid round each place, and the lines that make it follow them.
    /// Sizes from `coarsest` on do not matter.
    pub fn for_gmsh(&self, folder: &Path, coarsest: f64) -> Result<Option<String>> {
        const MOST: f64 = 1e6;
        // HXT's tetrahedra are as large as even ones with edges a third longer than the size it is given
        const SHORT: f64 = 0.74;
        let mut script = String::new();
        let mut fields = vec![];
        for (i, f) in self.list.iter().enumerate().filter(|x| x.1.size < coarsest) {
            let reach = (coarsest - f.size) / self.growth;
            let (low, high) = f.bounds();
            let (low, high) = (low.map(|x| x - reach), high.map(|x| x + reach));
            let long = sub(high, low);
            let step = f.size.max((long[0] * long[1] * long[2] / MOST).cbrt());
            let n = long.map(|l| (l / step).ceil() as usize + 1);
            let step = [0, 1, 2].map(|k| long[k] / (n[k] - 1) as f64);
            // Between the places of the grid the size is never above what was asked for
            let room = norm(step);
            let sizes = par::map(n[0] * n[1] * n[2], |j| {
                let at = [j / (n[1] * n[2]), j / n[2] % n[1], j % n[2]];
                let p = [0, 1, 2].map(|k| low[k] + at[k] as f64 * step[k]);
                SHORT * (f.size + self.growth * (f.away(p) - room).max(0.0))
            });
            let mut out: Vec<u8> = Vec::with_capacity(60 + 8 * sizes.len());
            low.iter().chain(&step).for_each(|x| out.extend(x.to_le_bytes()));
            n.iter().for_each(|x| out.extend((*x as i32).to_le_bytes()));
            sizes.iter().for_each(|x| out.extend(x.to_le_bytes()));
            std::fs::create_dir_all(folder).map_err(|e| format!("Cannot make {}: {e}", folder.display()))?;
            let name = format!("sizes{i}.bin");
            std::fs::write(folder.join(&name), out).map_err(|e| format!("Cannot write in {}: {e}", folder.display()))?;
            let k = i + 1;
            script += &format!("Field[{k}] = Structured;\nField[{k}].FileName = \"{name}\";\n");
            script += &format!("Field[{k}].SetOutsideValue = 1;\nField[{k}].OutsideValue = 1e22;\n");
            fields.push(k.to_string());
        }
        if fields.is_empty() {
            return Ok(None);
        }
        let k = self.list.len() + 1;
        script += &format!("Field[{k}] = Min;\nField[{k}].FieldsList = {{{}}};\nBackground Field = {k};\n", fields.join(", "));
        Ok(Some(script))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sizes_hold_inside_and_grow_outside() {
        let none = Surface::default();
        let with = |text: &str| {
            let mut s = Sizes::new(0.5);
            assert!(s.add(text, 0.1, &none, |_, _| true).unwrap());
            s
        };
        let close = |a: f64, b: f64| assert!((a - b).abs() < 1e-12, "{a} for {b}");
        let square = with("box:1,1,1,0,0,0");
        close(square.at([0.5, 1.0, 0.2]), 0.1);
        close(square.at([4.0, 5.0, 0.5]), 0.1 + 0.5 * 5.0);
        close(square.within([4.0, 5.0, 0.5], 2.0), 0.1 + 0.5 * 3.0);
        close(with("ball:0,0,1,2").at([0.0, 0.0, 4.0]), 0.1 + 0.5);
        let round = with("cylinder:0,0,0,0,0,4,1");
        close(round.at([0.9, 0.0, 3.9]), 0.1);
        close(round.at([4.0, 0.0, 8.0]), 0.1 + 0.5 * 5.0);
        // Its side leans outwards by one in one
        let cone = with("cone:0,0,0,2,0,0,1,3");
        close(cone.at([1.0, 1.9, 0.0]), 0.1);
        close(cone.at([1.0, 3.0, 0.0]), 0.1 + 0.5 * 0.5f64.sqrt());
        for bad in ["box:1,2,3", "ball:0,0,0,0", "cone:0,0,0,0,0,0,1,1", "near:wall", "cube:1,2", "ball", "ball:0,0,0,inf"] {
            assert!(Sizes::new(0.3).add(bad, 0.1, &none, |_, _| true).is_err(), "{bad}");
        }
        assert!(!Sizes::new(0.3).add("near:wall,1", 0.1, &none, |_, _| false).unwrap());
        assert!(Sizes::new(0.3).add("ball:0,0,0,1", 0.0, &none, |_, _| true).is_err());
    }
}
