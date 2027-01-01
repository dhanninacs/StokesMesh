//! On which side a point lies, answered without rounding. Points are put on a grid of whole numbers, fine enough to tell
//! apart what is a 10^11th of the whole from each other; the grid decides, so the answers never contradict each other.
//! Ties between five points on one sphere are broken by their numbers, as in Devillers and Teillaud, "Perturbations for
//! Delaunay and weighted Delaunay 3D triangulations" (2011), which makes the tetrahedra of a set of points unique.

use crate::vec3::V3;

pub type P = [i64; 3];

/// Points lie within this, so that a product of three differences fits in 128 bits.
const HALF: f64 = (1i64 << 36) as f64;
/// The corners of the tetrahedron round everything.
pub const FAR: i64 = 1 << 38;

pub struct Grid {
    centre: V3,
    scale: f64,
}

impl Grid {
    pub fn new(low: V3, high: V3) -> Grid {
        let long = (0..3).map(|k| high[k] - low[k]).fold(1e-300, f64::max);
        Grid { centre: [0, 1, 2].map(|k| 0.5 * (low[k] + high[k])), scale: 2.0 * HALF / (1.02 * long) }
    }

    pub fn put(&self, p: V3) -> P {
        [0, 1, 2].map(|k| ((p[k] - self.centre[k]) * self.scale).round() as i64)
    }

    pub fn back(&self, p: V3) -> V3 {
        [0, 1, 2].map(|k| p[k] / self.scale + self.centre[k])
    }
}

fn less(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Six times the volume: positive where `d` is on the side of a, b, c from which they turn to the left, as in a cell.
pub fn volume(a: P, b: P, c: P, d: P) -> i128 {
    let (u, v, w) = (less(b, a), less(c, a), less(d, a));
    let m = |i: usize, j: usize| u[i] as i128 * v[j] as i128 - u[j] as i128 * v[i] as i128;
    m(1, 2) * w[0] as i128 + m(2, 0) * w[1] as i128 + m(0, 1) * w[2] as i128
}

pub fn side(a: P, b: P, c: P, d: P) -> i32 {
    let (u, v, w) = (less(b, a).map(|x| x as f64), less(c, a).map(|x| x as f64), less(d, a).map(|x| x as f64));
    let (yz, zy) = (u[1] * v[2], u[2] * v[1]);
    let (zx, xz) = (u[2] * v[0], u[0] * v[2]);
    let (xy, yx) = (u[0] * v[1], u[1] * v[0]);
    let det = (yz - zy) * w[0] + (zx - xz) * w[1] + (xy - yx) * w[2];
    let most = (yz.abs() + zy.abs()) * w[0].abs() + (zx.abs() + xz.abs()) * w[1].abs() + (xy.abs() + yx.abs()) * w[2].abs();
    if det.abs() > 1e-15 * most {
        return if det > 0.0 { 1 } else { -1 };
    }
    volume(a, b, c, d).signum() as i32
}

/// A whole number of 256 bits, for sums of products of two with 128.
#[derive(Clone, Copy)]
struct Long {
    high: i128,
    low: u128,
}

impl Long {
    fn product(a: i128, b: i128) -> Long {
        let (x, y) = (a.unsigned_abs(), b.unsigned_abs());
        const LOW: u128 = u64::MAX as u128;
        let (x1, x0, y1, y0) = (x >> 64, x & LOW, y >> 64, y & LOW);
        let (p00, p01, p10, p11) = (x0 * y0, x0 * y1, x1 * y0, x1 * y1);
        let middle = (p00 >> 64) + (p01 & LOW) + (p10 & LOW);
        let low = (p00 & LOW) | (middle << 64);
        let high = (p11 + (p01 >> 64) + (p10 >> 64) + (middle >> 64)) as i128;
        let whole = Long { high, low };
        if (a < 0) != (b < 0) { whole.turned() } else { whole }
    }

    fn turned(self) -> Long {
        let (low, carry) = (!self.low).overflowing_add(1);
        Long { high: (!self.high).wrapping_add(carry as i128), low }
    }

    fn plus(self, o: Long) -> Long {
        let (low, carry) = self.low.overflowing_add(o.low);
        Long { high: self.high.wrapping_add(o.high).wrapping_add(carry as i128), low }
    }

    fn sign(self) -> i32 {
        if self.high < 0 {
            -1
        } else {
            (self.high > 0 || self.low > 0) as i32
        }
    }
}

/// Whether `e` is inside the sphere through the corners of a tetrahedron that is the right way round: 1, on it 0, else -1.
fn sphere(a: P, b: P, c: P, d: P, e: P) -> i32 {
    let [a, b, c, d] = [a, b, c, d].map(|p| less(p, e));
    let f = [a, b, c, d].map(|p| p.map(|x| x as f64));
    let lift = f.map(|p| p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    // The volume of three of them with e, and how large its parts are
    let part = |p: [f64; 3], q: [f64; 3], r: [f64; 3]| {
        let (yz, zy) = (p[1] * q[2], p[2] * q[1]);
        let (zx, xz) = (p[2] * q[0], p[0] * q[2]);
        let (xy, yx) = (p[0] * q[1], p[1] * q[0]);
        (
            (yz - zy) * r[0] + (zx - xz) * r[1] + (xy - yx) * r[2],
            (yz.abs() + zy.abs()) * r[0].abs() + (zx.abs() + xz.abs()) * r[1].abs() + (xy.abs() + yx.abs()) * r[2].abs(),
        )
    };
    let parts = [part(f[1], f[2], f[3]), part(f[0], f[2], f[3]), part(f[0], f[1], f[3]), part(f[0], f[1], f[2])];
    // For a cell that is the right way round and a point in it this is positive
    let det = lift[0] * parts[0].0 - lift[1] * parts[1].0 + lift[2] * parts[2].0 - lift[3] * parts[3].0;
    let most: f64 = (0..4).map(|k| lift[k] * parts[k].1).sum();
    if det.abs() > 4e-15 * most {
        return if det > 0.0 { 1 } else { -1 };
    }
    let exact = |p: P, q: P, r: P| volume([0; 3], p, q, r);
    let lift = [a, b, c, d].map(|p| p.iter().map(|x| *x as i128 * *x as i128).sum::<i128>());
    Long::product(lift[0], exact(b, c, d))
        .plus(Long::product(-lift[1], exact(a, c, d)))
        .plus(Long::product(lift[2], exact(a, b, d)))
        .plus(Long::product(-lift[3], exact(a, b, c)))
        .sign()
}

/// The same with no ties: of points on one sphere the one with the highest number is taken to be a little outside.
pub fn in_sphere(t: [(u32, P); 4], e: (u32, P)) -> bool {
    let [a, b, c, d] = t.map(|x| x.1);
    match sphere(a, b, c, d, e.1) {
        1 => return true,
        -1 => return false,
        _ => {}
    }
    let mut order = [(t[0].0, 0usize), (t[1].0, 1), (t[2].0, 2), (t[3].0, 3), (e.0, 4)];
    order.sort_unstable();
    for (_, k) in order.into_iter().rev().take(4) {
        let s = match k {
            4 => return false,
            3 => side(a, b, c, e.1),
            2 => side(a, b, e.1, d),
            1 => side(a, e.1, c, d),
            _ => side(e.1, b, c, d),
        };
        if s != 0 {
            return s > 0;
        }
    }
    false
}

/// Whether the inside of a tetrahedron and the inside of a triangle have a point in common: they do unless a plane keeps
/// them apart, and that plane is parallel to a face of the one, to the other, or to an edge of each.
pub fn meets(cell: [P; 4], triangle: [P; 3]) -> bool {
    for k in 0..3 {
        let (c, t) = (cell.map(|p| p[k]), triangle.map(|p| p[k]));
        if c.iter().max() <= t.iter().min() || t.iter().max() <= c.iter().min() {
            return false;
        }
    }
    let across = |u: P, v: P| {
        let m = |i: usize, j: usize| u[i] as i128 * v[j] as i128 - u[j] as i128 * v[i] as i128;
        [m(1, 2), m(2, 0), m(0, 1)]
    };
    let from = cell[0];
    let apart = |n: [i128; 3]| {
        if n == [0; 3] {
            return false;
        }
        let along = |p: P| {
            let d = less(p, from);
            n[0] * d[0] as i128 + n[1] * d[1] as i128 + n[2] * d[2] as i128
        };
        let (c, t) = (cell.map(along), triangle.map(along));
        let (c0, c1) = (*c.iter().min().unwrap(), *c.iter().max().unwrap());
        let (t0, t1) = (*t.iter().min().unwrap(), *t.iter().max().unwrap());
        c1 <= t0 || t1 <= c0
    };
    let edge = |a: P, b: P| less(b, a);
    let faces = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];
    if faces.iter().any(|f| apart(across(edge(cell[f[0]], cell[f[1]]), edge(cell[f[0]], cell[f[2]])))) {
        return false;
    }
    let sides = [(0, 1), (1, 2), (2, 0)].map(|(i, j)| edge(triangle[i], triangle[j]));
    if apart(across(sides[0], sides[1])) {
        return false;
    }
    let edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)].map(|(i, j)| edge(cell[i], cell[j]));
    !edges.iter().any(|e| sides.iter().any(|s| apart(across(*e, *s))))
}

/// Whether two triangles in one plane cover some of the same ground.
pub fn overlap(a: [P; 3], b: [P; 3]) -> bool {
    if b.iter().any(|p| side(a[0], a[1], a[2], *p) != 0) {
        return false;
    }
    let (u, v) = (less(a[1], a[0]), less(a[2], a[0]));
    let n = [0, 1, 2].map(|k| {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        (u[i] as i128 * v[j] as i128 - u[j] as i128 * v[i] as i128).abs()
    });
    let k = (0..3).max_by_key(|k| n[*k]).unwrap();
    let (i, j) = ((k + 1) % 3, (k + 2) % 3);
    for t in [a, b] {
        for (p, q) in [(0, 1), (1, 2), (2, 0)] {
            let (x, y) = (t[q][i] - t[p][i], t[q][j] - t[p][j]);
            let along = |w: P| (w[i] - t[p][i]) as i128 * -(y as i128) + (w[j] - t[p][j]) as i128 * x as i128;
            let (c, d) = (a.map(along), b.map(along));
            if c.iter().max() <= d.iter().min() || d.iter().max() <= c.iter().min() {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    const T: [P; 4] = [[0, 0, 0], [10, 0, 0], [0, 10, 0], [0, 0, 10]];

    #[test]
    fn sides_and_spheres() {
        assert_eq!(side(T[0], T[1], T[2], T[3]), 1);
        assert_eq!(side(T[0], T[2], T[1], T[3]), -1);
        assert_eq!(side(T[0], T[1], T[2], [5, 5, 0]), 0);
        assert_eq!(sphere(T[0], T[1], T[2], T[3], [1, 1, 1]), 1);
        assert_eq!(sphere(T[0], T[1], T[2], T[3], [10, 10, 10]), 0);
        assert_eq!(sphere(T[0], T[1], T[2], T[3], [10, 10, 11]), -1);
        // Too near for ordinary numbers, and with the largest there are
        let big = 1i64 << 38;
        let t = [[-big, -big, -big], [big, -big, -big], [-big, big, -big], [-big, -big, big]];
        assert_eq!(sphere(t[0], t[1], t[2], t[3], [big, big, big]), 0);
        assert_eq!(sphere(t[0], t[1], t[2], t[3], [big, big, big - 1]), 1);
        assert_eq!(side([0, 0, 0], [big, 1, 0], [-big, -1, 1], [0, 0, 1]), 0);
    }

    #[test]
    fn products_of_256_bits() {
        let a = 0x1234_5678_9abc_def0_1122_3344_5566_7788i128;
        for (x, y) in [(a, a), (-a, a), (a, -3), (i128::MAX, i128::MAX)] {
            let p = Long::product(x, y);
            assert_eq!(p.sign(), if (x < 0) == (y < 0) { 1 } else { -1 });
            assert_eq!(p.plus(Long::product(-x, y)).sign(), 0);
            assert_eq!(p.low, (x as u128).wrapping_mul(y as u128));
        }
    }

    #[test]
    fn a_tie_is_decided_the_same_way_round_from_both_sides() {
        // The eight corners of a cube: whichever cell asks, two cells that share a face agree on who is inside
        let c: Vec<P> = (0..8).map(|i| [i & 1, i >> 1 & 1, i >> 2 & 1]).collect();
        let at = |i: usize| (i as u32, c[i]);
        for f in [[0, 1, 2], [1, 2, 4], [0, 3, 5], [1, 2, 7]] {
            let on = |s: i32| (0..8).filter(|p| side(c[f[0]], c[f[1]], c[f[2]], c[*p]) == s).collect::<Vec<_>>();
            for p in on(1) {
                for q in on(-1) {
                    let a = in_sphere([at(f[0]), at(f[1]), at(f[2]), at(p)], at(q));
                    let b = in_sphere([at(f[0]), at(f[2]), at(f[1]), at(q)], at(p));
                    assert_eq!(a, b, "{f:?} {p} {q}");
                }
            }
        }
    }

    #[test]
    fn what_passes_through_what() {
        assert!(meets(T, [[1, 1, -5], [1, 1, 5], [2, 1, 5]]));
        assert!(!meets(T, [[0, 0, 0], [10, 0, 0], [0, 10, 0]]), "its own face");
        assert!(!meets(T, [[0, 0, 0], [0, 0, 10], [-5, -5, 0]]), "along an edge");
        assert!(!meets(T, [[10, 10, 10], [11, 10, 10], [10, 11, 10]]));
        assert!(meets(T, [[-9, -9, 2], [30, -9, 2], [-9, 30, 2]]), "right through, square to an axis");
        assert!(!meets(T, [[-9, -9, 10], [30, -9, 10], [-9, 30, 10]]), "touching the tip");
        assert!(overlap([T[0], T[1], T[2]], [[10, 10, 0], T[0], T[1]]));
        assert!(!overlap([T[0], T[1], T[2]], [[10, 10, 0], T[2], T[1]]));
        assert!(!overlap([T[0], T[1], T[2]], [T[0], T[1], T[3]]));
    }
}
