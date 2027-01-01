//! A small space between triangles that stay as they are, filled by trying: the face with the fewest corners to choose
//! from goes first, and a choice that leaves another face without any is taken back. After Marot, Verhetsel and Remacle,
//! "Reviving the search for optimal tetrahedralizations" (2019), and Liu, Chen and Chen, "Small polyhedron reconnection"
//! (2007). Where no choice fits, one new point that sees every face does.

use super::exact::*;
use crate::fill::tets::FACE;

/// Choices tried for one pocket before it is made larger instead.
const TRIES: usize = 1500;

pub enum Filled {
    With(Vec<[u32; 4]>),
    /// All faces joined to a new point here.
    Round(P),
    No,
}

/// How good a tetrahedron is, from 1 for an even one to 0 for a flat one.
fn shape(t: [P; 4]) -> f64 {
    let long: f64 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        .iter()
        .map(|(i, j)| (0..3).map(|k| ((t[*i][k] - t[*j][k]) as f64).powi(2)).sum::<f64>())
        .sum();
    volume(t[0], t[1], t[2], t[3]) as f64 * 2f64.sqrt() / (long / 6.0).powf(1.5)
}

#[derive(Clone)]
struct Face {
    /// Pointing out of the pocket.
    corners: [u32; 3],
    /// Corners that make a tetrahedron with it, the best last.
    choices: Vec<(f64, u32)>,
}

fn key(mut f: [u32; 3]) -> [u32; 3] {
    f.sort_unstable();
    f
}

/// Turned so that the lowest comes first: the same for faces that point the same way.
fn from_lowest(f: [u32; 3]) -> [u32; 3] {
    let k = (0..3).min_by_key(|k| f[*k]).unwrap();
    [f[k], f[(k + 1) % 3], f[(k + 2) % 3]]
}

struct Search<'a> {
    at: &'a dyn Fn(u32) -> P,
    corners: Vec<u32>,
    left: usize,
    made: Vec<[u32; 4]>,
}

impl Search<'_> {
    fn places(&self, t: [u32; 4]) -> [P; 4] {
        t.map(|c| (self.at)(c))
    }

    /// Whether `t` leaves the faces as they are: none passes through it, and one of its own in the same plane is the same.
    fn clear(&self, t: [u32; 4], faces: &[[u32; 3]]) -> bool {
        let p = self.places(t);
        let own = FACE.map(|f| f.map(|c| t[c]));
        faces.iter().all(|f| {
            if let Some(o) = own.iter().find(|o| key(**o) == key(*f)) {
                return from_lowest(*o) == from_lowest(*f);
            }
            let q = f.map(|c| (self.at)(c));
            !meets(p, q) && !FACE.iter().any(|o| overlap(o.map(|c| p[c]), q))
        })
    }

    fn choices(&self, f: [u32; 3], faces: &[[u32; 3]]) -> Vec<(f64, u32)> {
        let mut out: Vec<(f64, u32)> = vec![];
        for v in &self.corners {
            let t = [f[0], f[2], f[1], *v];
            if f.contains(v) {
                continue;
            }
            let p = self.places(t);
            if side(p[0], p[1], p[2], p[3]) <= 0 {
                continue;
            }
            let inside = |c: &u32| {
                let q = (self.at)(*c);
                !t.contains(c) && FACE.iter().all(|o| side(p[o[0]], p[o[1]], p[o[2]], q) <= 0)
            };
            if !self.corners.iter().any(inside) && self.clear(t, faces) {
                out.push((shape(p), *v));
            }
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0).then(b.1.cmp(&a.1)));
        out
    }

    fn go(&mut self, front: Vec<Face>) -> bool {
        if front.is_empty() {
            return true;
        }
        let Some(next) = (0..front.len()).min_by_key(|i| (front[*i].choices.len(), front[*i].corners)) else { return true };
        let f = front[next].corners;
        for (_, v) in front[next].choices.iter().rev() {
            if self.left == 0 {
                return false;
            }
            self.left -= 1;
            let t = [f[0], f[2], f[1], *v];
            let mut rest: Vec<Face> = front.iter().enumerate().filter(|x| x.0 != next).map(|x| x.1.clone()).collect();
            let mut fresh: Vec<[u32; 3]> = vec![];
            for o in &FACE[..3] {
                // Seen from what is left the face points the other way
                let o = o.map(|c| t[c]);
                match rest.iter().position(|r| key(r.corners) == key(o)) {
                    Some(i) => {
                        rest.swap_remove(i);
                    }
                    None => fresh.push([o[0], o[2], o[1]]),
                }
            }
            // What is left of the choices of the others once this space is taken
            let taken = self.places(t);
            for r in &mut rest {
                let g = r.corners;
                r.choices.retain(|(_, w)| {
                    let u = [g[0], g[2], g[1], *w];
                    !FACE.iter().any(|o| meets(self.places(u), o.map(|c| taken[c]))) && self.clear(u, &fresh)
                });
            }
            if rest.iter().any(|r| r.choices.is_empty()) {
                continue;
            }
            let all: Vec<[u32; 3]> = rest.iter().map(|r| r.corners).chain(fresh.iter().copied()).collect();
            for g in fresh {
                rest.push(Face { corners: g, choices: self.choices(g, &all) });
            }
            if rest.iter().any(|r| r.choices.is_empty()) {
                continue;
            }
            self.made.push(t);
            if self.go(rest) {
                return true;
            }
            self.made.pop();
        }
        false
    }
}

/// `faces` point out of the pocket.
pub fn fill(faces: &[[u32; 3]], at: &dyn Fn(u32) -> P) -> Filled {
    let mut corners: Vec<u32> = faces.iter().flatten().copied().collect();
    corners.sort_unstable();
    corners.dedup();
    if faces.len() <= 120 {
        let mut search = Search { at, corners, left: TRIES, made: vec![] };
        let front: Vec<Face> = faces.iter().map(|f| Face { corners: *f, choices: search.choices(*f, faces) }).collect();
        if front.iter().all(|f| !f.choices.is_empty()) && search.go(front) {
            return Filled::With(search.made);
        }
    }
    middle(faces, at).map_or(Filled::No, Filled::Round)
}

/// A point that sees all the faces from inside, as far from the nearest as can be found.
fn middle(faces: &[[u32; 3]], at: &dyn Fn(u32) -> P) -> Option<P> {
    use crate::vec3::*;
    let real = |p: P| p.map(|x| x as f64);
    let corners: Vec<V3> = faces.iter().flatten().map(|c| real(at(*c))).collect();
    let mut p = mean(corners.iter().copied());
    let planes: Vec<(V3, V3)> = faces
        .iter()
        .map(|f| {
            let [a, b, c] = f.map(|c| real(at(c)));
            (a, unit(cross(sub(b, a), sub(c, a))))
        })
        .collect();
    let mut step = corners.iter().map(|c| dist(*c, p)).fold(0.0, f64::max);
    let depth = |p: V3| planes.iter().map(|(a, n)| (dot(sub(*a, p), *n), *n)).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
    let mut best = (depth(p).0, p);
    for _ in 0..300 {
        let (d, n) = depth(p);
        if d > best.0 {
            best = (d, p);
        }
        p = sub(p, mul(n, step));
        step *= 0.96;
    }
    let p = best.1.map(|x| x.round() as i64);
    faces.iter().all(|f| side(at(f[0]), at(f[2]), at(f[1]), p) > 0).then_some(p)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn whole(faces: &[[u32; 3]], cells: &[[u32; 4]], p: &[P]) {
        let six = |t: [P; 4]| volume(t[0], t[1], t[2], t[3]);
        let round: i128 = faces.iter().map(|f| six([[0; 3], p[f[0] as usize], p[f[1] as usize], p[f[2] as usize]])).sum();
        assert!(cells.iter().all(|t| six(t.map(|c| p[c as usize])) > 0));
        assert_eq!(round, cells.iter().map(|t| six(t.map(|c| p[c as usize]))).sum::<i128>());
    }

    fn cube(other: bool) -> (Vec<P>, Vec<[u32; 3]>) {
        let p: Vec<P> = (0..8).map(|i| [i & 1, i >> 1 & 1, i >> 2 & 1].map(|x| 100 * x)).collect();
        let squares = [[0u32, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        let split = |(i, q): (usize, &[u32; 4])| {
            if other && i == 1 { [[q[1], q[2], q[3]], [q[1], q[3], q[0]]] } else { [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] }
        };
        (p, squares.iter().enumerate().flat_map(split).collect())
    }

    #[test]
    fn cubes_with_any_diagonals() {
        for other in [false, true] {
            let (p, faces) = cube(other);
            match fill(&faces, &|c| p[c as usize]) {
                Filled::With(cells) => whole(&faces, &cells, &p),
                Filled::Round(m) => assert!(m.iter().all(|x| *x > 0 && *x < 100)),
                Filled::No => panic!(),
            }
        }
    }

    #[test]
    fn a_twisted_prism_takes_a_new_point() {
        // Schoenhardt's: no corners fit, but a point in the middle does
        let p: Vec<P> = vec![[1000, 0, 0], [-500, 866, 0], [-500, -866, 0], [866, 500, 1000], [-866, 500, 1000], [0, -1000, 1000]];
        let sides = |turned: bool| {
            let mut f = vec![[0u32, 2, 1], [3, 4, 5]];
            for i in 0..3u32 {
                let (a, b, c, d) = (i, (i + 1) % 3, 3 + (i + 1) % 3, 3 + i);
                f.extend(if turned { [[a, b, d], [b, c, d]] } else { [[a, b, c], [a, c, d]] });
            }
            f
        };
        let kinds: Vec<Filled> = [false, true].iter().map(|t| fill(&sides(*t), &|c| p[c as usize])).collect();
        assert!(kinds.iter().any(|k| matches!(k, Filled::Round(_))) && kinds.iter().any(|k| matches!(k, Filled::With(_))));
    }
}
