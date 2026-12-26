//! Tetrahedra and what lies on the other side of each of their faces.

use super::assemble::PATCH;
use super::par;
use crate::mesh::Result;
use crate::vec3::*;

/// Corners of the face opposite each corner, pointing out of a tetrahedron that is the right way round.
pub const FACE: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];

pub struct Tets {
    pub corners: Vec<[u32; 4]>,
    /// Opposite each corner the next tetrahedron, or with the highest bit a triangle of the boundary.
    pub near: Vec<[u32; 4]>,
}

fn key(mut t: [u32; 3]) -> [u32; 3] {
    t.sort_unstable();
    t
}

impl Tets {
    pub fn new(points: &[V3], mut corners: Vec<[u32; 4]>, boundary: &[[u32; 3]]) -> Result<Tets> {
        for t in &mut corners {
            let [a, b, c, d] = t.map(|p| points[p as usize]);
            if dot(cross(sub(b, a), sub(c, a)), sub(d, a)) < 0.0 {
                t.swap(2, 3);
            }
        }
        // Faces in heaps by their lowest point; the two that are the same are in the same heap
        let mut start = vec![0u32; points.len() + 1];
        let lowest = |i: usize| -> [u32; 4] {
            let t = corners[i];
            [0, 1, 2, 3].map(|k| FACE[k].iter().map(|c| t[*c]).min().unwrap())
        };
        for i in 0..corners.len() {
            for p in lowest(i) {
                start[p as usize + 1] += 1;
            }
        }
        for t in boundary {
            start[*t.iter().min().unwrap() as usize + 1] += 1;
        }
        for i in 0..points.len() {
            start[i + 1] += start[i];
        }
        let mut next = start.clone();
        let mut heap = vec![0u32; *start.last().unwrap() as usize];
        for i in 0..corners.len() {
            for (k, p) in lowest(i).into_iter().enumerate() {
                heap[next[p as usize] as usize] = (4 * i + k) as u32;
                next[p as usize] += 1;
            }
        }
        for (i, t) in boundary.iter().enumerate() {
            let p = *t.iter().min().unwrap() as usize;
            heap[next[p] as usize] = PATCH | i as u32;
            next[p] += 1;
        }
        let of = |f: u32| -> [u32; 3] {
            if f & PATCH != 0 {
                key(boundary[(f & !PATCH) as usize])
            } else {
                let t = corners[f as usize / 4];
                key(FACE[f as usize % 4].map(|c| t[c]))
            }
        };
        let pairs = par::ranges(points.len(), 512, |r| {
            let mut out: Vec<(u32, u32)> = vec![];
            let mut lost = None;
            let mut list: Vec<([u32; 3], u32)> = vec![];
            for p in r {
                list.clear();
                list.extend(heap[start[p] as usize..start[p + 1] as usize].iter().map(|f| (of(*f), *f)));
                list.sort_unstable();
                let mut i = 0;
                while i < list.len() {
                    if i + 1 < list.len() && list[i].0 == list[i + 1].0 {
                        out.push((list[i].1, list[i + 1].1));
                        i += 2;
                    } else {
                        lost = lost.or(Some(p));
                        i += 1;
                    }
                }
            }
            (out, lost)
        });
        let mut near = vec![[u32::MAX; 4]; corners.len()];
        for (list, lost) in pairs {
            if let Some(p) = lost {
                let p = points[p];
                return Err(format!("The volume and the surface mesh do not match at ({:.6} {:.6} {:.6})", p[0], p[1], p[2]));
            }
            for (a, b) in list {
                for (f, g) in [(a, b), (b, a)] {
                    if f & PATCH == 0 {
                        near[f as usize / 4][f as usize % 4] = if g & PATCH != 0 { g } else { g / 4 };
                    }
                }
            }
        }
        Ok(Tets { corners, near })
    }
}
