//! A mesh from faces that already know the cells on both sides, numbered as OpenFOAM wants it.

use super::par;
use crate::mesh::*;
use crate::vec3::*;

/// What a face points into: a cell, or with the highest bit a patch.
pub const PATCH: u32 = 1 << 31;

#[derive(Default)]
pub struct Parts {
    pub flat: Vec<u32>,
    pub end: Vec<u32>,
    /// The cell it points out of, and what it points into.
    pub sides: Vec<(u32, u32)>,
}

impl Parts {
    /// Corners that are the same point count once, and a face without an area left is none.
    pub fn face(&mut self, corners: &[u32], from: u32, into: u32) {
        let start = self.flat.len();
        for p in corners {
            if self.flat.len() == start || *self.flat.last().unwrap() != *p {
                self.flat.push(*p);
            }
        }
        while self.flat.len() > start + 1 && self.flat[start] == *self.flat.last().unwrap() {
            self.flat.pop();
        }
        if self.flat.len() < start + 3 {
            self.flat.truncate(start);
            return;
        }
        self.end.push(self.flat.len() as u32);
        self.sides.push((from, into));
    }

    pub fn append(&mut self, other: Parts) {
        let shift = self.flat.len() as u32;
        self.flat.extend(other.flat);
        self.end.extend(other.end.iter().map(|e| e + shift));
        self.sides.extend(other.sides);
    }

    pub fn corners(&self, f: usize) -> &[u32] {
        let start = if f == 0 { 0 } else { self.end[f - 1] as usize };
        &self.flat[start..self.end[f] as usize]
    }

    pub fn finish(self, points: Vec<V3>, n_cells: usize, patches: Vec<Patch>) -> Mesh {
        self.finish_numbered(points, n_cells, patches).0
    }

    /// The mesh, and the number each cell has in it.
    pub fn finish_numbered(self, points: Vec<V3>, n_cells: usize, patches: Vec<Patch>) -> (Mesh, Vec<u32>) {
        // Cells near each other get numbers near each other: the solver's memory is used in order
        let mut sum = vec![([0.0f64; 3], 0u32); n_cells];
        // Some at a time, for the sake of memory
        for (i, sides) in self.sides.chunks(1 << 20).enumerate() {
            let middles =
                par::map(sides.len(), |k| mean(self.corners((i << 20) + k).iter().map(|p| points[*p as usize])));
            for ((from, into), at) in sides.iter().copied().zip(middles) {
                for cell in [from, into] {
                    if cell & PATCH == 0 {
                        let s = &mut sum[cell as usize];
                        s.0 = add(s.0, at);
                        s.1 += 1;
                    }
                }
            }
        }
        let used: Vec<u32> = (0..n_cells as u32).filter(|c| sum[*c as usize].1 > 0).collect();
        let (mut low, mut high) = ([f64::MAX; 3], [f64::MIN; 3]);
        for c in &used {
            let s = &mut sum[*c as usize];
            s.0 = mul(s.0, 1.0 / s.1 as f64);
            for k in 0..3 {
                low[k] = low[k].min(s.0[k]);
                high[k] = high[k].max(s.0[k]);
            }
        }
        let wide = (0..3).map(|k| high[k] - low[k]).fold(1e-300, f64::max);
        let spread = |x: f64| {
            let mut v = (x / wide * 2097151.0) as u64 & 0x1f_ffff;
            v = (v | v << 32) & 0x1f00000000ffff;
            v = (v | v << 16) & 0x1f0000ff0000ff;
            v = (v | v << 8) & 0x100f00f00f00f00f;
            v = (v | v << 4) & 0x10c30c30c30c30c3;
            (v | v << 2) & 0x1249249249249249
        };
        let mut order: Vec<(u64, u32)> = par::map(used.len(), |i| {
            let p = sub(sum[used[i] as usize].0, low);
            (spread(p[0]) | spread(p[1]) << 1 | spread(p[2]) << 2, used[i])
        });
        par::sort(&mut order);
        let mut number = vec![u32::MAX; n_cells];
        for (i, (_, c)) in order.iter().enumerate() {
            number[*c as usize] = i as u32;
        }
        drop((sum, used, order));

        // Lower cell first; then by owner and neighbour, with the patches at the end
        let mut list: Vec<(u64, u32, bool)> = par::map(self.sides.len(), |f| {
            let (from, into) = self.sides[f];
            let a = number[from as usize];
            if into & PATCH != 0 {
                return ((into as u64) << 32 | a as u64, f as u32, false);
            }
            let b = number[into as usize];
            ((a.min(b) as u64) << 32 | a.max(b) as u64, f as u32, a > b)
        });
        par::sort(&mut list);
        let mut mesh = Mesh { faces: Faces::new(), ..Default::default() };
        mesh.faces.offset.reserve(list.len());
        for (_, f, _) in &list {
            mesh.faces.offset.push(mesh.faces.offset.last().unwrap() + self.corners(*f as usize).len());
        }
        mesh.faces.points = vec![0; self.flat.len()];
        let mut jobs = vec![];
        let mut rest = &mut mesh.faces.points[..];
        for part in list.chunks(1 << 15) {
            let (mine, others) = rest.split_at_mut(part.iter().map(|x| self.corners(x.1 as usize).len()).sum());
            jobs.push((part, mine));
            rest = others;
        }
        par::each(jobs, |(part, mut to)| {
            for (_, f, turn) in part {
                let from = self.corners(*f as usize);
                let (face, others) = to.split_at_mut(from.len());
                face.copy_from_slice(from);
                if *turn {
                    face[1..].reverse();
                }
                to = others;
            }
        });
        drop(self);
        // Points in the order they are needed
        let mut fresh = vec![u32::MAX; points.len()];
        mesh.points.reserve(points.len());
        for p in &mut mesh.faces.points {
            let n = &mut fresh[*p as usize];
            if *n == u32::MAX {
                *n = mesh.points.len() as u32;
                mesh.points.push(points[*p as usize]);
            }
            *p = *n;
        }
        let mut sizes = vec![0usize; patches.len()];
        let mut inner = 0;
        mesh.owner.reserve(list.len());
        for (key, ..) in list {
            let high = (key >> 32) as u32;
            if high & PATCH != 0 {
                sizes[(high & !PATCH) as usize] += 1;
                mesh.owner.push(key as u32);
            } else {
                inner += 1;
                mesh.owner.push(high);
                mesh.neighbour.push(key as u32);
            }
        }
        for (patch, size) in patches.into_iter().zip(sizes) {
            mesh.patches.push(Patch { start: inner, size, ..patch });
            inner += size;
        }
        (mesh, number)
    }
}
