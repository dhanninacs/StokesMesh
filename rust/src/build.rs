//! Puts a mesh together from cells given as loose faces.

use crate::mesh::*;
use crate::vec3::*;
use std::collections::{BTreeMap, HashMap};

/// What is known of a face on the boundary: its patch, how many came before it, and the corner it starts at.
pub struct Given {
    patch: usize,
    order: usize,
    first: u32,
}

/// Cells as lists of faces, each written so that it points out of its cell. Faces that two cells share are found by
/// their points; the others go to the patch they were given.
#[derive(Default)]
pub struct Builder {
    pub points: Vec<V3>,
    pub cells: Vec<Vec<Vec<u32>>>,
    /// Name, type and other entries of each patch.
    pub patches: Vec<Patch>,
    pub on_patch: HashMap<Vec<u32>, Given>,
    pub cell_zones: BTreeMap<String, Vec<u32>>,
}

pub fn key(f: &[u32]) -> Vec<u32> {
    let mut k = f.to_vec();
    k.sort_unstable();
    k
}

pub fn reversed(f: &[u32]) -> Vec<u32> {
    let mut r = vec![f[0]];
    r.extend(f[1..].iter().rev());
    r
}

impl Builder {
    pub fn from(mesh: &Mesh) -> Builder {
        Builder {
            points: mesh.points.clone(),
            patches: mesh.patches.clone(),
            cell_zones: mesh.cell_zones.clone(),
            ..Default::default()
        }
    }

    pub fn point(&mut self, p: V3) -> u32 {
        self.points.push(p);
        self.points.len() as u32 - 1
    }

    pub fn boundary(&mut self, f: &[u32], patch: usize) {
        let given = Given { patch, order: self.on_patch.len(), first: f[0] };
        self.on_patch.insert(key(f), given);
    }

    /// Number the faces as OpenFOAM wants them and drop points that are not used.
    pub fn finish(self) -> Result<Mesh> {
        self.assemble(false)
    }

    /// The same, where a face given to a patch stays there even when two cells have it.
    pub fn finish_split(self) -> Result<Mesh> {
        self.assemble(true)
    }

    fn assemble(self, keep_patches: bool) -> Result<Mesh> {
        let mut seen: HashMap<Vec<u32>, (u32, u32)> = HashMap::new();
        let mut inner: Vec<Vec<(u32, u32, u32)>> = vec![vec![]; self.cells.len()];
        let mut doubled: Vec<(Vec<u32>, (u32, u32))> = vec![];
        for (c, faces) in self.cells.iter().enumerate() {
            for (i, f) in faces.iter().enumerate() {
                if keep_patches && self.on_patch.contains_key(&key(f)) {
                    doubled.push((key(f), (c as u32, i as u32)));
                } else if let Some((other, j)) = seen.remove(&key(f)) {
                    if other as usize == c {
                        return Err(format!("Cell {c} has the same face twice"));
                    }
                    inner[other as usize].push((c as u32, other, j));
                } else {
                    seen.insert(key(f), (c as u32, i as u32));
                }
            }
        }
        let mut mesh = Mesh { faces: Faces::new(), cell_zones: self.cell_zones, ..Default::default() };
        for (c, list) in inner.iter_mut().enumerate() {
            list.sort_unstable();
            for (n, _, i) in list.iter() {
                mesh.faces.push(&self.cells[c][*i as usize]);
                mesh.owner.push(c as u32);
                mesh.neighbour.push(*n);
            }
        }
        let mut outer: Vec<Vec<(usize, u32, u32, u32)>> = vec![vec![]; self.patches.len()];
        for (k, at) in seen.into_iter().chain(doubled) {
            match self.on_patch.get(&k) {
                // The faces of a coupled patch answer those of another one by their order and their first corners
                Some(g) if self.patches[g.patch].coupled() => outer[g.patch].push((g.order, at.0, at.1, g.first)),
                Some(g) => outer[g.patch].push((0, at.0, at.1, u32::MAX)),
                None => {
                    let p = mean(k.iter().map(|i| self.points[*i as usize]));
                    return Err(format!("A face at ({:.6} {:.6} {:.6}) belongs to one cell only and to no patch", p[0], p[1], p[2]));
                }
            }
        }
        for (patch, mut list) in self.patches.into_iter().zip(outer) {
            list.sort_unstable();
            mesh.patches.push(Patch { start: mesh.faces.len(), size: list.len(), ..patch });
            for (_, c, i, first) in list {
                let mut f = self.cells[c as usize][i as usize].clone();
                if let Some(k) = f.iter().position(|p| *p == first) {
                    f.rotate_left(k);
                }
                mesh.faces.push(&f);
                mesh.owner.push(c);
            }
        }
        let mut number = vec![u32::MAX; self.points.len()];
        for p in &mut mesh.faces.points {
            let n = &mut number[*p as usize];
            if *n == u32::MAX {
                *n = mesh.points.len() as u32;
                mesh.points.push(self.points[*p as usize]);
            }
            *p = *n;
        }
        Ok(mesh)
    }
}

/// The faces of a cell, each pointing out of it.
pub fn outward(mesh: &Mesh, cell: &[(u32, bool)]) -> Vec<Vec<u32>> {
    cell.iter()
        .map(|(f, out)| {
            let f = &mesh.faces[*f as usize];
            if *out {
                f.to_vec()
            } else {
                reversed(f)
            }
        })
        .collect()
}
