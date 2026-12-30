//! A piece of a mesh, taken out to be worked on and put back. What is to be repaired is mostly a few hundred cells of
//! millions, and every round of repairs reads all of the mesh it is given.

use crate::fill::assemble::{Parts, PATCH};
use crate::mesh::*;
use crate::vec3::*;
use std::collections::{HashMap, HashSet};

/// The patch where the piece was cut. Its faces and points stay as they are, and nothing is asked of them.
pub const CUT: &str = "(cut)";

pub fn is_cut(p: &Patch) -> bool {
    p.name == CUT
}

pub struct Piece {
    pub mesh: Mesh,
    inside: Vec<bool>,
}

fn bits(p: V3) -> [u64; 3] {
    p.map(f64::to_bits)
}

/// These cells with so many rings of neighbours. None if that is more than a part of the mesh worth the trouble.
pub fn take(mesh: &Mesh, cells: &HashSet<u32>, rings: usize) -> Option<Piece> {
    let mut inside = vec![false; mesh.n_cells()];
    cells.iter().for_each(|c| inside[*c as usize] = true);
    let pairs = || (0..mesh.n_internal()).map(|f| (mesh.owner[f] as usize, mesh.neighbour[f] as usize));
    for _ in 0..rings {
        let next: Vec<usize> = pairs().filter(|(a, b)| inside[*a] != inside[*b]).map(|(a, b)| if inside[a] { b } else { a }).collect();
        next.into_iter().for_each(|c| inside[c] = true);
    }
    let mut number = vec![u32::MAX; inside.len()];
    let mut many = 0;
    for c in (0..inside.len()).filter(|c| inside[*c]) {
        number[c] = many;
        many += 1;
    }
    if many == 0 || 3 * many as usize > inside.len() || mesh.patches.iter().any(|p| p.coupled()) {
        return None;
    }
    let cut = PATCH | mesh.patches.len() as u32;
    let mut parts = Parts::default();
    for (a, b, f) in pairs().enumerate().map(|(f, (a, b))| (a, b, f)) {
        match (inside[a], inside[b]) {
            (true, true) => parts.face(&mesh.faces[f], number[a], number[b]),
            (true, false) => parts.face(&mesh.faces[f], number[a], cut),
            (false, true) => parts.face(&turned(&mesh.faces[f]), number[b], cut),
            _ => {}
        }
    }
    for (k, p) in mesh.patches.iter().enumerate() {
        for f in (p.start..p.start + p.size).filter(|f| inside[mesh.owner[*f] as usize]) {
            parts.face(&mesh.faces[f], number[mesh.owner[f] as usize], PATCH | k as u32);
        }
    }
    let mut patches = mesh.patches.clone();
    patches.push(Patch { name: CUT.into(), kind: "patch".into(), extra: vec![], start: 0, size: 0 });
    Some(Piece { mesh: parts.finish(mesh.points.clone(), many as usize, patches), inside })
}

fn turned(f: &[u32]) -> Vec<u32> {
    let mut f = f.to_vec();
    f[1..].reverse();
    f
}

impl Piece {
    /// What a cell of the whole mesh is called in the piece.
    pub fn number(&self, cell: u32) -> u32 {
        self.inside[..cell as usize].iter().filter(|i| **i).count() as u32
    }

    /// The mesh it is from with `new` in its place. None if where it was cut is no longer the same.
    pub fn put_back(&self, mesh: &Mesh, new: &Mesh) -> Option<Mesh> {
        put_back(mesh, &[(self, new)])
    }

    /// Marks its cells in a list of the whole mesh's, unless one of them or beside them is marked already.
    pub fn claim(&self, mesh: &Mesh, taken: &mut [bool]) -> bool {
        let clash = |a: u32, b: u32| self.inside[a as usize] && (taken[a as usize] || taken[b as usize]);
        if (0..mesh.n_internal()).any(|f| clash(mesh.owner[f], mesh.neighbour[f]) || clash(mesh.neighbour[f], mesh.owner[f])) {
            return false;
        }
        taken.iter_mut().zip(&self.inside).for_each(|(t, i)| *t |= i);
        true
    }
}

/// The mesh that some pieces are from, none of them beside another, with what they have become in their places.
pub fn put_back(mesh: &Mesh, all: &[(&Piece, &Mesh)]) -> Option<Mesh> {
    const OUTSIDE: usize = usize::MAX;
    let mut of = vec![OUTSIDE; mesh.n_cells()];
    for (k, (piece, _)) in all.iter().enumerate() {
        of.iter_mut().zip(&piece.inside).filter(|x| *x.1).for_each(|x| *x.0 = k);
    }
    // Points of the pieces have other numbers by now. Those on the cuts have not moved, and only those are shared
    let mut same: HashMap<[u64; 3], u32> = HashMap::new();
    let mut across: HashMap<Vec<u32>, u32> = HashMap::new();
    let key = |mut f: Vec<u32>| {
        f.sort_unstable();
        f
    };
    let mut parts = Parts::default();
    for f in 0..mesh.n_internal() {
        let (a, b) = (mesh.owner[f], mesh.neighbour[f]);
        match (of[a as usize], of[b as usize]) {
            (OUTSIDE, OUTSIDE) => parts.face(&mesh.faces[f], a, b),
            (i, j) if i == j => {}
            (i, j) if i != OUTSIDE && j != OUTSIDE => return None,
            (i, _) => {
                for p in &mesh.faces[f] {
                    if same.insert(bits(mesh.points[*p as usize]), *p).is_some_and(|o| o != *p) {
                        return None;
                    }
                }
                across.insert(key(mesh.faces[f].to_vec()), if i == OUTSIDE { a } else { b });
            }
        }
    }
    for (k, p) in mesh.patches.iter().enumerate() {
        for f in (p.start..p.start + p.size).filter(|f| of[mesh.owner[*f] as usize] == OUTSIDE) {
            parts.face(&mesh.faces[f], mesh.owner[f], PATCH | k as u32);
        }
    }
    let mut points = mesh.points.clone();
    let mut first = mesh.n_cells() as u32;
    for (_, new) in all {
        let there: Vec<u32> = new
            .points
            .iter()
            .map(|p| {
                same.get(&bits(*p)).copied().unwrap_or_else(|| {
                    points.push(*p);
                    points.len() as u32 - 1
                })
            })
            .collect();
        for f in 0..new.faces.len() {
            let corners: Vec<u32> = new.faces[f].iter().map(|p| there[*p as usize]).collect();
            let own = first + new.owner[f];
            let other = match new.neighbour.get(f) {
                Some(n) => first + n,
                None => match new.patch_of(f) {
                    k if k < mesh.patches.len() => PATCH | k as u32,
                    _ => across.remove(&key(corners.clone()))?,
                },
            };
            parts.face(&corners, own, other);
        }
        first += new.n_cells() as u32;
    }
    across.is_empty().then(|| parts.finish(points, first as usize, mesh.patches.clone()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::block;

    #[test]
    fn a_piece_goes_back_where_it_was() {
        let m = block(9);
        let (before, middle) = (m.geometry(), 364);
        let piece = take(&m, &HashSet::from([middle]), 1).unwrap();
        assert_eq!(piece.mesh.n_cells(), 7);
        let cut = piece.mesh.patches.last().unwrap();
        assert_eq!((cut.name.as_str(), cut.size), (CUT, 30));
        // A point of the middle cell that is not on the cut may move
        let back = piece.put_back(&m, &piece.mesh).unwrap();
        assert_eq!((back.n_cells(), back.faces.len(), back.points.len()), (m.n_cells(), m.faces.len(), m.points.len()));
        let sizes = |m: &Mesh| m.patches.iter().map(|p| p.size).collect::<Vec<_>>();
        assert_eq!(sizes(&back), sizes(&m));
        let after = back.geometry();
        let sum = |g: &Geometry| g.cell_volume.iter().sum::<f64>();
        assert!((sum(&before) - sum(&after)).abs() < 1e-12 && after.cell_volume.iter().all(|v| *v > 0.0));
        // Moved where it was cut it fits no more
        let mut wrong = piece.mesh.clone();
        let p = wrong.faces[cut.start][0] as usize;
        wrong.points[p][0] += 1e-9;
        assert!(piece.put_back(&m, &wrong).is_none());
        // Two at a time, if they are not beside each other
        let two = [0, 728].map(|c| take(&m, &HashSet::from([c]), 2).unwrap());
        let mut taken = vec![false; m.n_cells()];
        assert!(two.iter().all(|p| p.claim(&m, &mut taken)) && !piece.claim(&m, &mut vec![true; m.n_cells()]));
        let back = put_back(&m, &[(&two[0], &two[0].mesh), (&two[1], &two[1].mesh)]).unwrap();
        assert_eq!((back.n_cells(), back.faces.len(), sizes(&back)), (m.n_cells(), m.faces.len(), sizes(&m)));
        // Too much of the mesh to be worth it
        assert!(take(&m, &HashSet::from([middle]), 6).is_none());
    }
}
