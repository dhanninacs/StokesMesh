//! Every cell of a mesh split at its corners: a cube into eight, any other cell into one for each corner. Done a few
//! times over it makes a very large mesh out of one that was quick to make and to look at.
//!
//! A new point goes to the middle of every edge, face and cell. A corner's cell is bounded by the pieces of the faces
//! that meet there and, against the cell of the corner at the other end of an edge, by a face through the middles of
//! that edge, of the two faces beside it, and of the cell. Nothing is asked of a neighbour, so the pieces of a
//! decomposed mesh are split one at a time and still fit: only one of them is ever in memory. Both sides of the faces
//! between two pieces list the parts of a face from the same corner on.
//!
//! The method is known as mesh multiplication (Houzeaux, de la Cruz, Owen and Vázquez, 2013). The walls keep the shape of
//! the mesh it starts from.

use crate::check::{self, Limits};
use crate::fill::par;
use crate::improve;
use crate::mesh::*;
use crate::vec3::*;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// A name no patch in a file can have.
const CUT: &str = "cut out";
const ENDS: &str = "Too many points for one piece; decompose the mesh into more pieces";

/// Whether this side of a pair of coupled patches lists its faces from the other's point of view.
fn second_side(patches: &[Patch], at: usize) -> bool {
    let p = &patches[at];
    let get = |k: &str| p.extra.iter().find(|e| e.0 == k).map(|e| e.1.as_str());
    let number = |k| get(k).and_then(|v| v.parse::<i64>().ok());
    if let (Some(mine), Some(theirs)) = (number("myProcNo"), number("neighbProcNo")) {
        return mine > theirs;
    }
    get("neighbourPatch").is_some_and(|other| patches[..at].iter().any(|q| q.name == other))
}

/// The edges of a mesh as sorted pairs of points.
struct Edges(Vec<(u32, u32)>, Vec<u32>);

impl Edges {
    fn new(mesh: &Mesh) -> Edges {
        let faces = &mesh.faces;
        let mut all: Vec<(u32, u32)> = par::ranges(faces.len(), 4096, |r| {
            r.flat_map(|f| {
                let f = &faces[f];
                (0..f.len()).map(move |i| (f[i].min(f[(i + 1) % f.len()]), f[i].max(f[(i + 1) % f.len()])))
            })
            .collect::<Vec<_>>()
        })
        .concat();
        par::sort(&mut all);
        all.dedup();
        // Where the edges of each point begin: they are found among a handful
        let mut first = vec![0u32; mesh.points.len() + 1];
        for e in &all {
            first[e.0 as usize + 1] += 1;
        }
        for i in 1..first.len() {
            first[i] += first[i - 1];
        }
        Edges(all, first)
    }
    fn at(&self, a: u32, b: u32) -> u32 {
        let (a, b) = (a.min(b), a.max(b));
        let from = self.1[a as usize];
        let some = &self.0[from as usize..self.1[a as usize + 1] as usize];
        from + some.partition_point(|e| e.1 < b) as u32
    }
}

/// Where each cell's faces are in one long list; those that point out of it are told by its owner.
fn faces_of(mesh: &Mesh) -> (Vec<u32>, Vec<u32>) {
    let mut first = vec![0u32; mesh.n_cells() + 1];
    for c in mesh.owner.iter().chain(&mesh.neighbour) {
        first[*c as usize + 1] += 1;
    }
    for i in 1..first.len() {
        first[i] += first[i - 1];
    }
    let (mut next, mut list) = (first.clone(), vec![0u32; mesh.owner.len() + mesh.neighbour.len()]);
    for cells in [&mesh.owner, &mesh.neighbour] {
        for (f, c) in cells.iter().enumerate() {
            let n = &mut next[*c as usize];
            list[*n as usize] = f as u32;
            *n += 1;
        }
    }
    (first, list)
}

type Quad = [u32; 4];
/// What one cell gives: its faces with owner and neighbour, the face each is a part of, and its new cells that are cubes.
type Part = (Vec<(u32, u32, Quad)>, Vec<u32>, Vec<Cube>);

/// The eight corners of a cube, the first four round towards the other four. Zeros stand for a cell that is none.
type Cube = [u32; 8];

/// For each corner of a cube the ends of its three edges, in the order that makes their volume positive.
const ENDS_AT: [[usize; 4]; 8] =
    [[0, 1, 3, 4], [1, 2, 0, 5], [2, 3, 1, 6], [3, 0, 2, 7], [4, 7, 5, 0], [5, 4, 6, 1], [6, 5, 7, 2], [7, 6, 4, 3]];

/// How square a corner is: one if it is, nothing if flat, and less if it is turned over.
fn square(points: &[V3], at: [u32; 4]) -> f64 {
    let [o, a, b, c] = at.map(|p| points[p as usize]);
    let (a, b, c) = (sub(a, o), sub(b, o), sub(c, o));
    dot(cross(a, b), c) / (norm(a) * norm(b) * norm(c)).max(1e-300)
}

fn at_corner(cube: &Cube, k: usize) -> [u32; 4] {
    ENDS_AT[k].map(|i| cube[i])
}

/// Corners below this are put right: cells that are turned over in a corner fall apart when they are split again.
const SQUARE: f64 = 0.03;

/// Move points of cubes that are turned over in a corner until they are not. Points that are `held` stay. Returns the
/// cubes that are left.
fn untangle(points: &mut [V3], cubes: &[Cube], held: &[bool]) -> Vec<u32> {
    let worst = |points: &[V3], c: &Cube| (0..8).map(|k| square(points, at_corner(c, k))).fold(1.0, f64::min);
    let bad = |points: &[V3]| -> Vec<u32> {
        par::ranges(cubes.len(), 4096, |r| {
            r.filter(|i| cubes[*i] != [0; 8] && worst(points, &cubes[*i]) < SQUARE).map(|i| i as u32).collect::<Vec<_>>()
        })
        .concat()
    };
    let mut left = bad(points);
    // Where each point that moves began: none goes far from there
    let mut home: BTreeMap<u32, V3> = BTreeMap::new();
    for _ in 0..12 {
        if left.is_empty() {
            break;
        }
        // The points that may move, and every corner that each has a part in
        let mut list: Vec<u32> = left.iter().flat_map(|c| cubes[*c as usize]).filter(|p| !held[*p as usize]).collect();
        list.sort_unstable();
        list.dedup();
        let mut moves = vec![false; points.len()];
        list.iter().for_each(|p| moves[*p as usize] = true);
        let near = par::ranges(cubes.len(), 4096, |r| {
            r.filter(|i| cubes[*i].iter().any(|p| moves[*p as usize])).map(|i| i as u32).collect::<Vec<_>>()
        })
        .concat();
        let mut round: BTreeMap<u32, Vec<[u32; 4]>> = BTreeMap::new();
        for c in &near {
            for k in 0..8 {
                let at = at_corner(&cubes[*c as usize], k);
                at.iter().filter(|p| moves[**p as usize]).for_each(|p| round.entry(*p).or_default().push(at));
            }
        }
        for (p, corners) in &round {
            let p = *p as usize;
            let score = |points: &[V3]| corners.iter().map(|c| square(points, *c)).fold(1.0, f64::min);
            let mut best = score(points);
            if best > 2.0 * SQUARE {
                continue;
            }
            let home = *home.entry(p as u32).or_insert(points[p]);
            let others = || corners.iter().flatten().filter(|q| **q != p as u32).map(|q| dist(points[*q as usize], home));
            let (near, far) = (others().fold(f64::MAX, f64::min), others().fold(0.0, f64::max));
            let reach = far.min(4.0 * near);
            let mut step = 0.3 * reach;
            while step > 1e-4 * reach && best < 4.0 * SQUARE {
                let from = points[p];
                let mut to = from;
                for x in -1..=1 {
                    for y in -1..=1 {
                        for z in -1..=1 {
                            points[p] = add(from, mul([x as f64, y as f64, z as f64], step));
                            let s = if dist(points[p], home) < reach { score(points) } else { -1.0 };
                            if s > best {
                                (best, to) = (s, points[p]);
                            }
                        }
                    }
                }
                points[p] = to;
                if to == from {
                    step *= 0.5;
                }
            }
        }
        left = bad(points);
    }
    // Where it did not work out the points go back, and those beside them that rely on it
    for _ in 0..50 {
        let back: Vec<u32> = left.iter().flat_map(|c| cubes[*c as usize]).filter(|p| home.contains_key(p)).collect();
        if back.is_empty() {
            break;
        }
        for p in back {
            if let Some(at) = home.remove(&p) {
                points[p as usize] = at;
            }
        }
        left = bad(points);
    }
    left
}

/// The cells within three of these, and all that is needed to move their points as a mesh of its own. Returns it with
/// which of the whole mesh's points each of its points is. What it was cut out along is a patch of the name `CUT`.
pub fn part_near(mesh: &Mesh, seeds: &[u32]) -> (Mesh, Vec<u32>) {
    let (inside, all) = (mesh.n_internal(), mesh.faces.len());
    let mut keep = vec![false; mesh.n_cells()];
    seeds.iter().for_each(|c| keep[*c as usize] = true);
    let sides = |f: usize| std::iter::once(mesh.owner[f]).chain((f < inside).then(|| mesh.neighbour[f])).map(|c| c as usize);
    let mut near = vec![false; mesh.points.len()];
    for _ in 0..3 {
        for f in (0..all).filter(|f| sides(*f).any(|c| keep[c])) {
            mesh.faces[f].iter().for_each(|p| near[*p as usize] = true);
        }
        for f in (0..all).filter(|f| mesh.faces[*f].iter().any(|p| near[*p as usize])) {
            sides(f).for_each(|c| keep[c] = true);
        }
    }
    let mut number = vec![u32::MAX; keep.len()];
    keep.iter().zip(&mut number).filter(|(k, _)| **k).enumerate().for_each(|(i, (_, n))| *n = i as u32);
    let mut part = Mesh { faces: Faces::new(), ..Default::default() };
    let (mut points, mut from) = (BTreeMap::new(), vec![]);
    let mut put = |part: &mut Mesh, f: usize, turned: bool| {
        let mut v = mesh.faces[f].to_vec();
        if turned {
            v[1..].reverse();
        }
        for p in &mut v {
            *p = *points.entry(*p).or_insert_with(|| {
                from.push(*p);
                from.len() as u32 - 1
            });
        }
        part.faces.push(&v);
    };
    // Cells keep their order, so that the faces do too
    for f in (0..inside).filter(|f| sides(*f).all(|c| keep[c])) {
        put(&mut part, f, false);
        part.owner.push(number[mesh.owner[f] as usize]);
        part.neighbour.push(number[mesh.neighbour[f] as usize]);
    }
    for p in &mesh.patches {
        let start = part.owner.len();
        for f in (p.start..p.start + p.size).filter(|f| keep[mesh.owner[*f] as usize]) {
            put(&mut part, f, false);
            part.owner.push(number[mesh.owner[f] as usize]);
        }
        part.patches.push(Patch { start, size: part.owner.len() - start, ..p.clone() });
    }
    let start = part.owner.len();
    for f in (0..inside).filter(|f| sides(*f).filter(|c| keep[*c]).count() == 1) {
        let turned = !keep[mesh.owner[f] as usize];
        put(&mut part, f, turned);
        part.owner.push(number[if turned { mesh.neighbour[f] } else { mesh.owner[f] } as usize]);
    }
    part.patches.push(Patch { name: CUT.into(), kind: "patch".into(), extra: vec![], start, size: part.owner.len() - start });
    part.points = from.iter().map(|p| mesh.points[*p as usize]).collect();
    (part, from)
}

/// Every cell split once.
#[cfg(test)]
pub fn split(mesh: &Mesh) -> Result<Mesh> {
    Ok(split_and_mend(mesh, false)?.0)
}

/// The same, with how many of the new cells were turned over in a corner and could not be put right.
fn split_and_mend(mesh: &Mesh, as_made: bool) -> Result<(Mesh, usize)> {
    if let Some(p) = mesh.patches.iter().find(|p| p.kind == "empty" || p.kind == "wedge") {
        return Err(format!("Patch {} is {}: a 2D mesh would get a second row of cells", p.name, p.kind));
    }
    let (np, nf, nc) = (mesh.points.len(), mesh.faces.len(), mesh.n_cells());
    let edges = Edges::new(mesh);
    let ne = edges.0.len();
    if np + ne + nf + nc >= u32::MAX as usize {
        return Err(ENDS.into());
    }
    let (on_edge, on_face, on_cell) = (np as u32, (np + ne) as u32, (np + ne + nf) as u32);
    let (first, list) = faces_of(mesh);
    let mine = |c: usize| &list[first[c] as usize..first[c + 1] as usize];
    // The corners of each cell in order: its new cells
    let corners: Vec<Vec<u32>> = par::map(nc, |c| {
        let mut v: Vec<u32> = mine(c).iter().flat_map(|f| mesh.faces[*f as usize].iter().copied()).collect();
        v.sort_unstable();
        v.dedup();
        v
    });
    let mut cell = Vec::with_capacity(nc + 1);
    cell.push(0u32);
    for v in &corners {
        cell.push(cell[cell.len() - 1].checked_add(v.len() as u32).ok_or(ENDS)?);
    }
    let new_cell = |c: usize, p: u32| cell[c] + corners[c].binary_search(&p).expect("a corner of the cell") as u32;

    let mut points = Vec::with_capacity(np + ne + nf + nc);
    points.extend_from_slice(&mesh.points);
    points.extend(par::map(ne, |e| mul(add(mesh.points[edges.0[e].0 as usize], mesh.points[edges.0[e].1 as usize]), 0.5)));
    points.extend(par::map(nf, |f| mean(mesh.faces[f].iter().map(|p| mesh.points[*p as usize]))));
    let middles = par::map(nc, |c| {
        // The middle of its faces' middles, so that thin and lopsided cells keep it inside
        let middle = mean(mine(c).iter().map(|f| points[on_face as usize + *f as usize]));
        // Every piece of a face has to be seen from it. In a cell with a dent that takes a better place, if there is one
        let mut planes = vec![];
        for f in mine(c) {
            let v = &mesh.faces[*f as usize];
            let sign = if mesh.owner[*f as usize] as usize == c { 1.0 } else { -1.0 };
            let at = points[on_face as usize + *f as usize];
            for i in 0..v.len() {
                let (a, b) = (mesh.points[v[i] as usize], mesh.points[v[(i + 1) % v.len()] as usize]);
                planes.push((at, unit(mul(cross(sub(a, at), sub(b, at)), sign))));
            }
        }
        let seen = |p: V3| planes.iter().map(|(at, n)| dot(*n, sub(*at, p))).fold(f64::MAX, f64::min);
        let size = planes.iter().map(|(at, _)| dist(*at, middle)).fold(0.0, f64::max);
        if seen(middle) > 0.05 * size {
            return middle;
        }
        let (better, depth) = improve::inmost(&planes, middle);
        if depth > seen(middle) { better } else { middle }
    });
    points.extend(middles);

    // The part of a face at its i-th corner, turned as the face is
    let part = |f: usize, i: usize| -> Quad {
        let v = &mesh.faces[f];
        let n = v.len();
        [v[i], on_edge + edges.at(v[i], v[(i + 1) % n]), on_face + f as u32, on_edge + edges.at(v[(i + n - 1) % n], v[i])]
    };
    let inside = mesh.n_internal();
    // For each cell the faces its new cells own, sorted as OpenFOAM wants them, and what each came from
    let made: Vec<Result<Part>> = par::map(nc, |c| {
        let mut out: Vec<(u32, u32, Quad, u32)> = vec![];
        // Each edge of the cell with the face that runs along it and the one that runs back
        let mut beside: Vec<(u32, u32, u32, bool)> = vec![];
        for f in mine(c) {
            let f = *f as usize;
            let v = &mesh.faces[f];
            let outward = mesh.owner[f] as usize == c;
            for i in 0..v.len() {
                let (a, b) = (v[i], v[(i + 1) % v.len()]);
                beside.push((a.min(b), a.max(b), f as u32, (a < b) == outward));
            }
            if f < inside && outward {
                let other = mesh.neighbour[f] as usize;
                out.extend((0..v.len()).map(|i| (new_cell(c, v[i]), new_cell(other, v[i]), part(f, i), f as u32)));
            }
        }
        beside.sort_unstable();
        if beside.len() % 2 != 0 {
            return Err(format!("Cell {c} is not closed; run stokesmesh check"));
        }
        for pair in beside.chunks(2) {
            let ((a, b, f, along), (a2, b2, g, along2)) = (pair[0], pair[1]);
            if (a, b) != (a2, b2) || along == along2 {
                return Err(format!("Cell {c} is not closed; run stokesmesh check"));
            }
            // Seen from outside the first face turns with the edge from a to b, so this turns round it towards b
            let (with, against) = if along { (f, g) } else { (g, f) };
            let quad = [on_edge + edges.at(a, b), on_face + against, on_cell + c as u32, on_face + with];
            out.push((new_cell(c, a), new_cell(c, b), quad, u32::MAX));
        }
        // Round each corner where three edges meet, from edge to face to edge: beside the face that runs along an edge
        // the next one runs back
        let mut cubes = vec![[0; 8]; corners[c].len()];
        for (v, cube) in corners[c].iter().zip(&mut cubes) {
            // The other end, the face that leaves the corner along the edge, and the one that comes back
            let mut edge = [(0, 0, 0); 4];
            let mut n = 0;
            for pair in beside.chunks(2).filter(|p| p[0].0 == *v || p[0].1 == *v) {
                let (a, b, f, along) = pair[0];
                let (leaves, comes) = if along == (a == *v) { (f, pair[1].2) } else { (pair[1].2, f) };
                edge[n.min(3)] = (if a == *v { b } else { a }, leaves, comes);
                n += 1;
            }
            if n != 3 {
                continue;
            }
            let one = edge[0];
            let (two, three) = if edge[1].2 == one.1 { (edge[1], edge[2]) } else { (edge[2], edge[1]) };
            let (mid, face) = (|e: (u32, u32, u32)| on_edge + edges.at(*v, e.0), |f: u32| on_face + f);
            *cube = [*v, mid(two), face(one.1), mid(one), mid(three), face(two.1), on_cell + c as u32, face(three.1)];
        }
        out.sort_unstable_by_key(|o| (o.0, o.1));
        let from = out.iter().map(|o| o.3).collect();
        Ok((out.into_iter().map(|o| (o.0, o.1, o.2)).collect(), from, cubes))
    });

    let many = made.iter().map(|m| m.as_ref().map_or(0, |m| m.0.len())).sum::<usize>();
    let edge = mesh.faces.points.len() - mesh.faces.offset[inside];
    let mut new = Mesh { points, ..Default::default() };
    let total = many + edge;
    new.faces.points.reserve_exact(total * 4);
    new.owner.reserve_exact(total);
    new.neighbour.reserve_exact(many);
    let zoned = !mesh.face_zones.is_empty();
    let mut parts: Vec<Vec<u32>> = vec![vec![]; if zoned { nf } else { 0 }];
    let mut cubes = Vec::with_capacity(cell[nc] as usize);
    for m in made {
        let (faces, from, some) = m?;
        cubes.extend(some);
        for ((own, other, quad), f) in faces.into_iter().zip(from) {
            if zoned && f != u32::MAX {
                parts[f as usize].push(new.owner.len() as u32);
            }
            new.faces.points.extend_from_slice(&quad);
            new.owner.push(own);
            new.neighbour.push(other);
        }
    }
    for (at, p) in mesh.patches.iter().enumerate() {
        let (start, turned) = (new.owner.len(), second_side(&mesh.patches, at));
        for f in p.start..p.start + p.size {
            let n = mesh.faces[f].len();
            for i in 0..n {
                let i = if turned { (n - i) % n } else { i };
                if zoned {
                    parts[f].push(new.owner.len() as u32);
                }
                new.faces.points.extend_from_slice(&part(f, i));
                new.owner.push(new_cell(mesh.owner[f] as usize, mesh.faces[f][i]));
            }
        }
        new.patches.push(Patch { start, size: new.owner.len() - start, ..p.clone() });
    }
    new.faces.offset = (0..=new.owner.len()).map(|i| i * 4).collect();
    let cells_of = |c: &u32| cell[*c as usize]..cell[*c as usize + 1];
    new.cell_zones = mesh.cell_zones.iter().map(|(n, z)| (n.clone(), z.iter().flat_map(cells_of).collect())).collect();
    let faces_from =
        |z: &Vec<(u32, bool)>| z.iter().flat_map(|(f, flip)| parts[*f as usize].iter().map(move |g| (*g, *flip))).collect();
    new.face_zones = mesh.face_zones.iter().map(|(n, z)| (n.clone(), faces_from(z))).collect();
    // The boundary keeps its shape, and what is shared with another piece its place
    let mut held = vec![false; new.points.len()];
    new.faces.points[new.neighbour.len() * 4..].iter().for_each(|p| held[*p as usize] = true);
    // So do the corners of cells that are no cubes, whose shape is not looked at
    for (quad, cells) in new.faces.iter().zip(new.owner.iter().zip(new.neighbour.iter().map(Some).chain(std::iter::repeat(None)))) {
        if cubes[*cells.0 as usize] == [0; 8] || cells.1.is_some_and(|c| cubes[*c as usize] == [0; 8]) {
            quad.iter().for_each(|p| held[*p as usize] = true);
        }
    }
    let mut left = untangle(&mut new.points, &cubes, &held);
    if left.is_empty() || as_made {
        return Ok((new, left.len()));
    }
    left.extend((0..cubes.len() as u32).filter(|c| cubes[*c as usize] == [0; 8]));
    drop((cubes, held));
    // The cells round what is left, and round those that are no cubes, are looked at the way a mesh check does, and points move until their faces are right.
    // Those on a side that has a partner stay: the partner's do not move with them
    let (part, from) = part_near(&new, &left);
    let limits = improve::Limits { non_orthogonality: 75.0, skewness: 4.0, pyramid: 0.01, ..improve::Limits::NONE };
    let fixed = |p: &Patch| p.name == CUT || p.kind.starts_with("processor") || p.kind.starts_with("cyclic");
    let done = improve::improve(&part, limits, 40, fixed);
    from.iter().zip(&done.mesh.points).for_each(|(p, at)| new.points[*p as usize] = *at);
    Ok((new, done.bad_after))
}

/// What a boundary between two pieces adds up to, the same on both sides when its faces and their order are.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Seam {
    faces: usize,
    sum: V3,
    size: f64,
}

/// The seams of a piece: with whom, and by which of the patches between the same two.
fn seams(mesh: &Mesh) -> Vec<((i64, i64), bool, Seam)> {
    let number = |p: &Patch, k: &str| p.extra.iter().find(|e| e.0 == k).and_then(|e| e.1.parse::<i64>().ok());
    let mut out = vec![];
    for (at, p) in mesh.patches.iter().enumerate() {
        let (Some(a), Some(b)) = (number(p, "myProcNo"), number(p, "neighbProcNo")) else {
            continue;
        };
        if p.kind != "processor" {
            continue;
        }
        let turned = second_side(&mesh.patches, at);
        let (mut sum, mut size) = ([0.0; 3], 0.0);
        for i in 0..p.size {
            let f = &mesh.faces[p.start + i];
            // From the first corner on, the way the first side goes round
            for k in 0..f.len() {
                let q = mesh.points[f[if turned { (f.len() - k) % f.len() } else { k }] as usize];
                let w = 1.0 + ((i * 7 + k * 3) % 101) as f64;
                sum = add(sum, mul(q, w));
                size += w * norm(q);
            }
        }
        out.push(((a.min(b), a.max(b)), turned, Seam { faces: p.size, sum, size }));
    }
    out
}

pub struct Wish<'a> {
    pub times: usize,
    /// Check every piece as it is made, and that the pieces fit.
    pub check: Option<&'a Limits>,
    /// Make and check, but write nothing.
    pub dry: bool,
    /// Leave out the repairs where cells are not convex.
    pub as_made: bool,
    pub format: Format,
}

/// The pieces of a decomposed case, in order; none for a mesh in one piece.
pub fn pieces(case: &Path) -> Vec<PathBuf> {
    (0..).map(|i| case.join(format!("processor{i}"))).take_while(|p| p.is_dir()).collect()
}

/// Split a case's mesh, or each piece of it one after the other. Says what came out; the faults found are counted.
pub fn multiply(case: &Path, out: &Path, wish: &Wish, say: &mut dyn FnMut(String)) -> Result<usize> {
    let all = pieces(case);
    let one = all.is_empty();
    let all = if one { vec![case.to_path_buf()] } else { all };
    // As long as numbers can be: more cells than one piece may hold is the point of it
    let (mut cells, mut faces, mut faults, mut volume) = (0u64, 0u64, 0, 0.0);
    let mut open: BTreeMap<(i64, i64), Vec<(bool, Seam)>> = BTreeMap::new();
    for (i, piece) in all.iter().enumerate() {
        let mut mesh = Mesh::read(piece)?;
        let mut bad = 0;
        for _ in 0..wish.times {
            (mesh, bad) = split_and_mend(&mesh, wish.as_made)?;
        }
        let n = mesh.n_cells();
        cells += n as u64;
        faces += mesh.faces.len() as u64;
        let mut told = format!("{n} cells, {} faces, {} points", mesh.faces.len(), mesh.points.len());
        if bad > 0 {
            told += &if wish.as_made { format!(", {bad} of them flat or turned over in a corner") } else { format!(", {bad} faces not as good as wanted") };
        }
        if let Some(limits) = wish.check {
            let mut lines = vec![];
            for (pair, turned, seam) in seams(&mesh) {
                open.entry(pair).or_default().push((turned, seam));
            }
            // By itself a piece is a mesh whose cut sides are plain patches
            let kinds: Vec<String> = mesh.patches.iter().map(|p| p.kind.clone()).collect();
            mesh.patches.iter_mut().filter(|p| p.kind.starts_with("processor")).for_each(|p| p.kind = "patch".into());
            let bad = check::check(&mesh, limits, &mut |l| lines.push(l))?;
            mesh.patches.iter_mut().zip(kinds).for_each(|(p, k)| p.kind = k);
            volume += mesh.geometry().cell_volume.iter().sum::<f64>();
            faults += bad;
            told += if bad == 0 { ", sound" } else { ", with faults" };
            if bad > 0 {
                lines.iter().filter(|l| l.contains("***")).for_each(|l| told += &format!("\n    {}", l.trim()));
            }
        }
        say(if one { told } else { format!("piece {} of {}: {told}", i + 1, all.len()) });
        if !wish.dry {
            let to = if one { out.to_path_buf() } else { out.join(piece.file_name().unwrap()) };
            let dir = to.join("constant/polyMesh");
            mesh.write_as(&dir, wish.format)?;
            // They say which cell of the whole each one was, and no longer do
            for old in ["cellProcAddressing", "faceProcAddressing", "pointProcAddressing", "boundaryProcAddressing"] {
                let _ = std::fs::remove_file(dir.join(old));
            }
        }
    }
    if wish.check.is_some() && !one {
        let fits = |sides: &Vec<(bool, Seam)>| {
            let [(t, a), (u, b)] = sides[..] else {
                return false;
            };
            t != u && a.faces == b.faces && norm(sub(a.sum, b.sum)) <= 1e-9 * a.size.max(b.size)
        };
        let apart: Vec<_> = open.iter().filter(|(_, s)| !fits(s)).map(|(p, _)| format!("{} and {}", p.0, p.1)).collect();
        faults += apart.len();
        say(match apart.len() {
            0 => format!("All {} boundaries between pieces match, face by face", open.len()),
            n => format!("***{n} boundaries between pieces do not match: {}", apart[..n.min(5)].join(", ")),
        });
    }
    let sizes = if wish.check.is_some() { format!(", volume {volume:.9e}") } else { String::new() };
    say(format!("{cells} cells in all{sizes}"));
    if faces > i32::MAX as u64 {
        say(format!("{faces} faces are more than OpenFOAM counts with 32-bit labels: build it with WM_LABEL_SIZE=64, and write with --labels 64"));
    }
    Ok(faults)
}
