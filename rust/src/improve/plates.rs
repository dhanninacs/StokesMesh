//! Cells that lie side by side and were made one, taken apart again. Flat cells joined that way see their far ends from the
//! side, and nothing but two cells in place of one helps.

use super::*;

/// Halves that see a face from behind by more than this are no use. The rest is for the points to mend.
const LEAST: f64 = -0.2;

type Sheet = (Vec<u32>, V3, V3);

/// The lowest cosine between a face and the line to it from the middle. None if the cell has no volume.
fn sees(faces: &[&Sheet]) -> Option<f64> {
    let (m, v) = middle_of(faces.iter().map(|f| (f.1, f.2)), None);
    let least = faces.iter().map(|f| dot(unit(f.2), unit(sub(f.1, m)))).fold(1.0, f64::min);
    (v > 0.0).then_some(least)
}

/// The ring of edges round some faces of a cell, if it is one ring that meets no point twice.
fn ring(faces: &[&Sheet]) -> Option<Vec<u32>> {
    let edges = || faces.iter().flat_map(|f| (0..f.0.len()).map(|k| (f.0[k], f.0[(k + 1) % f.0.len()])));
    let all: HashSet<(u32, u32)> = edges().collect();
    let mut next: HashMap<u32, u32> = HashMap::new();
    for (a, b) in edges().filter(|(a, b)| !all.contains(&(*b, *a))) {
        if next.insert(a, b).is_some() {
            return None;
        }
    }
    let start = *next.keys().min()?;
    let (mut out, mut at) = (vec![start], *next.get(&start)?);
    while at != start && out.len() <= next.len() {
        out.push(at);
        at = *next.get(&at)?;
    }
    (out.len() == next.len() && out.len() > 2).then_some(out)
}

/// The best way to make two of a cell along edges it has: which faces go to the new one, and the face between, out of it.
fn halves(points: &[V3], faces: &[Sheet]) -> Option<(Vec<bool>, Vec<u32>, f64)> {
    let mut best: Option<(Vec<bool>, Vec<u32>, f64)> = None;
    let middle = mean(faces.iter().map(|f| f.1));
    // From one end to the other, along the line from the middle to each face
    for way in faces {
        let way = unit(sub(way.1, middle));
        let mut order: Vec<usize> = (0..faces.len()).collect();
        order.sort_by(|a, b| dot(faces[*a].1, way).total_cmp(&dot(faces[*b].1, way)));
        // A cell has four faces at least, one of them the new one
        for k in 3..faces.len() - 2 {
            let some = |which: &[usize]| which.iter().map(|i| &faces[*i]).collect::<Vec<&Sheet>>();
            let (mine, other) = (some(&order[..k]), some(&order[k..]));
            let Some(ring) = ring(&mine) else { continue };
            let between = reversed(&ring);
            let (c, a) = face_geometry(points, &between);
            let (here, there) = ((between.clone(), c, a), (ring, c, mul(a, -1.0)));
            let worst = sees(&[&mine[..], &[&here]].concat()).zip(sees(&[&other[..], &[&there]].concat())).map(|(a, b)| a.min(b));
            if let Some(worst) = worst.filter(|w| best.as_ref().map_or(LEAST, |b| b.2) < *w) {
                let mut is = vec![false; faces.len()];
                order[..k].iter().for_each(|i| is[*i] = true);
                best = Some((is, between, worst));
            }
        }
    }
    best
}

/// The mesh with those of these cells in two that are the better for it, and the numbers of all their halves. None if there
/// are none.
pub fn take_apart(mesh: &Mesh, which: &[u32]) -> Option<(Mesh, Vec<u32>)> {
    let cells = mesh.cells();
    let mut parts = Parts::default();
    // By face the cell on either side, where that is a new one
    let mut new: HashMap<(u32, bool), u32> = HashMap::new();
    let (mut count, mut made) = (mesh.n_cells() as u32, vec![]);
    for c in which {
        let cell = &cells[*c as usize];
        let faces: Vec<Sheet> = outward(mesh, cell)
            .into_iter()
            .map(|f| {
                let (c, a) = face_geometry(&mesh.points, &f);
                (f, c, a)
            })
            .collect();
        if faces.len() < 6 {
            continue;
        }
        if let Some((is, between, _)) = halves(&mesh.points, &faces) {
            new.extend(cell.iter().zip(&is).filter(|x| *x.1).map(|(f, _)| (*f, count)));
            parts.face(&between, count, *c);
            made.extend([*c, count]);
            count += 1;
        }
    }
    for (f, own) in mesh.owner.iter().enumerate() {
        let at = |c: u32, out: bool| new.get(&(f as u32, out)).copied().unwrap_or(c);
        let other = mesh.neighbour.get(f).map_or_else(|| PATCH | mesh.patch_of(f) as u32, |n| at(*n, false));
        parts.face(&mesh.faces[f], at(*own, true), other);
    }
    (!made.is_empty()).then(|| (parts.finish(mesh.points.clone(), count as usize, mesh.patches.clone()), made))
}

/// The two large faces of a cell that is no more than the gap between them, and closed along most of its rim: they share more
/// than half their corners.
fn lens(mesh: &Mesh, g: &Geometry, cell: &[(u32, bool)]) -> Option<[u32; 2]> {
    let size = |f: u32| norm(g.face_area[f as usize]);
    let mut faces: Vec<u32> = cell.iter().map(|x| x.0).collect();
    faces.sort_by(|a, b| size(*b).total_cmp(&size(*a)).then(a.cmp(b)));
    let [a, b] = [*faces.first()?, *faces.get(1)?];
    let rim: f64 = faces[2..].iter().map(|f| size(*f)).sum();
    let [f, h] = [a, b].map(|f| &mesh.faces[f as usize]);
    let shared = f.iter().filter(|p| h.contains(p)).count();
    (2 * shared > f.len().max(h.len()) && rim < 0.25 * (size(a) + size(b))).then_some([a, b])
}

/// Where layers run out, a cell can have height at one corner alone, and so have all those above it: slivers that see their
/// own faces from the side wherever their points go. Such a pile goes as a whole into the cell at its end, the larger if it
/// has two. The mesh without them, and how many there were.
pub fn sink(mesh: &Mesh) -> (Mesh, usize) {
    let (g, cells) = (mesh.geometry(), mesh.cells());
    let thin: Vec<Option<[u32; 2]>> = par::map(cells.len(), |c| lens(mesh, &g, &cells[c]));
    let mut with: Vec<Option<u32>> = vec![None; cells.len()];
    let mut seen = vec![false; cells.len()];
    let mut many = 0;
    for c in 0..cells.len() {
        if thin[c].is_none() || seen[c] {
            continue;
        }
        let (mut pile, mut ends, mut next) = (vec![], vec![], vec![c as u32]);
        seen[c] = true;
        while let Some(c) = next.pop() {
            pile.push(c);
            for f in thin[c as usize].unwrap() {
                let Some(n) = mesh.neighbour.get(f as usize) else { continue };
                let n = if *n == c { mesh.owner[f as usize] } else { *n };
                if thin[n as usize].is_none() {
                    ends.push(n);
                } else if !seen[n as usize] {
                    seen[n as usize] = true;
                    next.push(n);
                }
            }
        }
        if let Some(end) = ends.into_iter().max_by(|a, b| g.cell_volume[*a as usize].total_cmp(&g.cell_volume[*b as usize]).then(b.cmp(a))) {
            many += pile.len();
            pile.into_iter().for_each(|c| with[c as usize] = Some(end));
        }
    }
    if many == 0 { (mesh.clone(), 0) } else { (take_in(mesh, &with), many) }
}
