//! Taking out edges and cells that are far smaller than what is round them: the smallest cell sets the time step of a
//! transient run.

use super::*;
use crate::layered;

pub struct Taken {
    pub edges: usize,
    pub cells: usize,
}

/// Edges shorter than `share` of those round them become points, and cells narrower than that against their neighbours
/// go into one of them. What is left has no face over the limits that was not so before. The boundary stays as it is, and
/// unless `layers_too` so do layers. For meshes without named sets of cells or faces.
pub fn take_out(mesh: &Mesh, share: f64, limits: Limits, layers_too: bool) -> Result<(Mesh, Taken)> {
    let mut taken = Taken { edges: 0, cells: 0 };
    let mut mesh = mesh.clone();
    // What one round leaves next to a point it changed is for the following ones
    for _ in 0..8 {
        let (into, edges, cells) = to_points(&mesh, share, limits, layers_too);
        if into.is_empty() {
            break;
        }
        taken.edges += edges;
        taken.cells += cells;
        mesh = squeeze(&mesh, &into)?;
    }
    for _ in 0..8 {
        let with = small_cells(&mesh, share, limits, layers_too);
        let many = with.iter().flatten().count();
        if many == 0 {
            break;
        }
        taken.cells += many;
        mesh = take_in(&mesh, &with);
    }
    Ok((mesh, taken))
}

fn prepared<'a>(mesh: &'a Mesh, g: &Geometry, limits: Limits, layers_too: bool) -> (Work<'a>, Vec<bool>) {
    let mut w = Work::new(mesh, g, limits);
    w.cells = mesh.cells();
    w.around = Around::new(mesh, &w.cells);
    let kept = if layers_too { vec![false; w.cells.len()] } else { layered::in_layers(mesh, g, &w.cells) };
    (w, kept)
}

/// The size of a cell, and the cells next to it with the area to each.
fn beside(w: &Work, g: &Geometry, c: u32) -> (f64, BTreeMap<u32, f64>) {
    let mut out = BTreeMap::new();
    for (f, own) in &w.cells[c as usize] {
        if let Some(n) = w.mesh.neighbour.get(*f as usize) {
            let n = if *own { *n } else { w.mesh.owner[*f as usize] };
            *out.entry(n).or_insert(0.0) += norm(g.face_area[*f as usize]);
        }
    }
    (g.cell_volume[c as usize].abs().cbrt(), out)
}

/// Cells narrower than `share` of their neighbours: how narrow, which, and the neighbours.
fn narrow_cells(w: &Work, g: &Geometry, share: f64, kept: &[bool]) -> Vec<(f64, u32, BTreeMap<u32, f64>)> {
    let of = |c: usize| {
        let (size, near) = beside(w, g, c as u32);
        let usual = near.keys().map(|n| g.cell_volume[*n as usize].abs().cbrt()).sum::<f64>() / near.len().max(1) as f64;
        let part = size / usual.max(1e-300);
        (part < share && !kept[c]).then_some((part, c as u32, near))
    };
    let mut out: Vec<_> = par::map(w.cells.len(), of).into_iter().flatten().collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    out
}

/// Short edges and small cells that become a point. Points to take out, each with the point it goes to and where that is
/// then, and how many edges and cells that is.
fn to_points(mesh: &Mesh, share: f64, limits: Limits, layers_too: bool) -> (HashMap<u32, (u32, V3)>, usize, usize) {
    let g = mesh.geometry();
    let (w, kept) = prepared(mesh, &g, limits, layers_too);
    let n = mesh.points.len();
    let mut outer = vec![false; n];
    for f in mesh.n_internal()..mesh.faces.len() {
        mesh.faces[f].iter().for_each(|p| outer[*p as usize] = true);
    }
    let mut still = outer.clone();
    for (c, _) in kept.iter().enumerate().filter(|x| *x.1) {
        w.cells[c].iter().for_each(|(f, _)| mesh.faces[*f as usize].iter().for_each(|p| still[*p as usize] = true));
    }
    let mut edges: Vec<(u32, u32)> = vec![];
    for f in 0..mesh.faces.len() {
        let f = &mesh.faces[f];
        edges.extend((0..f.len()).map(|k| (f[k], f[(k + 1) % f.len()])).map(|(p, q)| (p.min(q), p.max(q))));
    }
    edges.sort_unstable();
    edges.dedup();
    let long = |(p, q): (u32, u32)| dist(mesh.points[p as usize], mesh.points[q as usize]);
    let mut at: Vec<(f64, u32)> = vec![(0.0, 0); n];
    for e in &edges {
        for p in [e.0, e.1] {
            at[p as usize] = (at[p as usize].0 + long(*e), at[p as usize].1 + 1);
        }
    }
    // The usual length at both ends, without the edge itself
    let mut short: Vec<(f64, (u32, u32))> = edges
        .into_iter()
        .filter_map(|e| {
            let (l, a, b) = (long(e), at[e.0 as usize], at[e.1 as usize]);
            let usual = (a.0 + b.0 - 2.0 * l) / f64::from(a.1 + b.1 - 2).max(1.0);
            (l < share * usual && !(still[e.0 as usize] && still[e.1 as usize])).then_some((l / usual, e))
        })
        .collect();
    short.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut busy = vec![false; w.cells.len()];
    // Cells that are thin along an edge are meant to be, as in layers: it has to be short for the cells at it too
    let odd = |p: u32, q: u32| {
        let (a, b) = (mesh.points[p as usize], mesh.points[q as usize]);
        let (way, long) = (unit(sub(b, a)), dist(a, b));
        w.around.of(p).iter().filter(|c| w.around.of(q).contains(c)).all(|c| {
            let along = w.cells[*c as usize].iter().flat_map(|(f, _)| &mesh.faces[*f as usize]).map(|x| dot(sub(mesh.points[*x as usize], a), way));
            let (low, high) = along.fold((0.0f64, 0.0f64), |s, x| (s.0.min(x), s.1.max(x)));
            long < share * (high - low)
        })
    };
    short.retain(|(_, (p, q))| odd(*p, *q));
    let (mut out, mut edges, mut cells) = (HashMap::new(), 0, 0);
    let whole = narrow_cells(&w, &g, share, &kept).into_iter().map(|(_, c, _)| {
        let mut points: Vec<u32> = w.cells[c as usize].iter().flat_map(|(f, _)| &mesh.faces[*f as usize]).copied().collect();
        points.sort_unstable();
        points.dedup();
        points
    });
    for (cell, group) in whole.map(|x| (true, x)).chain(short.into_iter().map(|x| (false, vec![x.1 .0, x.1 .1]))) {
        let mut fixed = group.iter().filter(|p| still[**p as usize]);
        let (stays, more) = (fixed.next().copied(), fixed.next().is_some());
        if more {
            continue;
        }
        let keep = stays.unwrap_or(group[0]);
        let place = |p: u32| mesh.points[p as usize];
        let to = stays.map_or_else(|| mean(group.iter().map(|p| place(*p))), place);
        let mut near: Vec<u32> = group.iter().flat_map(|p| w.around.of(*p)).copied().collect();
        near.sort_unstable();
        near.dedup();
        if near.iter().any(|c| busy[*c as usize]) || !fits(&w, &near, keep, &group, to) {
            continue;
        }
        // Nothing that this was weighed by may change in the same round
        for c in &near {
            for (f, _) in &w.cells[*c as usize] {
                busy[mesh.owner[*f as usize] as usize] = true;
                if let Some(o) = mesh.neighbour.get(*f as usize) {
                    busy[*o as usize] = true;
                }
            }
        }
        out.extend(group.into_iter().filter(|p| *p != keep).map(|p| (p, (keep, to))));
        (edges, cells) = (edges + usize::from(!cell), cells + usize::from(cell));
    }
    (out, edges, cells)
}

fn squeezed(f: &[u32], to: impl Fn(u32) -> u32) -> Vec<u32> {
    let mut new: Vec<u32> = f.iter().map(|p| to(*p)).collect();
    new.dedup();
    if new.len() > 1 && new.first() == new.last() {
        new.pop();
    }
    new
}

/// What is left of a cell: its faces, `None` when it is squeezed flat, or an error when it is neither.
fn left_of(faces: impl Iterator<Item = Vec<u32>>, to: impl Fn(u32) -> u32) -> std::result::Result<Option<Vec<Vec<u32>>>, ()> {
    let faces: Vec<Vec<u32>> = faces.map(|f| squeezed(&f, &to)).filter(|f| f.len() > 2).collect();
    // A face that meets itself in a point is none
    if faces.iter().any(|f| key(f).windows(2).any(|w| w[0] == w[1])) {
        return Err(());
    }
    let keys: HashSet<Vec<u32>> = faces.iter().map(|f| key(f)).collect();
    match (faces.len(), keys.len()) {
        (2, 1) | (0, 0) => Ok(None),
        (n, k) if n == k && n > 3 => Ok(Some(faces)),
        _ => Err(()),
    }
}

/// Whether the cells round an edge or a cell are sound when it is a point, and no worse: by the limits, by the largest
/// angle and skewness here, and by the smallest cell.
fn fits(w: &Work, near: &[u32], keep: u32, group: &[u32], to: V3) -> bool {
    let mesh = w.mesh;
    let name = |p: u32| if group.contains(&p) { keep } else { p };
    let at = |p: u32| if p == keep { to } else { mesh.points[p as usize] };
    let mut left: Vec<(Vec<Vec<u32>>, V3, f64)> = vec![];
    let mut before: BTreeSet<u32> = BTreeSet::new();
    for c in near {
        let cell = &w.cells[*c as usize];
        before.extend(cell.iter().map(|x| x.0));
        match left_of(outward(mesh, cell).into_iter(), name) {
            Err(()) => return false,
            // A flat one on the boundary would leave a hole in it
            Ok(None) if cell.iter().any(|(f, _)| *f as usize >= mesh.n_internal()) => return false,
            Ok(None) => {}
            Ok(Some(faces)) => {
                let shapes: Vec<(V3, V3)> = faces.iter().map(|f| shape_of(f.iter().map(|p| at(*p)))).collect();
                let (m, v) = middle_of(shapes.into_iter(), None);
                left.push((faces, m, v));
            }
        }
    }
    let mut sides: HashMap<Vec<u32>, Vec<usize>> = HashMap::new();
    for (i, (faces, _, _)) in left.iter().enumerate() {
        faces.iter().for_each(|f| sides.entry(key(f)).or_default().push(i));
    }
    // Faces to cells that stay as they are
    let mut beyond: HashMap<Vec<u32>, (V3, f64)> = HashMap::new();
    for f in &before {
        let f = *f as usize;
        for c in [Some(mesh.owner[f]), mesh.neighbour.get(f).copied()].into_iter().flatten() {
            if near.binary_search(&c).is_err() {
                beyond.insert(key(&mesh.faces[f]), (w.centre[c as usize], w.volume[c as usize]));
            }
        }
    }
    let list: Vec<u32> = before.into_iter().collect();
    let (folds, was) = w.cost(&list);
    let side = |c: u32| (w.centre[c as usize], w.volume[c as usize]);
    let worst = |a: [f64; 2], b: [f64; 2]| [a[0].max(b[0]), a[1].max(b[1])];
    // What is well inside the limits may become a little worse
    let most = list.iter().fold([0.7 * w.limits.non_orthogonality, 0.7 * w.limits.skewness], |s, f| {
        let points = &mesh.faces[*f as usize];
        let other = mesh.neighbour.get(*f as usize).map(|c| side(*c));
        let corners = || points.iter().map(|p| mesh.points[*p as usize]);
        worst(s, whole::angle_and_skewness(face_geometry(&mesh.points, points), side(mesh.owner[*f as usize]), other, corners))
    });
    let mut now = [0.0; 2];
    let least = near.iter().map(|c| w.volume[*c as usize]).fold(f64::MAX, f64::min);
    if left.iter().any(|x| x.2 < 0.999 * least) {
        return false;
    }
    let (mut folded, mut sum) = (0, 0.0);
    for (i, (faces, m, v)) in left.iter().enumerate() {
        for f in faces {
            let shape = shape_of(f.iter().map(|p| at(*p)));
            folded += usize::from(dot(shape.1, sub(shape.0, *m)) <= 0.0) + usize::from(*v <= 0.0);
            let both = &sides[&key(f)];
            if both.len() > 2 || both[0] < i {
                folded += 1000 * usize::from(both.len() > 2);
                continue;
            }
            let other = both.get(1).map(|j| (left[*j].1, left[*j].2)).or_else(|| beyond.get(&key(f)).copied());
            let corners = || f.iter().map(|p| at(*p));
            sum += fault(&w.limits, shape, (*m, *v), other, corners);
            now = worst(now, whole::angle_and_skewness(shape, (*m, *v), other, corners));
        }
    }
    folded <= folds && sum <= was + 1e-12 && now[0] <= most[0] + 1e-9 && now[1] <= most[1] + 1e-9
}

fn squeeze(mesh: &Mesh, into: &HashMap<u32, (u32, V3)>) -> Result<Mesh> {
    let mut b = Builder::from(mesh);
    for (keep, to) in into.values() {
        b.points[*keep as usize] = *to;
    }
    let name = |p: u32| into.get(&p).map_or(p, |x| x.0);
    for f in mesh.n_internal()..mesh.faces.len() {
        b.boundary(&squeezed(&mesh.faces[f], name), mesh.patch_of(f));
    }
    for cell in &mesh.cells() {
        match left_of(outward(mesh, cell).into_iter(), name) {
            Ok(Some(faces)) => b.cells.push(faces),
            Ok(None) => {}
            Err(()) => return Err("A cell would be folded onto itself".into()),
        }
    }
    b.finish()
}

/// For each small cell a neighbour it can go into.
fn small_cells(mesh: &Mesh, share: f64, limits: Limits, layers_too: bool) -> Vec<Option<u32>> {
    let g = mesh.geometry();
    let (mut w, kept) = prepared(mesh, &g, limits, layers_too);
    let mut with: Vec<Option<u32>> = vec![None; w.cells.len()];
    let small = narrow_cells(&w, &g, share, &kept);
    let mut busy = vec![false; w.cells.len()];
    for (_, c, near) in small {
        if busy[c as usize] {
            continue;
        }
        // The one with the most area between them first
        let mut near: Vec<(u32, f64)> = near.into_iter().filter(|(n, _)| !kept[*n as usize]).collect();
        near.sort_by(|a, b| b.1.total_cmp(&a.1));
        let good = near.into_iter().map(|x| x.0).filter(|n| !busy[*n as usize]).find(|n| {
            let (before, after, _) = w.together(c, *n);
            after.0 <= before.0 && after.1 <= before.1 + 1e-12
        });
        if let Some(n) = good {
            with[c as usize] = Some(n);
            for x in [c, n] {
                for (f, _) in &w.cells[x as usize] {
                    busy[mesh.owner[*f as usize] as usize] = true;
                    if let Some(o) = mesh.neighbour.get(*f as usize) {
                        busy[*o as usize] = true;
                    }
                }
            }
        }
    }
    with
}
