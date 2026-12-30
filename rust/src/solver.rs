//! What a flow solver's own mesh check looks at and checkMesh does not. After the one of Fluent: volumes and face
//! directions by the centres a solver uses, faces that wind up and down, faces that are there twice, room at the walls,
//! and the quality it reports, each with the place where it is worst.

use crate::fill::par;
use crate::mesh::*;
use crate::vec3::*;
use std::fmt::Write as _;

/// Net area of a face over that of its surface. Flat is one, and good polyhedral meshes have none under the second. Solvers
/// take a few of them, if the cells on both sides are sound: so they are counted, and those with a side turned over fail.
pub const WOUND: f64 = 0.25;
pub const BENT: f64 = 0.5;
/// Under this orthogonal quality a solver treats a cell as a bad one.
const POOR: f64 = 0.01;

struct Face {
    centre: V3,
    area: V3,
    flat: f64,
}

/// The middle by the areas of the triangles whichever way they look: a solver's, which on a bent face is not checkMesh's.
fn face(mesh: &Mesh, i: usize) -> Face {
    let at = |p: &u32| mesh.points[*p as usize];
    let f = &mesh.faces[i];
    let hub = mean(f.iter().map(at));
    let (mut sum, mut whole, mut centre) = ([0.0; 3], 0.0, [0.0; 3]);
    for k in 0..f.len() {
        let (a, b) = (at(&f[k]), at(&f[(k + 1) % f.len()]));
        let part = mul(cross(sub(b, a), sub(hub, a)), 0.5);
        let size = norm(part);
        sum = add(sum, part);
        whole += size;
        centre = add(centre, mul(add(add(a, b), hub), size / 3.0));
    }
    let centre = if whole > 0.0 { mul(centre, 1.0 / whole) } else { hub };
    // One without any area is counted by checkMesh's own tests
    Face { centre, area: sum, flat: if whole > 0.0 { norm(sum) / whole } else { 1.0 } }
}

/// The worst of something, where, and how many are past the limit.
#[derive(Clone, Copy)]
struct Worst {
    value: f64,
    index: usize,
    past: usize,
}

/// The lowest of values, with how many are under `limit`.
fn lowest(values: &[f64], limit: f64) -> Worst {
    let start = Worst { value: f64::MAX, index: 0, past: 0 };
    par::ranges(values.len(), 4096, |r| {
        r.fold(start, |w, i| {
            let v = values[i];
            let past = w.past + usize::from(v < limit);
            if v < w.value { Worst { value: v, index: i, past } } else { Worst { past, ..w } }
        })
    })
    .into_iter()
    .fold(start, |a, b| Worst { past: a.past + b.past, ..if b.value < a.value { b } else { a } })
}

/// Faces inside the mesh with the same corners as another: two cells joined twice over the same place.
fn twice(mesh: &Mesh) -> usize {
    let mut keys: Vec<([u32; 3], u32)> = par::map(mesh.faces.len(), |i| {
        let mut f = mesh.faces[i].to_vec();
        f.sort_unstable();
        ([f.first().copied().unwrap_or(0), f.get(1).copied().unwrap_or(0), f.last().copied().unwrap_or(0)], i as u32)
    });
    par::sort(&mut keys);
    let sorted = |i: u32| {
        let mut f = mesh.faces[i as usize].to_vec();
        f.sort_unstable();
        f
    };
    // On the boundary two such are a thin wall, which is as it should be
    let same = |g: &[([u32; 3], u32)]| {
        (1..g.len()).filter(|k| g[..*k].iter().any(|h| (h.1.min(g[*k].1) as usize) < mesh.n_internal() && sorted(h.1) == sorted(g[*k].1))).count()
    };
    keys.chunk_by(|a, b| a.0 == b.0).filter(|g| g.len() > 1).map(same).sum()
}

/// How far the corners of a face are from those of an even one: nothing where all are the same, one where one of them is
/// flat or closed.
fn skewed(mesh: &Mesh, i: usize) -> f64 {
    let f = &mesh.faces[i];
    let n = f.len();
    let even = 180.0 * (n as f64 - 2.0) / n as f64;
    let at = |k: usize| mesh.points[f[k % n] as usize];
    let corner = |k: usize| {
        let (a, b) = (sub(at(k + 1), at(k)), sub(at(k + n - 1), at(k)));
        (dot(a, b) / (norm(a) * norm(b)).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees()
    };
    (0..n).map(corner).map(|c| ((c - even) / (180.0 - even)).max((even - c) / even)).fold(0.0, f64::max)
}

/// Is it a mesh of polyhedra, with whatever other cells among them?
pub fn polyhedral(mesh: &Mesh) -> bool {
    (0..mesh.faces.len()).any(|f| mesh.faces[f].len() > 4)
}

/// Is it a tetrahedron, a pyramid or a prism, by its faces? Solvers rate those by their corners too, but not where they
/// are among polyhedra.
fn simple(mesh: &Mesh, cell: &[(u32, bool)]) -> bool {
    let of = |n: usize| cell.iter().filter(|f| mesh.faces[f.0 as usize].len() == n).count();
    matches!((cell.len(), of(3), of(4)), (4, 4, 0) | (5, 4, 1) | (5, 2, 3))
}

/// All that is measured, once.
struct Measured {
    faces: Vec<Face>,
    middle: Vec<(V3, f64)>,
    /// By face the cosine to its two cells' middles.
    sides: Vec<[f64; 2]>,
    /// By cell the quality, minus the aspect ratio, and the smallest ratio of volumes with a neighbour.
    of_cells: Vec<[f64; 3]>,
}

fn measured(mesh: &Mesh) -> Measured {
    let (nf, inner) = (mesh.faces.len(), mesh.n_internal());
    let faces = par::map(nf, |i| face(mesh, i));
    let cells = mesh.cells();
    // Middle and volume as checkMesh has them, but from these faces' centres
    let middle: Vec<(V3, f64)> = par::map(cells.len(), |c| {
        let list = &cells[c];
        let rough = mean(list.iter().map(|f| faces[f.0 as usize].centre));
        let (mut v, mut m) = (0.0, [0.0; 3]);
        for (f, out) in list {
            let f = &faces[*f as usize];
            let p = dot(f.area, sub(f.centre, rough)) / if *out { 3.0 } else { -3.0 };
            v += p;
            m = add(m, mul(add(mul(f.centre, 0.75), mul(rough, 0.25)), p));
        }
        (if v.abs() > 1e-300 { mul(m, 1.0 / v) } else { rough }, v)
    });
    let cosine = |a: V3, b: V3| dot(a, b) / (norm(a) * norm(b)).max(1e-300);
    // By face: how it lies to its cells' middles, and to the line between them
    let sides: Vec<[f64; 2]> = par::map(nf, |i| {
        let f = &faces[i];
        let own = middle[mesh.owner[i] as usize].0;
        let mut out = [cosine(f.area, sub(f.centre, own)), f64::MAX];
        if let Some(n) = mesh.neighbour.get(i) {
            out[1] = cosine(f.area, sub(middle[*n as usize].0, f.centre));
        }
        out
    });
    let across = |i: usize| {
        mesh.neighbour.get(i).map_or(1.0, |n| cosine(faces[i].area, sub(middle[*n as usize].0, middle[mesh.owner[i] as usize].0)))
    };
    let among = polyhedral(mesh);
    let of_cells: Vec<[f64; 3]> = par::map(cells.len(), |c| {
        let (at, v) = middle[c];
        let (mut quality, mut grows, mut near, mut far) = (1.0f64, 1.0f64, f64::MAX, 0.0f64);
        for (f, out) in &cells[c] {
            let i = *f as usize;
            quality = quality.min(sides[i][usize::from(!*out)]).min(across(i));
            let deep = dot(unit(faces[i].area), sub(faces[i].centre, at)).abs();
            (near, far) = (near.min(deep), far.max(deep));
            for p in &mesh.faces[i] {
                let d = dist(mesh.points[*p as usize], at);
                (near, far) = (near.min(d), far.max(d));
            }
            if i < inner {
                let o = if *out { mesh.neighbour[i] } else { mesh.owner[i] };
                let w = middle[o as usize].1;
                grows = grows.min(v.min(w) / v.max(w).max(1e-300));
            }
        }
        if !among && simple(mesh, &cells[c]) {
            quality = cells[c].iter().map(|f| 1.0 - skewed(mesh, f.0 as usize)).fold(quality, f64::min);
        }
        [quality, -far / near.max(1e-300), grows]
    });
    Measured { faces, middle, sides, of_cells }
}

/// The cells with an orthogonal quality under `least` by a solver's centres, or without a volume.
pub fn poor(mesh: &Mesh, least: f64) -> Vec<u32> {
    let m = measured(mesh);
    (0..m.middle.len()).filter(|c| m.of_cells[*c][0] < least || m.middle[*c].1 <= 0.0).map(|c| c as u32).collect()
}

/// Say it a line at a time. Gives how many of the checks failed.
pub fn judge(mesh: &Mesh, say: &mut dyn FnMut(String)) -> usize {
    let nf = mesh.faces.len();
    let Measured { faces, middle, sides, of_cells } = measured(mesh);
    let part = |k: usize| par::map(of_cells.len(), |c| of_cells[c][k]);
    let zone = |c: usize| mesh.cell_zones.iter().find(|z| z.1.contains(&(c as u32))).map_or(String::new(), |z| format!(" in {}", z.0));
    let place = |p: V3| format!("({:.6} {:.6} {:.6})", p[0], p[1], p[2]);
    let cell_at = |c: usize| format!("cell {c}{} at {}", zone(c), place(middle[c].0));
    let face_at = |f: usize| format!("face {f} at {}, of {}", place(faces[f].centre), cell_at(mesh.owner[f] as usize));

    say("\nChecking what flow solvers ask for...".into());
    let mut failed = 0;
    let mut test = |fine: bool, good: String, bad: String, say: &mut dyn FnMut(String)| {
        failed += usize::from(!fine);
        say(if fine { format!("    {good}") } else { format!(" ***{bad}") });
    };
    let volume = lowest(&part_of(&middle), 1e-300);
    test(
        volume.past == 0,
        "Volumes from the solver's centres OK.".into(),
        format!("{} cells without a volume from the solver's centres, the worst {}", volume.past, cell_at(volume.index)),
        say,
    );
    let turned = lowest(&par::map(nf, |i| sides[i][0].min(sides[i][1])), 1e-12);
    let mut bad = format!("{} left-handed faces, the worst {}", turned.past, face_at(turned.index));
    if turned.past > 0 {
        for p in &mesh.patches {
            let n = (p.start..p.start + p.size).filter(|i| sides[*i][0] < 1e-12).count();
            if n > 0 {
                let _ = write!(bad, "; {n} on {}", p.name);
            }
        }
    }
    test(turned.past == 0, "Face handedness OK.".into(), bad, say);
    let flat = lowest(&par::map(nf, |i| faces[i].flat), BENT);
    if flat.past == 0 {
        say(format!("    Face flatness {:.3} at the least OK.", flat.value));
    } else {
        let wound = faces.iter().filter(|f| f.flat < WOUND).count();
        say(format!("   *Number of faces that wind up and down (flatness under {BENT}): {}, {wound} of them under {WOUND}; the worst {:.3}, {}", flat.past, flat.value, face_at(flat.index)));
    }
    let same = twice(mesh);
    test(same == 0, "No face twice OK.".into(), format!("{same} faces with the same corners as another"), say);
    let walls: Vec<usize> = mesh.patches.iter().filter(|p| p.kind == "wall").flat_map(|p| p.start..p.start + p.size).collect();
    if !walls.is_empty() {
        let room = |k: usize| dot(unit(faces[walls[k]].area), sub(faces[walls[k]].centre, middle[mesh.owner[walls[k]] as usize].0));
        let near = lowest(&par::map(walls.len(), room), 1e-300);
        test(
            near.past == 0,
            format!("Wall distance {:.4e} at the least OK.", near.value),
            format!("{} cells have no room at their wall, the worst {}", near.past, face_at(walls[near.index])),
            say,
        );
    }
    let quality = lowest(&part(0), POOR);
    say(format!("    Minimum orthogonal quality = {:.5e}, {}", quality.value, cell_at(quality.index)));
    say(format!("    Maximum cell squish index = {:.5e}", 1.0 - quality.value));
    let long = lowest(&part(1), 0.0);
    say(format!("    Maximum aspect ratio = {:.5e}, {}", -long.value, cell_at(long.index)));
    let grows = lowest(&part(2), 0.0);
    say(format!("    Smallest volume over that of a neighbour = {:.5e}, {}", grows.value, cell_at(grows.index)));
    if quality.past > 0 {
        say(format!("   *Number of cells with an orthogonal quality under {POOR}: {}.", quality.past));
    }
    failed
}

fn part_of(middle: &[(V3, f64)]) -> Vec<f64> {
    par::map(middle.len(), |c| middle[c].1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::block;

    fn said(mesh: &Mesh) -> (usize, String) {
        let mut text = String::new();
        let failed = judge(mesh, &mut |line| text += &(line + "\n"));
        (failed, text)
    }

    #[test]
    fn a_box_is_what_a_solver_wants() {
        let m = block(4);
        let (failed, text) = said(&m);
        assert_eq!(failed, 0, "{text}");
        for line in ["Face handedness OK.", "Face flatness 1.000 at the least OK.", "Minimum orthogonal quality = 1.0", "Maximum cell squish index = 0.0"] {
            assert!(text.contains(line), "{line} is missing in\n{text}");
        }
        assert!(poor(&m, 0.5).is_empty());
    }

    #[test]
    fn a_face_that_winds_is_found() {
        // Two corners of one inner face up, the two between them down
        let mut m = block(3);
        let f = m.faces[0].to_vec();
        let n = unit(face(&m, 0).area);
        for (k, p) in f.iter().enumerate() {
            let by = if k % 2 == 0 { 1.4 } else { -1.4 };
            m.points[*p as usize] = add(m.points[*p as usize], mul(n, by));
        }
        assert!(face(&m, 0).flat < WOUND);
        let (failed, text) = said(&m);
        assert!(text.contains("wind up and down"), "{failed} {text}");
    }

    #[test]
    fn a_cell_inside_out_is_found_with_its_place() {
        let mut m = block(3);
        m.points[0] = [0.9; 3];
        let (failed, text) = said(&m);
        assert!(failed >= 1 && text.contains("left-handed faces, the worst face"), "{text}");
        assert!(poor(&m, 0.1).contains(&0));
    }

    #[test]
    fn a_face_that_is_there_twice_is_found() {
        let mut m = block(3);
        assert_eq!(twice(&m), 0);
        let first = m.faces[0].to_vec();
        let mut faces = Faces::new();
        (0..m.faces.len()).for_each(|i| faces.push(if i == 1 { &first } else { &m.faces[i] }));
        m.faces = faces;
        assert_eq!(twice(&m), 1);
    }
}
