//! Meshes small enough to work out by hand.

use crate::build::*;
use crate::mesh::*;
use crate::vec3::*;
use crate::surface::{self, Surface, Tree};
use crate::fill::{self, layers};
use crate::{rounds, blocks, convert, couple, cut, edit, export, fit, improve, multiply, place, quads, quality, periodic, remesh, share, skin as folded, solver, sweep, tidy, wrap};

/// A unit box of n x n x n cells with patches x0, x1 and sides.
pub fn block(n: usize) -> Mesh {
    let id = |i: usize, j: usize, k: usize| ((i * (n + 1) + j) * (n + 1) + k) as u32;
    let mut b = Builder::default();
    let h = 1.0 / n as f64;
    for i in 0..=n {
        for j in 0..=n {
            for k in 0..=n {
                b.points.push([i as f64 * h, j as f64 * h, k as f64 * h]);
            }
        }
    }
    for name in ["x0", "x1", "sides"] {
        b.patches.push(Patch { name: name.into(), kind: "patch".into(), extra: vec![], start: 0, size: 0 });
    }
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let c = |a: usize, b: usize, c: usize| id(i + a, j + b, k + c);
                let faces = vec![
                    vec![c(0, 0, 0), c(0, 0, 1), c(0, 1, 1), c(0, 1, 0)],
                    vec![c(1, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 1)],
                    vec![c(0, 0, 0), c(1, 0, 0), c(1, 0, 1), c(0, 0, 1)],
                    vec![c(0, 1, 0), c(0, 1, 1), c(1, 1, 1), c(1, 1, 0)],
                    vec![c(0, 0, 0), c(0, 1, 0), c(1, 1, 0), c(1, 0, 0)],
                    vec![c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1)],
                ];
                let edge = [i == 0, i == n - 1, j == 0, j == n - 1, k == 0, k == n - 1];
                for (f, on) in edge.iter().enumerate() {
                    if *on {
                        b.boundary(&faces[f], f.min(2));
                    }
                }
                b.cells.push(faces);
            }
        }
    }
    b.finish().unwrap()
}

fn sound(m: &Mesh, volume: f64) {
    let g = m.geometry();
    assert!(g.cell_volume.iter().all(|v| *v > 0.0), "a cell is inside out");
    assert!((g.cell_volume.iter().sum::<f64>() - volume).abs() < 1e-9 * volume.abs().max(1.0), "volume");
    for (c, cell) in m.cells().iter().enumerate() {
        let open = cell.iter().fold([0.0; 3], |s, (f, out)| add(s, mul(g.face_area[*f as usize], if *out { 1.0 } else { -1.0 })));
        assert!(norm(open) < 1e-12, "cell {c} is open");
    }
    for (o, n) in m.owner.iter().zip(&m.neighbour) {
        assert!(o < n);
    }
    assert_eq!(m.patches.iter().map(|p| p.size).sum::<usize>() + m.n_internal(), m.faces.len());
}

#[test]
fn a_block_is_what_it_should_be() {
    let m = block(3);
    sound(&m, 1.0);
    assert_eq!((m.n_cells(), m.n_internal(), m.patches[2].size), (27, 54, 36));
}

#[test]
fn files_come_back_the_same() {
    let dir = std::env::temp_dir().join(format!("stokesmesh-test-{}", std::process::id()));
    let mut m = block(2);
    m.cell_zones.insert("low".into(), vec![0, 1, 2]);
    m.face_zones.insert("cut".into(), vec![(1, false), (3, true)]);
    m.write(&dir).unwrap();
    let back = Mesh::read(&dir).unwrap();
    for format in [Format::Binary, Format::Wide] {
        m.write_as(&dir.join("constant/polyMesh"), format).unwrap();
        let back = Mesh::read(&dir).unwrap();
        assert_eq!((&back.points, &back.faces.points, &back.faces.offset), (&m.points, &m.faces.points, &m.faces.offset));
        assert_eq!((&back.owner, &back.neighbour, &back.patches), (&m.owner, &m.neighbour, &m.patches));
        assert_eq!((&back.cell_zones, &back.face_zones), (&m.cell_zones, &m.face_zones));
    }
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!((back.points, back.faces.points, back.owner, back.neighbour), (m.points, m.faces.points, m.owner, m.neighbour));
    assert_eq!((back.patches, back.cell_zones, back.face_zones), (m.patches, m.cell_zones, m.face_zones));
}

#[test]
fn cutting_keeps_the_volume() {
    let m = block(4);
    let walls = [m.patch("sides").unwrap()];
    for (new, want) in [
        (convert::cut_cells(&m, &vec![true; 64], true).unwrap(), "tetrahedron"),
        (convert::all_hex(&m).unwrap(), "hexahedron"),
    ] {
        sound(&new, 1.0);
        assert!(convert::count_shapes(&new).iter().all(|(s, n)| *s == want || *n == 0));
    }
    let core = convert::hex_core(&m, &walls, 1, 0).unwrap();
    sound(&core, 1.0);
    let shapes = convert::count_shapes(&core);
    // Two by two columns of four cells do not touch the sides
    assert_eq!(shapes[0], ("hexahedron", 16));
    assert!(shapes[3].1 > 400 && shapes[4].1 == 0, "{shapes:?}");
    let hexes = convert::all_hex(&convert::cut_cells(&m, &vec![true; 64], true).unwrap()).unwrap();
    sound(&hexes, 1.0);
    assert_eq!(convert::count_shapes(&hexes)[0].1, hexes.n_cells());
}

#[test]
fn copies_are_joined() {
    let m = block(3);
    let copies: Vec<Mesh> = (0..3)
        .map(|i| {
            let mut c = m.clone();
            edit::map_points(&mut c, |p| add(p, [i as f64, 0.0, 0.0]));
            c
        })
        .collect();
    let (row, joined) = edit::join(&copies, 1e-7).unwrap();
    sound(&row, 3.0);
    assert_eq!((row.n_cells(), joined, row.patches.len()), (81, 18, 3));
    let mut other = m.clone();
    edit::mirror(&mut other, [0.0; 3], [1.0, 0.0, 0.0]);
    sound(&other, 1.0);
    let (both, joined) = edit::join(&[m, other], 1e-7).unwrap();
    sound(&both, 2.0);
    assert_eq!((joined, both.patches[0].size), (9, 0));
}

#[test]
fn extruding_adds_layers() {
    let m = block(3);
    let at = edit::grading(4, 2.0, 1.5);
    assert!((at[0] - 0.1).abs() < 1e-12 && (at[3] - 1.5).abs() < 1e-12);
    let new = edit::extrude(&m, 1, &at, None).unwrap();
    sound(&new, 2.5);
    assert_eq!((new.n_cells(), new.patches[1].size, new.patches[2].size), (27 + 36, 9, 36 + 48));
    let slanted = edit::extrude(&m, 1, &[1.0], Some([1.0, 1.0, 0.0])).unwrap();
    sound(&slanted, 1.0 + 0.5f64.sqrt());
}

#[test]
fn patches_are_divided_and_joined() {
    let m = block(3);
    let split = edit::split_by_angle(&m, 2, 30.0);
    sound(&split, 1.0);
    assert_eq!(split.patches.iter().map(|p| p.size).collect::<Vec<_>>(), [9; 6]);
    let one = edit::merge_patches(&split, &["sides", "sides_2", "sides_3", "sides_4"], "walls").unwrap();
    assert_eq!(one.patches.iter().map(|p| (p.name.as_str(), p.size)).collect::<Vec<_>>(), [("x0", 9), ("x1", 9), ("walls", 36)]);
}

#[test]
fn a_wall_inside_has_two_sides() {
    let m = block(4);
    let face = |i: usize| face_geometry(&m.points, &m.faces[i]).0;
    // Half of the middle plane, so that the wall ends inside the mesh
    let zone: Vec<(u32, bool)> = (0..m.n_internal())
        .filter(|i| (face(*i)[0] - 0.5).abs() < 1e-9 && face(*i)[1] < 0.5)
        .map(|i| (i as u32, false))
        .collect();
    assert_eq!(zone.len(), 8);
    for apart in [false, true] {
        let new = edit::open_faces(&m, &zone, ("front", "back"), "wall", apart).unwrap();
        sound(&new, 1.0);
        assert_eq!((new.patches[3].size, new.patches[4].size, new.n_internal()), (8, 8, m.n_internal() - 8));
        // Five points across and three up, of which the row where the wall ends stays shared
        assert_eq!(new.points.len(), m.points.len() + if apart { 10 } else { 0 });
        let side = |p: usize| face_geometry(&new.points, &new.faces[new.patches[p].start]).1[0];
        assert!(side(3) > 0.0 && side(4) < 0.0);
    }
}

#[test]
fn a_cube_scores_full_marks() {
    let m = block(3);
    let q = quality::measure(&m);
    let get = |name: &str| q.iter().find(|x| x.name == name).unwrap().worst(1)[0].1;
    for (name, want) in [
        ("non-orthogonality", 0.0),
        ("skewness", 0.0),
        ("orthogonal quality", 1.0),
        ("aspect ratio", 1.0),
        ("determinant", 1.0),
        ("interpolation weight", 0.5),
        ("smallest face corner", 90.0),
        ("largest corner between faces", 90.0),
        ("volume", 1.0 / 27.0),
        ("smallest pyramid", 1.0 / 6.0),
    ] {
        assert!((get(name) - want).abs() < 1e-6, "{name}: {} instead of {want}", get(name));
    }
}

#[test]
fn cells_are_written_with_their_corners_in_order() {
    let m = block(1);
    let (kind, p) = export::corners(&outward(&m, &m.cells()[0])).unwrap();
    assert_eq!((kind, p.len()), (12, 8));
    let at = |i: usize| m.points[p[i] as usize];
    // The first four turn about the way to the other four
    let up = sub(at(4), at(0));
    assert!(dot(cross(sub(at(1), at(0)), sub(at(3), at(0))), up) > 0.0);
    for i in 0..4 {
        assert_eq!(sub(at(i + 4), at(i)), up);
    }
}

/// A block whose inner points are each moved a little, the same way every time.
fn shaken(n: usize, by: f64) -> Mesh {
    let mut m = block(n);
    for (i, p) in m.points.iter_mut().enumerate() {
        if p.iter().all(|x| *x > 1e-9 && *x < 1.0 - 1e-9) {
            let push = |k: usize| ((i * (7 + 6 * k) + k) as f64 * 0.618).fract() - 0.5;
            *p = add(*p, [by * push(0), by * push(1), by * push(2)]);
        }
    }
    m
}

fn average(m: &Mesh, name: &str) -> f64 {
    let v = quality::measure(m).into_iter().find(|x| x.name == name).unwrap().values;
    v.iter().sum::<f64>() / v.len() as f64
}

#[test]
fn the_whole_gets_better_and_the_outside_stays() {
    let m = shaken(6, 0.1);
    let weights = improve::whole::Weights { angle: 1.0, skewness: 1.0, bent: 1.0, ratio: 1.0 };
    let limits = improve::Limits { non_orthogonality: 65.0, skewness: 3.5, pyramid: 0.01, ..improve::Limits::NONE };
    let (new, moved) = improve::whole::settle(&m, &improve::whole::Wish { weights, limits, rounds: 5, walls_too: false });
    assert!(moved > 100);
    for name in ["non-orthogonality", "skewness", "face warpage"] {
        assert!(average(&new, name) < 0.4 * average(&m, name), "{name}: {} {}", average(&new, name), average(&m, name));
    }
    let outer = (m.n_internal()..m.faces.len()).flat_map(|f| m.faces[f].to_vec());
    assert!(outer.map(|p| p as usize).all(|p| m.points[p] == new.points[p]));
    assert!((new.geometry().cell_volume.iter().sum::<f64>() - 1.0).abs() < 1e-12);
}

#[test]
fn a_tiny_cell_goes() {
    let mut m = block(5);
    let least = |m: &Mesh| m.geometry().cell_volume.iter().copied().fold(f64::MAX, f64::min);
    for p in m.points.iter_mut().filter(|p| p.iter().all(|x| (0.39..0.61).contains(x))) {
        *p = add([0.5; 3], mul(sub(*p, [0.5; 3]), 0.1));
    }
    assert!(least(&m) < 1e-5);
    let limits = improve::Limits { non_orthogonality: 65.0, skewness: 3.5, pyramid: 0.01, ..improve::Limits::NONE };
    let (new, taken) = improve::small::take_out(&m, 0.3, limits, false).unwrap();
    assert!(taken.cells + taken.edges > 0 && least(&new) > 1e-3, "{} {} {}", taken.cells, taken.edges, least(&new));
    assert!((new.geometry().cell_volume.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    assert_eq!(new.patches.iter().map(|p| p.size).sum::<usize>(), 150);
    // Nothing is small where all are alike
    let (same, taken) = improve::small::take_out(&block(4), 0.3, limits, false).unwrap();
    assert_eq!((taken.cells, taken.edges, same.n_cells()), (0, 0, 64));
}

const LIMITS: improve::Limits = improve::Limits { non_orthogonality: 40.0, skewness: 1.0, pyramid: 0.05, ..improve::Limits::NONE };

#[test]
fn a_displaced_point_is_put_right() {
    let mut m = block(4);
    let i = m.points.iter().position(|p| dist(*p, [0.5; 3]) < 1e-9).unwrap();
    // Past its neighbour, so that cells are inside out
    m.points[i] = [0.95, 0.65, 0.5];
    assert!(quality::measure(&m).iter().any(|q| q.name == "smallest pyramid" && q.worst(1)[0].1 < 0.0));
    let done = improve::improve(&m, LIMITS, 20, |_| false);
    assert!(done.bad_before > 0 && done.bad_after == 0, "{} left", done.bad_after);
    sound(&done.mesh, 1.0);
    assert!(done.moved < 40, "{} points moved for one that was wrong", done.moved);
}

#[test]
fn boundary_points_stay_on_the_boundary() {
    let mut m = block(4);
    let i = m.points.iter().position(|p| dist(*p, [0.5, 0.5, 0.0]) < 1e-9).unwrap();
    m.points[i] = [0.74, 0.7, 0.0];
    let done = improve::improve(&m, LIMITS, 30, |_| false);
    assert_eq!(done.bad_after, 0);
    sound(&done.mesh, 1.0);
    assert_eq!(done.mesh.points[i][2], 0.0);
    assert_eq!(improve::improve(&m, LIMITS, 5, |_| true).mesh.points[i], [0.74, 0.7, 0.0]);
}

#[test]
fn a_pocket_is_filled_again() {
    let m = block(4);
    let centres = m.geometry().cell_centre;
    let group: Vec<u32> = (0..64).filter(|c| dist(centres[*c as usize], [0.5; 3]) < 0.3).collect();
    assert_eq!(group.len(), 8);
    let new = improve::refill(&m, &[group]).unwrap();
    sound(&new, 1.0);
    assert_eq!((new.n_cells(), convert::count_shapes(&new)[2].1), (56 + 24, 24));
}

#[test]
fn cells_and_points_are_merged() {
    let m = block(3);
    let new = improve::merge_cells(&m, &[13]).unwrap();
    sound(&new, 1.0);
    assert_eq!((new.n_cells(), new.n_internal()), (26, 53));
    let tets = convert::cut_cells(&m, &[true; 27], true).unwrap();
    let inner = |p: V3| p.iter().all(|x| *x > 0.1 && *x < 0.9);
    // The middle of a cell and one of its corners, both inside
    let find = |q: V3| tets.points.iter().position(|p| dist(*p, q) < 1e-6).unwrap() as u32;
    let (a, b) = (find([1.0 / 3.0; 3]), find([0.5; 3]));
    assert!(inner(tets.points[a as usize]) && inner(tets.points[b as usize]));
    let new = improve::merge_points(&tets, a, b, tets.points[a as usize]).unwrap();
    assert!(new.n_cells() < tets.n_cells() && new.points.len() == tets.points.len() - 1);
    let volume: f64 = new.geometry().cell_volume.iter().sum();
    assert!((volume - 1.0).abs() < 1e-9);
}

#[test]
fn halves_of_a_side_become_one_face() {
    // Four columns of two cells made one: every upright side is two halves
    let m = improve::merge_cells(&block(2), &[0, 2, 4, 6]).unwrap();
    assert_eq!((m.n_cells(), m.faces.len()), (4, 32));
    let (whole, gone) = improve::sides::join_halves(&m, |_| false);
    sound(&whole, 1.0);
    let used: std::collections::HashSet<u32> = whole.faces.points.iter().copied().collect();
    assert_eq!((whole.n_cells(), whole.faces.len(), gone, used.len()), (4, 20, 12, 18));
    assert!(whole.faces.iter().all(|f| f.len() == 4));
    // A patch that has to stay keeps its faces and their points
    let (some, gone) = improve::sides::join_halves(&m, |p| p.name == "x0");
    sound(&some, 1.0);
    let side = |m: &Mesh| m.patches[0].size;
    assert_eq!((gone, side(&some), side(&m), some.points.len()), (10, 4, 4, 21));
}

#[test]
fn a_plate_of_two_cells_is_taken_apart() {
    // Flat cells, two of them side by side made one with a step between: from its middle its ends are seen from the side
    let mut m = improve::merge_cells(&block(3), &[13]).unwrap();
    m.points.iter_mut().for_each(|p| p[0] *= 0.05);
    let volume = m.geometry().cell_volume.iter().sum::<f64>();
    let faces: Vec<usize> = m.cells().iter().map(|c| c.len()).collect();
    let long = (0..faces.len()).max_by_key(|c| faces[*c]).unwrap() as u32;
    let (two, halves) = improve::plates::take_apart(&m, &[long]).unwrap();
    sound(&two, volume);
    assert_eq!((m.n_cells(), two.n_cells(), &halves[..]), (26, 27, &[long, 26][..]));
    let g = two.geometry();
    assert!(halves.iter().all(|c| (g.cell_volume[*c as usize] - volume / 27.0).abs() < 1e-12), "into the cells it was");
}

#[test]
fn a_pile_that_is_closed_along_its_rim_goes_into_its_end() {
    let mut m = block(3);
    assert_eq!(improve::plates::sink(&m).1, 0, "whole cells stay");
    // Two thin layers and a high one
    m.points.iter_mut().for_each(|p| p[2] = if p[2] < 0.7 { 0.03 * p[2] } else { 1.0 });
    let volume = m.geometry().cell_volume.iter().sum::<f64>();
    assert_eq!(improve::plates::sink(&m).1, 0, "and so do layers");
    // They keep their height at one corner of the middle column alone. Its two lower cells are then no more than the gap
    // between two faces, and those beside them wedges
    let third = 1.0 / 3.0;
    for (x, y) in [(2.0 * third, third), (2.0 * third, 2.0 * third), (third, 2.0 * third)] {
        for z in [0.01, 0.02] {
            let find = |m: &Mesh, z: f64| m.points.iter().position(|p| dist(*p, [x, y, z]) < 1e-6).unwrap() as u32;
            m = improve::merge_points(&m, find(&m, 0.0), find(&m, z), [x, y, 0.0]).unwrap();
        }
    }
    sound(&m, volume);
    let (new, many) = improve::plates::sink(&m);
    sound(&new, volume);
    assert_eq!((many, new.n_cells()), (2, m.n_cells() - 2));
}

#[test]
fn flat_cells_are_not_joined_along_their_rims() {
    // A block of thin layers: beside a cell its neighbours are as flat as it is, above and below too, but only those are of use
    let mut m = block(3);
    m.points.iter_mut().for_each(|p| p[2] *= 0.03);
    let limits = improve::Limits { quality: 0.15, solver: true, ..improve::Limits::NONE };
    let at = |m: &Mesh, x: V3| (0..m.n_cells()).find(|c| dist(m.geometry().cell_centre[*c], x) < 1e-6).unwrap() as u32;
    let [middle, beside, above] = [[0.5, 0.5, 0.015], [0.5 + 1.0 / 3.0, 0.5, 0.015], [0.5, 0.5, 0.025]].map(|x| at(&m, x));
    assert!(improve::sideways(&m, limits, middle, beside));
    assert!(!improve::sideways(&m, limits, middle, above));
    let m = block(3);
    assert!(!improve::sideways(&m, limits, middle, beside), "whole cells may be");
}

#[test]
fn a_solver_starts_from_the_points_of_a_cell() {
    // A cube with one corner pulled out: every point counts once, and as its faces are bent its middle is not checkMesh's
    let mut m = block(1);
    let far = m.points.iter().position(|p| *p == [1.0; 3]).unwrap();
    m.points[far] = [1.6, 1.4, 1.2];
    let cell = &m.cells()[0];
    let hub = mul(m.points.iter().fold([0.0; 3], |s, p| add(s, *p)), 1.0 / 8.0);
    assert!(dist(m.hub(cell), hub) < 1e-12);
    // Pyramids from there to the faces, by the areas of their triangles, worked out on their own
    let (mut volume, mut middle) = (0.0, [0.0; 3]);
    for f in m.faces.iter() {
        let at: Vec<V3> = f.iter().map(|p| m.points[*p as usize]).collect();
        let mid = mul(at.iter().fold([0.0; 3], |s, p| add(s, *p)), 0.25);
        let parts: Vec<(V3, V3)> =
            (0..4).map(|i| (mul(cross(sub(at[(i + 1) % 4], at[i]), sub(mid, at[i])), 0.5), mul(add(add(at[i], at[(i + 1) % 4]), mid), 1.0 / 3.0))).collect();
        let whole: f64 = parts.iter().map(|x| norm(x.0)).sum();
        let centre = parts.iter().fold([0.0; 3], |s, x| add(s, mul(x.1, norm(x.0) / whole)));
        let v = dot(parts.iter().fold([0.0; 3], |s, x| add(s, x.0)), sub(centre, hub)) / 3.0;
        volume += v;
        middle = add(middle, mul(add(mul(centre, 0.75), mul(hub, 0.25)), v));
    }
    middle = mul(middle, 1.0 / volume);
    let (is, size) = solver::middle(&m, 0);
    assert!(dist(is, middle) < 1e-12 && (size - volume).abs() < 1e-12);
    assert!(dist(is, m.geometry().cell_centre[0]) > 1e-4);
}

#[test]
fn long_jobs_side_by_side_share_the_threads() {
    use crate::fill::par;
    // Each of them shares out work of its own, and all of it comes back in order
    let sums = par::abreast(6, |i| par::map(5000, |k| k * i).into_iter().sum::<usize>() + par::map_each(9, |k| par::alone(|| par::map(300, |j| j + k).len())).len());
    assert_eq!(sums, (0..6).map(|i| i * 4999 * 2500 + 9).collect::<Vec<_>>());
}

#[test]
fn a_folded_triangle_counts_against_a_face_for_a_solver() {
    // A flat arrowhead, whose middle is outside it: the triangles beyond its notch are turned over. Flat, it has the centre
    // of its area, for whoever asks
    let arrow = [[0.0, 0.0, 0.0], [4.0, 1.0, 0.0], [0.0, 2.0, 0.0], [3.0, 1.0, 0.0]];
    let ((a, n), (b, m)) = (shape_of(arrow.iter().copied()), solver_shape_of(arrow.iter().copied()));
    assert!(dist(a, b) < 1e-12 && dist(n, m) < 1e-12 && dist(a, [7.0 / 3.0, 1.0, 0.0]) < 1e-12, "{a:?} {b:?}");
    // Bent, solvers count its triangles whole
    let bent = [[0.0, 0.0, 0.0], [4.0, 1.0, 1.0], [0.0, 2.0, 0.0], [3.0, 1.0, 0.0]];
    let ((a, n), (b, m)) = (shape_of(bent.iter().copied()), solver_shape_of(bent.iter().copied()));
    assert!(dist(n, m) < 1e-12 && dist(a, b) > 1e-3);
}

#[test]
fn points_and_cells_are_found_by_place() {
    let m = block(3);
    assert_eq!(place::cell(&m, [0.52, 0.49, 0.5]), 13);
    let p = place::point(&m, [0.34, 0.33, 0.33]);
    assert!(dist(m.points[p as usize], [1.0 / 3.0; 3]) < 1e-9);
    // Of the six edges at it, the one made shortest
    let mut near = m.clone();
    let q = place::point(&m, [1.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0]);
    near.points[q as usize][2] -= 0.1;
    assert_eq!(place::closest(&near, p), Some(q));
    assert!(place::sound(&m, &near).is_ok());
    near.points[q as usize][2] -= 1.0;
    assert!(place::sound(&m, &near).unwrap_err().contains("wrong way"));
}

#[test]
fn the_inside_follows_a_moved_wall() {
    let mut m = block(5);
    let moves = m.points.iter().enumerate().filter(|(_, p)| p[0] > 0.999).map(|(i, _)| (i as u32, [0.2, 0.0, 0.0])).collect();
    improve::morph(&mut m, &moves, &[0]);
    let g = m.geometry();
    assert!(g.cell_volume.iter().all(|v| *v > 0.0));
    let mut inner: Vec<f64> = m.points.iter().filter(|p| (p[1] - 0.4).abs() < 0.05 && (p[2] - 0.4).abs() < 0.05).map(|p| p[0]).collect();
    inner.sort_by(f64::total_cmp);
    // Points move less the further they are from the wall
    let moved: Vec<f64> = inner.iter().enumerate().map(|(i, x)| x - i as f64 * 0.2).collect();
    assert!(moved.windows(2).all(|w| w[0] <= w[1] + 0.01) && moved[4] > 0.02, "{moved:?}");
}

/// The skin of a unit box cut into n x n squares a side, as a surface with three solids.
fn skin(n: usize) -> Surface {
    let m = block(n);
    let mut s = Surface { points: m.points.clone(), names: m.patches.iter().map(|p| p.name.clone()).collect(), ..Default::default() };
    for f in m.n_internal()..m.faces.len() {
        let q = &m.faces[f];
        s.triangles.extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]]);
        s.solid.extend([m.patch_of(f) as u32; 2]);
    }
    s
}

fn shifted(s: &Surface, by: V3) -> Surface {
    Surface { points: s.points.iter().map(|p| add(*p, by)).collect(), ..s.clone() }
}

fn together(a: &Surface, b: &Surface) -> Surface {
    let mut out = a.clone();
    let n = a.points.len() as u32;
    out.points.extend(&b.points);
    out.triangles.extend(b.triangles.iter().map(|t| t.map(|p| p + n)));
    out.solid.extend(&b.solid);
    out
}

fn without(s: &Surface, gone: impl Fn(V3) -> bool) -> Surface {
    let mut out = s.clone();
    let stay: Vec<bool> = (0..s.triangles.len()).map(|t| !gone(mean(s.corners(t)))).collect();
    out.triangles = s.triangles.iter().zip(&stay).filter(|x| *x.1).map(|x| *x.0).collect();
    out.solid = s.solid.iter().zip(&stay).filter(|x| *x.1).map(|x| *x.0).collect();
    out
}

#[test]
fn holes_and_loose_pieces_are_found_and_cleaned() {
    let mut speck = shifted(&skin(1), [0.0; 3]);
    speck.points = speck.points.iter().map(|p| add(mul(*p, 0.05), [2.0, 0.0, 0.0])).collect();
    let mut inside = skin(1);
    inside.points = inside.points.iter().map(|p| add(mul(*p, 0.2), [0.4; 3])).collect();
    // One square of the top open, 0.25 wide, and the whole of the side at x = 0, which is an inlet
    let top = |c: V3| c[2] > 0.999 && c[0] > 0.25 && c[0] < 0.5 && c[1] > 0.25 && c[1] < 0.5;
    let open = without(&skin(4), |c| top(c) || c[0] < 0.001);
    let dirty = together(&together(&open, &speck), &inside);
    let found = tidy::details(&dirty, &tidy::Limits { size: 0.1, angle: 20.0 });
    let of = |kind: &str| found.iter().find(|f| f.kind == kind).unwrap().list.iter().map(|d| d.size).collect::<Vec<_>>();
    let holes = of("open_holes");
    assert!(holes.len() == 2 && (holes[0] - 0.25).abs() < 1e-9 && (holes[1] - 1.0).abs() < 1e-9, "{holes:?}");
    assert_eq!((of("loose_pieces").len(), of("short_edges").len() >= 12, of("knife_edges").len()), (2, true, 0));
    assert!((of("thin_walls")[0] - 0.05).abs() < 1e-3 && of("narrow_gaps").is_empty());

    let wish = tidy::Wish { holes: 0.3, pieces: 0.1, outer_only: true, ..Default::default() };
    let (new, said) = tidy::clean(&dirty, &wish);
    assert_eq!((said.closed, said.open, said.pieces, said.inner), (1, 1, 1, 1));
    assert_eq!(surface::check(&new).open_edges, 16);
    let (new, _) = tidy::clean(&dirty, &tidy::Wish { holes: 2.0, ..wish });
    closed(&new);
    assert!((new.volume() - 1.0).abs() < 1e-12);
    // The new triangles belong to the side round the hole
    assert_eq!(new.triangles.len(), skin(4).triangles.len() - 32 + 14);
}

#[test]
fn a_cracked_and_doubled_surface_is_made_one() {
    // Every triangle by itself, its corners moved a little, and some of them there twice
    let whole = skin(2);
    let mut torn = Surface { names: whole.names.clone(), ..Default::default() };
    for t in (0..whole.triangles.len()).chain(0..6) {
        let n = torn.points.len() as u32;
        for (k, p) in whole.corners(t).into_iter().enumerate() {
            let x = ((t * 7 + k * 3) % 5) as f64 * 1e-4;
            torn.points.push(if t < 6 { p } else { add(p, [x, -x, x]) });
        }
        torn.triangles.push([n, n + 1, n + 2]);
        torn.solid.push(whole.solid[t]);
    }
    let (new, said) = tidy::clean(&torn, &tidy::Wish { merge: 0.01, ..Default::default() });
    closed(&new);
    assert_eq!((new.points.len(), new.triangles.len(), said.doubled, said.open), (26, 48, 6, 0));
    assert!((new.volume() - 1.0).abs() < 0.01);
    // A wedge of ten degrees is sharp, and what is cut out of a block by one is a crack
    let y = 10f64.to_radians().tan();
    let mut wedge = skin(1);
    for p in &mut wedge.points {
        p[1] *= p[0] * y;
    }
    let (wedge, _) = tidy::clean(&wedge, &tidy::Wish { merge: 1e-9, ..Default::default() });
    let sharp = |s: &Surface, kind| tidy::details(s, &tidy::Limits { size: 0.01, angle: 20.0 }).into_iter().find(|f| f.kind == kind).unwrap().list;
    let knives = sharp(&wedge, "knife_edges");
    assert!(knives.len() == 1 && (knives[0].size - 10.0).abs() < 1e-6 && knives[0].at[0].abs() < 1e-12, "{knives:?}");
    let mut out = wedge.clone();
    out.triangles.iter_mut().for_each(|t| t.swap(0, 1));
    assert_eq!(sharp(&out, "cracks").len(), 1);
}

#[test]
fn a_seam_of_long_and_short_edges_is_stitched() {
    // The top of a block of 3 x 3 squares a side made of two triangles: each of its edges meets three
    let mut s = without(&skin(3), |c| c[2] > 0.999);
    let corner = |x: f64, y: f64| s.points.iter().position(|p| dist(*p, [x, y, 1.0]) < 1e-9).unwrap() as u32;
    let [a, b, c, d] = [corner(0.0, 0.0), corner(1.0, 0.0), corner(1.0, 1.0), corner(0.0, 1.0)];
    s.triangles.extend([[a, b, c], [a, c, d]]);
    s.solid.extend([2; 2]);
    let (new, said) = tidy::clean(&s, &tidy::Wish::default());
    closed(&new);
    assert_eq!((said.seams, said.closed, said.open), (4, 0, 0));
    assert!((new.volume() - 1.0).abs() < 1e-12);
    // Two points on each of the four edges, one triangle more for each
    assert_eq!(new.triangles.len(), s.triangles.len() + 8);
    let flat = (0..new.triangles.len()).filter(|t| norm(new.area(*t)) < 1e-9).count();
    assert_eq!(flat, 0);
}

fn closed(s: &Surface) {
    let c = surface::check(s);
    assert_eq!((c.open_edges, c.crowded_edges, c.turned_edges), (0, 0, 0));
    assert!(c.crossings.is_empty(), "{} crossings", c.crossings.len());
}

#[test]
fn a_surface_is_searched_and_checked() {
    let s = skin(3);
    closed(&s);
    assert!((s.volume() - 1.0).abs() < 1e-12);
    let tree = Tree::new(&s);
    assert!((tree.winding([0.5; 3]) - 1.0).abs() < 0.01 && tree.winding([1.5, 0.5, 0.5]).abs() < 0.01);
    let (_, p, d) = tree.nearest([0.4, 0.5, 1.3], 9.0).unwrap();
    assert!((d - 0.3).abs() < 1e-12 && dist(p, [0.4, 0.5, 1.0]) < 1e-12);
    let two = together(&s, &shifted(&s, [0.5, 0.3, 0.2]));
    let c = surface::check(&two);
    assert!(c.pieces == 2 && c.crossings.len() > 10);
}

#[test]
fn a_wrap_of_a_box_is_the_box() {
    let plain = wrap::Finer::default();
    let s = skin(2);
    let w = wrap::wrap(&s, 0.08, &plain, 0.0, None, None).unwrap();
    closed(&w);
    assert!((w.volume() - 1.0).abs() < 1e-3, "volume {}", w.volume());
    // The corners are there, and every solid kept its name and its area
    let corner = w.points.iter().map(|p| dist(*p, [1.0; 3])).fold(f64::MAX, f64::min);
    assert!(corner < 1e-6, "nearest point to a corner is {corner} away");
    for (solid, want) in [(0, 1.0), (1, 1.0), (2, 4.0)] {
        let area: f64 = (0..w.triangles.len()).filter(|t| w.solid[*t] == solid).map(|t| norm(w.area(t))).sum();
        assert!((area - want).abs() < 0.12, "{} has area {area}", w.names[solid as usize]);
    }
    let inner = wrap::wrap(&s, 0.08, &plain, 0.0, Some([0.5; 3]), None).unwrap();
    closed(&inner);
    assert!((inner.volume() - 1.0).abs() < 1e-3);
}

#[test]
fn a_wrap_joins_boxes_that_cross() {
    let plain = wrap::Finer::default();
    let s = skin(2);
    let w = wrap::wrap(&together(&s, &shifted(&s, [0.5, 0.0, 0.3])), 0.05, &plain, 0.0, None, None).unwrap();
    closed(&w);
    assert_eq!(surface::check(&w).pieces, 1);
    let want = 2.0 - 0.5 * 0.7;
    assert!((w.volume() / want - 1.0).abs() < 0.01, "volume {} instead of {want}", w.volume());
}

#[test]
fn triangles_with_a_corner_in_common_can_cross() {
    // The second one's far edge goes through the first; moved up it does not
    let mut s = Surface {
        points: vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.4, 0.2, -0.3], [0.2, 0.4, 0.3]],
        triangles: vec![[0, 1, 2], [0, 3, 4]],
        solid: vec![0, 0],
        names: vec!["a".into()],
    };
    assert_eq!(surface::crossing(&s), vec![(0, 1)]);
    s.points[3][2] = 0.1;
    assert!(surface::crossing(&s).is_empty());
}

#[test]
fn three_corners_on_a_line_are_no_fold() {
    // A box with a point on one of its edges' lines inside the top, and a triangle without a height up to it that faces
    // the other way by a rounding error
    let mut s = skin(1);
    let top = s.triangles.iter().position(|t| t.iter().all(|p| s.points[*p as usize][2] > 0.999)).unwrap();
    let [a, b, c] = s.triangles[top];
    // Its longest edge gets a needle
    let q = [a, b, c];
    let k = (0..3).max_by(|i, j| {
        let long = |i: usize| dist(s.points[q[i] as usize], s.points[q[(i + 1) % 3] as usize]);
        long(*i).total_cmp(&long(*j))
    });
    let (a, b, c) = (q[k.unwrap()], q[(k.unwrap() + 1) % 3], q[(k.unwrap() + 2) % 3]);
    let m = s.points.len() as u32;
    let (pa, pb, pc) = (s.points[a as usize], s.points[b as usize], s.points[c as usize]);
    let at = add(add(pa, mul(sub(pb, pa), 0.4)), mul(sub(pc, pa), -1e-7));
    s.points.push(at);
    let solid = s.solid[top];
    s.triangles[top] = [a, m, c];
    s.triangles.extend([[m, b, c], [a, b, m]]);
    s.solid.extend([solid, solid]);
    closed(&s);
    assert_eq!(folded::folds(&s).len(), 3, "the needle does not face the wrong way");
    let flat = folded::without_needles(&s);
    closed(&flat);
    assert_eq!(folded::folds(&flat).len(), 0);
    assert!((flat.volume() - s.volume()).abs() < 1e-6);
    let even = remesh::remesh(&s, &wish(0.2)).unwrap();
    assert_eq!(folded::folds(&even).len(), 0);
}

#[test]
fn a_wrap_is_finer_round_one_solid() {
    // Two small boxes that cross, in a room fifty times as large. One size for all of it would take 10^9 grid points.
    let room = Surface { points: skin(1).points.iter().map(|p| mul(*p, 50.0)).collect(), ..skin(1) };
    let part = together(&skin(2), &shifted(&skin(2), [0.5, 0.0, 0.3]));
    let mut part = shifted(&part, [20.0, 20.0, 10.0]);
    let solid = room.names.len() as u32;
    part.solid.fill(solid);
    part.triangles.iter_mut().for_each(|t| t.swap(1, 2));
    let mut s = together(&room, &part);
    s.names.push("part".into());
    let finer = wrap::Finer { on: vec![(solid, 0.05)], growth: 0.3 };
    let inside = Some([5.0, 5.0, 5.0]);
    let e = wrap::wrap(&s, 0.05, &Default::default(), 0.0, inside, None).err().unwrap();
    assert!(e.to_string().contains("--on"), "{e}");
    let w = wrap::wrap(&s, 4.0, &finer, 0.0, inside, None).unwrap();
    closed(&w);
    assert_eq!(surface::check(&w).pieces, 2);
    // Every solid is on it; from the room alone the part is not
    assert!(wrap::followed(&s, &w, 4.0, &finer).iter().all(|x| *x > 0.6)); // part of the part lies inside itself
    let empty = wrap::wrap(&room, 4.0, &Default::default(), 0.0, inside, None).unwrap();
    assert_eq!(wrap::followed(&s, &empty, 4.0, &finer)[solid as usize], 0.0);
    let want = 125_000.0 - (2.0 - 0.5 * 0.7);
    assert!((w.volume() - want).abs() < 0.02, "volume {} instead of {want}", w.volume());
}

#[test]
fn a_sheet_in_a_wrap_gets_a_thickness() {
    // A baffle standing in the middle of a box, touching nothing
    let mut s = skin(4);
    let n = s.points.len() as u32;
    s.points.extend([[0.5, 0.3, 0.3], [0.5, 0.7, 0.3], [0.5, 0.7, 0.7], [0.5, 0.3, 0.7]]);
    s.triangles.extend([[n, n + 1, n + 2], [n, n + 2, n + 3]]);
    let baffle = s.names.len() as u32;
    s.names.push("baffle".into());
    s.solid.extend([baffle; 2]);
    let plain = wrap::Finer::default();
    let inside = Some([0.2; 3]);
    let bare = wrap::wrap(&s, 0.02, &plain, 0.0, inside, None).unwrap();
    assert!(wrap::followed(&s, &bare, 0.02, &plain)[baffle as usize] < 0.5);
    let thick = wrap::thickened(&s, &[(baffle, 0.05)]);
    let w = wrap::wrap(&thick, 0.02, &plain, 0.0, inside, None).unwrap();
    closed(&w);
    assert!((w.volume() - (1.0 - 0.16 * 0.05)).abs() < 1e-3, "volume {}", w.volume());
    // No gap was to be covered, so none of it is a cover
    assert!(w.solid.contains(&baffle) && w.solid.iter().all(|x| w.names[*x as usize] != "cover"));
}

#[test]
fn a_wrap_keeps_the_rim_of_a_cylinder() {
    let n = 48;
    let ring = |z: f64| (0..n).map(move |k| (0.1309 * k as f64).sin_cos()).map(move |(s, c)| [0.3 * c, 0.3 * s, z]);
    let mut s = Surface { points: ring(0.0).chain(ring(0.4)).collect(), names: vec!["wall".into(), "ends".into()], ..Default::default() };
    s.points.extend([[0.0; 3], [0.0, 0.0, 0.4]]);
    for a in 0..n {
        let b = (a + 1) % n;
        s.triangles.extend([[a, b, b + n], [a, b + n, a + n], [2 * n, b, a], [2 * n + 1, a + n, b + n]]);
        s.solid.extend([0, 0, 1, 1]);
    }
    let w = wrap::wrap(&s, 0.013, &wrap::Finer::default(), 0.0, Some([0.0, 0.0, 0.2]), None).unwrap();
    closed(&w);
    let tree = Tree::new(&s);
    let off = w.points.iter().map(|p| tree.nearest(*p, 1.0).unwrap().2).fold(0.0, f64::max);
    assert!(off < 1e-9, "a point is {off} from the part");
}

#[test]
fn a_wrap_has_no_flaps() {
    // A wedge, turned every which way against the grid
    for k in 0..12 {
        let (sin, cos) = (0.37 * k as f64).sin_cos();
        let mut s = skin(1);
        for p in s.points.iter_mut() {
            let [x, y, z] = [p[0] + 0.35 * p[2], p[1] * (1.0 - 0.7 * p[2]), 0.6 * p[2]];
            let [x, y] = [cos * x - sin * y, sin * x + cos * y];
            *p = [x, cos * y - sin * z, sin * y + cos * z];
        }
        let w = wrap::wrap(&s, 0.043, &wrap::Finer::default(), 0.0, None, None).unwrap();
        closed(&w);
        for l in w.sides().chunk_by(surface::same_edge) {
            let n = [l[0].2, l[1].2].map(|t| unit(w.area(t as usize)));
            assert!(dot(n[0], n[1]) > -0.9, "a flap at {:?}, turned {k}", w.points[l[0].0 as usize]);
        }
    }
}

#[test]
fn a_remesh_drops_triangles_back_to_back() {
    let mut s = skin(4);
    let (volume, [a, b, _]) = (s.volume(), s.triangles[0]);
    // A fin of no thickness on one edge
    let tip = s.points.len() as u32;
    s.points.push(add(s.points[a as usize], [-0.3, -0.2, -0.4]));
    s.triangles.extend([[a, b, tip], [tip, b, a]]);
    s.solid.extend([s.solid[0]; 2]);
    let w = remesh::remesh(&s, &wish(0.2)).unwrap();
    closed(&w);
    assert!((w.volume() - volume).abs() < 1e-9 && folded::folds(&w).is_empty());
    assert!(w.triangles.iter().flatten().all(|p| w.points[*p as usize].iter().all(|x| *x > -1e-9)), "the fin is still there");
}

#[test]
fn a_wrap_covers_small_holes_only() {
    let plain = wrap::Finer::default();
    // Leave one of the 5 x 5 squares out of the top
    let mut s = skin(5);
    let hole: Vec<usize> = (0..s.triangles.len())
        .filter(|t| {
            let m = mean(s.corners(*t));
            m[2] > 0.999 && (m[0] - 0.5).abs() < 0.1 && (m[1] - 0.5).abs() < 0.1
        })
        .collect();
    assert_eq!(hole.len(), 2);
    for t in hole.into_iter().rev() {
        s.triangles.remove(t);
        s.solid.remove(t);
    }
    let inside = [0.5; 3];
    let tree = Tree::new(&s);
    let grid = wrap::Grid::new(&s, &tree, 0.02, 0.5).unwrap();
    let l = wrap::leak(&grid, inside).unwrap().unwrap();
    assert!((l.width - 0.2).abs() < 0.05, "the hole is 0.2 wide, not {}", l.width);
    assert!(dist(l.narrowest, [0.5, 0.5, 1.0]) < 0.12);
    assert!(wrap::wrap(&s, 0.04, &plain, 0.1, Some(inside), None).is_err());
    let w = wrap::wrap(&s, 0.04, &plain, 0.25, Some(inside), None).unwrap();
    closed(&w);
    assert!((w.volume() - 1.0).abs() < 0.01, "volume {}", w.volume());
    assert!(w.solid.contains(&3), "the cover is not marked");
    // Only gaps in the box given are covered
    assert!(wrap::wrap(&s, 0.04, &plain, 0.25, Some(inside), Some(([0.0; 3], [1.0, 1.0, 0.5]))).is_err());
    assert!(wrap::wrap(&s, 0.04, &plain, 0.25, Some(inside), Some(([0.2, 0.2, 0.7], [0.8, 0.8, 1.3]))).is_ok());
}

#[test]
fn a_sheet_gets_a_thickness() {
    let mut s = skin(4);
    let keep: Vec<usize> = (0..s.triangles.len()).filter(|t| mean(s.corners(*t))[2] > 0.999).collect();
    s.triangles = keep.iter().map(|t| s.triangles[*t]).collect();
    s.solid = keep.iter().map(|t| s.solid[*t]).collect();
    let t = surface::thicken(&s, 0.1);
    closed(&t);
    assert!((t.volume() - 0.1).abs() < 1e-12);
}

#[test]
fn triangles_are_made_even() {
    let s = skin(1);
    let wish = remesh::Wish { length: 0.12, angle: 30.0, turn: 0.0, shortest: 0.01, gap: 0.25, across: 0.0, across_on: None, passes: 6, on: vec![], growth: 0.3, finer: Default::default(), same: None };
    let r = remesh::remesh(&s, &wish).unwrap();
    closed(&r);
    assert!((r.volume() - 1.0).abs() < 1e-9, "volume {}", r.volume());
    let mut worst = f64::MAX;
    for t in 0..r.triangles.len() {
        let c = r.corners(t);
        for k in 0..3 {
            let (a, b) = (sub(c[(k + 1) % 3], c[k]), sub(c[(k + 2) % 3], c[k]));
            worst = worst.min(norm(cross(a, b)).atan2(dot(a, b)).to_degrees());
        }
    }
    assert!(worst > 20.0, "sharpest triangle corner {worst}");
    let edges = r.edges();
    let average = edges.keys().map(|(a, b)| dist(r.points[*a as usize], r.points[*b as usize])).sum::<f64>() / edges.len() as f64;
    assert!((0.09..0.15).contains(&average), "edges are {average} long");
    for (solid, want) in [(0, 1.0), (1, 1.0), (2, 4.0)] {
        let area: f64 = (0..r.triangles.len()).filter(|t| r.solid[*t] == solid).map(|t| norm(r.area(t))).sum();
        assert!((area - want).abs() < 1e-9);
    }
}

#[test]
fn triangles_are_turned_the_right_way() {
    let good = together(&skin(4), &{
        let mut hole = skin(2);
        hole.points.iter_mut().for_each(|p| *p = add(mul(*p, 0.4), [0.3; 3]));
        hole.triangles.iter_mut().for_each(|t| t.swap(1, 2));
        hole
    });
    let mut s = good.clone();
    for t in (0..s.triangles.len()).filter(|t| t % 3 == 0 || *t < 50) {
        s.triangles[t].swap(1, 2);
    }
    assert!(surface::orient(&mut s) > 0);
    closed(&s);
    assert!((s.volume() - (1.0 - 0.064)).abs() < 1e-9, "volume {}", s.volume());
}

#[test]
fn a_box_is_swept_the_way_asked() {
    let mut s = skin(2);
    let tilt = |p: V3| turn([p[0], p[1], 3.0 * p[2]], [1.0, 2.0, 0.5], 0.7);
    s.points.iter_mut().for_each(|p| *p = tilt(*p));
    let long = sweep::find(&s, None, false).unwrap();
    assert!((long.to - long.from - 3.0).abs() < 1e-9 && dot(long.direction, tilt([0.0, 0.0, 1.0 / 3.0])).abs() > 0.999);
    assert!((sweep::find(&s, None, true).map(|w| w.to - w.from).unwrap() - 1.0).abs() < 1e-9);
    assert!(sweep::find(&s, Some([1.0, 0.0, 0.0]), false).is_err());
    let r = sweep::ribbon(&s, &long, 0.1).unwrap();
    assert_eq!((r.triangles.len(), r.edges().values().filter(|e| e.len() == 1).count()), (16, 16));
}

#[test]
fn one_layer_becomes_a_body() {
    // A stand-in for cartesian2DMesh: one layer of cells standing on the plane
    let s = skin(3);
    let w = sweep::find(&s, Some([0.0, 0.0, 1.0]), false).unwrap();
    let mut layer = block(3);
    let keep: Vec<bool> = layer.geometry().cell_centre.iter().map(|c| c[2] < 0.3).collect();
    layer = edit::keep_cells(&layer, &keep, "topEmptyFaces").unwrap();
    let at = sweep::heights(5, 1.3, true);
    assert!((at[1] - (1.0 - at[4])).abs() < 1e-12 && (at[2] - at[1]) / at[1] > 1.29);
    let m = sweep::finish(&layer, &s, &w, &at, None).unwrap();
    sound(&m, 1.0);
    assert_eq!(m.n_cells(), 45);
    let sizes: std::collections::BTreeMap<_, _> = m.patches.iter().map(|p| (p.name.as_str(), p.size)).collect();
    // The two ends are part of the solid called sides, as they are in the surface
    assert_eq!(sizes["x0"] + sizes["x1"] + sizes["sides"], 60 + 18);
    assert_eq!(sizes["x0"], 15);
}

/// Two unit boxes side by side, four cells across one and three across the other.
#[test]
fn bodies_are_coupled_where_their_faces_do_not_match() {
    let case = std::env::temp_dir().join(format!("stokesmesh-couple-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&case);
    for (n, matching) in [(3, false), (4, true)] {
        let mut left = block(4);
        let mut right = block(n);
        edit::map_points(&mut right, |p| add(p, [1.0, 0.0, 0.0]));
        left.patches[1].name = "left_to_right".into();
        right.patches[0].name = "right_to_left".into();
        for (mesh, name) in [(&left, "left"), (&right, "right")] {
            mesh.write(&case).unwrap();
            couple::store(&case, name).unwrap();
        }
        let said = couple::couple(&case, &["left", "right"]).unwrap();
        assert!(said.contains("left_to_right  left  right  16"), "{said}");
        assert_eq!(said.contains("do not match"), !matching);
        let one = Mesh::read_from(&case.join("constant/left/polyMesh")).unwrap();
        let p = &one.patches[one.patch("left_to_right").unwrap()];
        assert_eq!((p.kind.as_str(), p.size), ("mappedWall", 16));
        assert!(p.extra.contains(&("neighbourPatch".into(), "right_to_left".into())), "{:?}", p.extra);
        assert_eq!(p.extra.iter().any(|(k, _)| k == "method"), !matching);
        let whole = Mesh::read(&case).unwrap();
        assert_eq!(whole.n_cells(), 64 + n * n * n);
        sound(&whole, 2.0);
        assert_eq!(whole.patches.iter().any(|p| p.name == "left_to_right" && p.size > 0), !matching);
    }
    // One side twice as large as the other is a wall the mesh lost, not one to couple
    let mut half = block(4);
    edit::map_points(&mut half, |p| [p[0] + 1.0, 0.5 * p[1], p[2]]);
    half.patches[0].name = "right_to_left".into();
    half.write(&case).unwrap();
    couple::store(&case, "right").unwrap();
    assert!(couple::couple(&case, &["left", "right"]).unwrap_err().contains("smaller cells"));
    assert!(couple::store(&case, "../away").is_err());
    let _ = std::fs::remove_dir_all(&case);
}

/// A plane through the middle of a row of cells, square to the axes and leaning, whole and in a corner only.
#[test]
fn a_plane_cuts_the_cells_it_crosses() {
    let m = block(4);
    let everywhere = |_: V3| true;
    let flat = cut::cut(&m, &cut::Plane { point: [0.0, 0.0, 0.6], normal: [0.0, 0.0, 1.0] }, everywhere).unwrap();
    assert_eq!((flat.cells, flat.left, flat.mesh.n_cells()), (16, 0, 80));
    sound(&flat.mesh, 1.0);
    let on = cut::faces_on(&flat.mesh, [0.0, 0.0, 0.6], [0.0, 0.0, 1.0], everywhere);
    assert_eq!(on.len(), 16);
    let wall = edit::open_faces(&flat.mesh, &on, ("sides", "sides"), "wall", false).unwrap();
    assert_eq!(wall.patches[2].size, flat.mesh.patches[2].size + 32);
    sound(&wall, 1.0);

    let n = unit([0.2, 0.1, 1.0]);
    let at = [0.5, 0.5, 0.5];
    let leaning = cut::cut(&m, &cut::Plane { point: at, normal: n }, everywhere).unwrap();
    assert_eq!(leaning.left, 0);
    sound(&leaning.mesh, 1.0);
    let on = cut::faces_on(&leaning.mesh, at, n, everywhere);
    let area: f64 = on.iter().map(|(f, _)| norm(face_geometry(&leaning.mesh.points, &leaning.mesh.faces[*f as usize]).1)).sum();
    assert!((area - 1.0 / n[2]).abs() < 1e-9, "{area}");

    // Only where it is wanted: the cells beside the cut get faces in two pieces and stay whole
    let corner = |p: V3| p[0] < 0.5 && p[1] < 0.5;
    let part = cut::cut(&m, &cut::Plane { point: [0.0, 0.0, 0.6], normal: [0.0, 0.0, 1.0] }, corner).unwrap();
    assert_eq!((part.cells, part.mesh.n_cells()), (4, 68));
    sound(&part.mesh, 1.0);
    // A plane that already lies on faces cuts nothing
    assert_eq!(cut::cut(&m, &cut::Plane { point: [0.0, 0.0, 0.5], normal: [0.0, 0.0, 1.0] }, everywhere).unwrap().cells, 0);
}

/// The ends of a block, and the sides of a 30 degree sector of a ring, as periodic pairs.
#[test]
fn sides_are_paired_when_their_faces_correspond() {
    let mut m = block(3);
    m.points[5][0] += 0.02; // on side x0, a little off
    periodic::pair(&mut m, 0, 1).unwrap();
    check_pair(&m, |p| add(p, [1.0, 0.0, 0.0]));
    sound(&m, m.geometry().cell_volume.iter().sum());

    let mut ring = block(3);
    let sector = |p: V3| turn([0.0, 1.0 + p[1], p[2]], [0.0, 0.0, 1.0], -30f64.to_radians() * p[0]);
    edit::map_points(&mut ring, sector);
    let said = periodic::pair(&mut ring, 0, 1).unwrap();
    assert!(said.contains("turned 30.0000 degrees"), "{said}");
    check_pair(&ring, |p| turn(p, [0.0, 0.0, 1.0], -30f64.to_radians()));

    let mut odd = block(3);
    edit::map_points(&mut odd, |p| if p[0] > 0.9 { [p[0], p[1].powi(2), p[2]] } else { p });
    assert!(periodic::pair(&mut odd, 0, 1).unwrap_err().contains("do not have the same faces"));
}

/// As OpenFOAM reads a cyclic pair: face for face, corner for corner the other way round.
fn check_pair(m: &Mesh, there: impl Fn(V3) -> V3) {
    let (a, b) = (&m.patches[0], &m.patches[1]);
    assert_eq!((a.kind.as_str(), a.size), ("cyclic", b.size));
    for i in 0..a.size {
        let (f, g) = (&m.faces[a.start + i], &m.faces[b.start + i]);
        for j in 0..f.len() {
            let (p, q) = (m.points[f[j] as usize], m.points[g[(g.len() - j) % g.len()] as usize]);
            assert!(dist(there(p), q) < 1e-9, "face {i} corner {j}");
        }
    }
}

/// The two sides of a box, and of a twisted passage made from it, with different triangles to begin with.
#[test]
fn sides_that_repeat_get_the_same_triangles_and_layers() {
    let mut s = skin(1);
    (s.names[0], s.names[1]) = ("left".into(), "right".into());
    // The other diagonal on one of them
    let right: Vec<usize> = (0..s.triangles.len()).filter(|t| s.solid[*t] == 1).collect();
    let [a, b, c] = s.triangles[right[0]];
    let d = s.triangles[right[1]][2];
    (s.triangles[right[0]], s.triangles[right[1]]) = ([a, b, d], [b, c, d]);
    let same = Some((0, 1));
    let alike = |s: &Surface, there: &dyn Fn(V3) -> V3| {
        let side = |of: u32| (0..s.triangles.len()).filter(move |t| s.solid[*t] == of).map(|t| mean(s.corners(t)));
        let (a, b): (Vec<V3>, Vec<V3>) = (side(0).map(there).collect(), side(1).collect());
        assert_eq!(a.len(), b.len());
        assert!(a.iter().all(|p| b.iter().any(|q| dist(*p, *q) < 1e-9)));
        assert!(s.edges().values().all(|e| e.len() == 2));
        a.len()
    };
    let flat = remesh::remesh(&s, &remesh::Wish { same, ..wish(0.15) }).unwrap();
    alike(&flat, &|p| add(p, [1.0, 0.0, 0.0]));

    let mut bent = flat;
    for p in &mut bent.points {
        *p = turn([0.0, 1.0 + p[1], p[2]], [0.0, 0.0, 1.0], -0.7 * p[0] - 0.4 * p[2]);
    }
    let there = |p: V3| turn(p, [0.0, 0.0, 1.0], -0.7);
    let fine = remesh::remesh(&bent, &remesh::Wish { same, on: vec![(2, 0.06)], ..wish(0.1) }).unwrap();
    assert!(alike(&fine, &there) > 100);
    assert!((fine.volume() / bent.volume() - 1.0).abs() < 0.01);

    let how = fill::layers::How { count: 4, first: 0.005, total: 0.03 };
    let layers = fill::layers::Wish { walls: (0..6).map(|i| (i > 1).then_some(how)).collect(), held: vec![false; 6] };
    let front = fill::layers::grow(&fine, &layers, same).unwrap();
    let at = |t: &[u32; 3]| mean(t.map(|p| front.points[p as usize]));
    let side = |of: u32| -> Vec<V3> {
        let own = front.triangles.iter().zip(&front.from).filter(|x| matches!(x.1, fill::layers::From::Patch(p) if *p == of));
        own.map(|x| at(x.0)).collect()
    };
    let (a, b) = (side(0), side(1));
    assert!(a.len() > 50 && a.len() == b.len());
    assert!(a.iter().all(|p| b.iter().any(|q| dist(there(*p), *q) < 1e-9)));
    // Only one of the two remeshed: that has to be said
    let one = remesh::remesh(&bent, &wish(0.1)).unwrap();
    assert!(fill::layers::grow(&one, &layers, same).err().unwrap().contains("--same-sides left,right"));
}

/// What is rebuilt keeps a pair a pair.
#[test]
fn a_pair_stays_one_when_the_mesh_is_changed() {
    let mut m = block(4);
    edit::map_points(&mut m, |p| add(p, [0.0, 0.08 * (7.0 * p[2]).sin() * p[1] * (1.0 - p[1]), 0.0]));
    periodic::pair(&mut m, 0, 1).unwrap();
    let there = |p| add(p, [1.0, 0.0, 0.0]);
    check_pair(&m, there);
    let mut order: Vec<usize> = (0..m.n_cells()).collect();
    order.sort_by_key(|c| (c * 7919) % 101);
    // The same cells in another order
    let (mut b, cells) = (crate::build::Builder::from(&m), m.cells());
    for f in m.n_internal()..m.faces.len() {
        b.boundary(&m.faces[f], m.patch_of(f));
    }
    for c in order {
        b.cells.push(cells[c].iter().map(|(f, out)| if *out { m.faces[*f as usize].to_vec() } else { crate::build::reversed(&m.faces[*f as usize]) }).collect());
    }
    check_pair(&b.finish().unwrap(), there);
    // Points on paired sides do not move, however bad the cells are
    let limits = improve::Limits { non_orthogonality: 10.0, skewness: 0.1, pyramid: 0.01, ..improve::Limits::NONE };
    let done = improve::improve(&m, limits, 5, |_| false);
    assert!(done.moved > 0);
    check_pair(&done.mesh, there);
}

#[test]
fn a_rounded_edge_is_told_from_a_sharp_one() {
    let square = |a: V3, b: V3, c: V3, d: V3| [[a, b, c], [a, c, d]];
    let mut part = Surface { names: vec!["part".into()], ..Default::default() };
    for f in 0..6 {
        let (axis, at) = (f / 2, (f % 2) as f64);
        let p = |u: f64, v: f64| {
            let mut q = [0.0; 3];
            (q[axis], q[(axis + 1) % 3], q[(axis + 2) % 3]) = (at, u, v);
            q
        };
        let (a, b, c, d) = (p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0));
        for t in if f % 2 == 1 { square(a, b, c, d) } else { square(a, d, c, b) } {
            let n = part.points.len() as u32;
            part.points.extend(t);
            part.triangles.push([n, n + 1, n + 2]);
            part.solid.push(0);
        }
    }
    // The corners of the triangles are shared once the surface is written and read again
    let file = std::env::temp_dir().join(format!("stokesmesh-fit-{}.stl", std::process::id()));
    part.write(&file).unwrap();
    let part = Surface::read(&file).unwrap();
    std::fs::remove_file(&file).unwrap();
    let mut m = block(4);
    let good = fit::check(&m, &part, 30.0, 0.05).unwrap();
    assert!(good.tried >= 12 * 8 && good.missed == 0 && good.worst.1 < 1e-9);
    // One edge pushed in by 0.1, on cells of 0.25
    edit::map_points(&mut m, |p| if p[0] > 0.99 && p[1] > 0.99 { [0.9, 0.9, p[2]] } else { p });
    let bad = fit::check(&m, &part, 30.0, 0.05).unwrap();
    assert!(bad.missed >= 8 && (0.09..0.142).contains(&bad.worst.1), "{:?}", bad.worst);
    assert!(!bad.places.is_empty() && bad.places.len() < 6);
}

/// A box as a closed surface: its two ends along x in solid `ends`, its four sides in solid `sides`.
fn tube(low: V3, high: V3, ends: &str, sides: &str) -> Surface {
    let mut s = Surface { names: vec![ends.into(), sides.into()], ..Default::default() };
    for f in 0..6 {
        let (axis, up) = (f / 2, f % 2 == 1);
        let (j, k) = ((axis + 1) % 3, (axis + 2) % 3);
        let p = |u: bool, v: bool| {
            let mut q = [0.0; 3];
            q[axis] = if up { high } else { low }[axis];
            q[j] = if u { high } else { low }[j];
            q[k] = if v { high } else { low }[k];
            q
        };
        let c = [p(false, false), p(true, false), p(true, true), p(false, true)];
        for t in if up { [[0, 1, 2], [0, 2, 3]] } else { [[0, 2, 1], [0, 3, 2]] } {
            let n = s.points.len() as u32;
            s.points.extend(t.map(|i: usize| c[i]));
            s.triangles.push([n, n + 1, n + 2]);
            s.solid.push(if axis == 0 { 0 } else { 1 });
        }
    }
    s
}

/// A channel through a block, on none of the mesh's own planes: both regions keep their exact volume, and the wall
/// between them is one set of faces.
#[test]
fn bodies_share_the_faces_between_them() {
    let case = std::env::temp_dir().join(format!("stokesmesh-share-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&case);
    std::fs::create_dir_all(case.join("constant/geometry")).unwrap();
    block(10).write(&case).unwrap();
    let (low, high) = ([0.0, 0.313, 0.274], [1.0, 0.728, 0.661]);
    tube(low, high, "ends", "water_to_metal").write(&case.join("constant/geometry/body_water.stl")).unwrap();
    let limits = improve::Limits { non_orthogonality: 65.0, skewness: 3.5, pyramid: 0.01, ..improve::Limits::NONE };
    let said = share::share(&case, &["water", "metal"], 30.0, limits).unwrap();
    assert!(said.contains(" 0 left whole") && said.contains("The faces of water_to_metal match"), "{said}");
    let read = |r: &str| Mesh::read_from(&case.join("constant").join(r).join("polyMesh")).unwrap();
    let (water, metal) = (read("water"), read("metal"));
    let volume = (high[1] - low[1]) * (high[2] - low[2]);
    sound(&water, volume);
    sound(&metal, 1.0 - volume);
    let wall = |m: &Mesh, n: &str| {
        let p = &m.patches[m.patch(n).unwrap()];
        let a: f64 = (p.start..p.start + p.size).map(|f| norm(face_geometry(&m.points, &m.faces[f]).1)).sum();
        (p.size, a)
    };
    let ((n, a), (k, b)) = (wall(&water, "water_to_metal"), wall(&metal, "metal_to_water"));
    assert_eq!(n, k);
    let area = 2.0 * (high[1] - low[1] + high[2] - low[2]);
    assert!((a - area).abs() < 1e-9 && (b - area).abs() < 1e-9, "{a} {b} for {area}");
    let whole = Mesh::read(&case).unwrap();
    assert_eq!(whole.n_cells(), water.n_cells() + metal.n_cells());
    assert!(!whole.patches.iter().any(|p| p.name.contains("_to_") && p.size > 0), "the wall lies inside the whole mesh");
    let _ = std::fs::remove_dir_all(&case);
}

fn wanted(size: f64, first: f64, walls: &[&str]) -> blocks::Want {
    let walls = walls.iter().map(|w| w.to_string()).collect();
    blocks::Want { size, first, ratio: 1.2, along: 0.0, walls, most: 1_000_000 }
}

#[test]
fn cells_grow_from_the_walls_and_fill_the_length() {
    let want = wanted(0.1, 0.01, &[]);
    for (length, low, high) in [(1.0, true, true), (1.0, true, false), (0.05, true, true), (0.012, true, true), (0.35, false, false)] {
        let at = blocks::spacing(length, low, high, &want);
        assert!(at.windows(2).all(|w| w[1] > w[0]) && at[0] == 0.0 && at[at.len() - 1] == length, "{at:?}");
        let h: Vec<f64> = at.windows(2).map(|w| w[1] - w[0]).collect();
        if length > 0.04 {
            assert!(!low || (h[0] - 0.01).abs() < 1e-12, "{h:?}");
            assert!(!high || (h[h.len() - 1] - 0.01).abs() < 1e-12, "{h:?}");
        }
        assert!(h.iter().all(|x| *x < 0.1001), "{h:?}");
        assert!(h.windows(2).all(|w| w[0] / w[1] < 1.7 && w[1] / w[0] < 1.7), "{h:?}");
    }
}

#[test]
fn a_turned_box_is_filled_exactly_and_holds_a_zone() {
    let tilt = |p: V3| turn(p, [1.0, 2.0, 0.5], 0.7);
    let mut s = skin(2);
    let mut inside = skin(1);
    inside.points.iter_mut().for_each(|p| *p = tilt([0.25 + 0.5 * p[0], 0.5 * p[1], p[2]]));
    s.points.iter_mut().for_each(|p| *p = tilt(*p));
    let (m, said) = blocks::build(&s, &vec![("core".into(), inside)], &wanted(0.125, 0.0, &[])).unwrap();
    sound(&m, 1.0);
    assert_eq!(m.n_cells(), 512, "{said}");
    assert_eq!(m.cell_zones["core"].len(), 4 * 4 * 8);
    // Three of its sides lie inside the box, and point out of the zone
    let g = m.geometry();
    let faces = &m.face_zones["core"];
    assert_eq!(faces.len(), 3 * 4 * 8);
    let middle = tilt([0.5, 0.25, 0.5]);
    for (f, turned) in faces {
        let n = mul(g.face_area[*f as usize], if *turned { -1.0 } else { 1.0 });
        assert!(dot(n, sub(g.face_centre[*f as usize], middle)) > 0.0);
    }
    assert!(blocks::build(&s, &vec![], &blocks::Want { most: 100, ..wanted(0.1, 0.0, &[]) }).unwrap_err().contains("over the limit"));
}

/// A 2 x 2 x 1 box with a step of `h` over half its top.
fn stepped(h: f64) -> crate::surface::Surface {
    let lines = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0 + h], [1.0, 1.0 + h], [1.0, 1.0], [0.0, 1.0]];
    let (mut s, n) = (crate::surface::Surface { names: vec!["walls".into()], ..Default::default() }, lines.len() as u32);
    for z in [0.0, 2.0] {
        s.points.extend(lines.iter().map(|p| [p[0], p[1], z]));
    }
    let caps = [[0, 4, 5], [0, 1, 4], [1, 2, 4], [2, 3, 4]];
    s.triangles.extend(caps.map(|t: [u32; 3]| [t[0], t[2], t[1]]));
    s.triangles.extend(caps.map(|t| t.map(|i| i + n)));
    for i in 0..n {
        let j = (i + 1) % n;
        s.triangles.extend([[i, j, j + n], [i, j + n, i + n]]);
    }
    s.solid = vec![0; s.triangles.len()];
    s
}

#[test]
fn a_tiny_step_is_pinched_out() {
    let s = stepped(0.01);
    assert!((s.volume() - 4.02).abs() < 1e-12);
    let (new, said) = crate::pinch::pinch(&s, 0.05, 30.0);
    assert_eq!((said.short, said.thin), (0, 0), "{said:?}");
    let c = crate::surface::check(&new);
    assert!(c.open_edges == 0 && c.crowded_edges == 0 && c.turned_edges == 0);
    assert!((new.volume() - 4.0).abs() < 0.03, "{}", new.volume());
    let shortest = new.edges().keys().map(|(a, b)| dist(new.points[*a as usize], new.points[*b as usize])).fold(f64::MAX, f64::min);
    assert!(shortest > 0.05);
    let (same, said) = crate::pinch::pinch(&stepped(0.2), 0.05, 30.0);
    assert_eq!((said.edges, said.narrow, same.triangles.len()), (0, 0, s.triangles.len()), "a real step stays");
}

#[test]
fn a_tilted_patch_is_turned_to_an_axis_and_back() {
    let mut s = stepped(0.2);
    for t in 0..s.triangles.len() {
        let a = unit(s.area(t));
        s.solid[t] = u32::from(a[1] < -0.9); // the bottom, 2 x 2
    }
    s.names = vec!["walls".into(), "bottom".into()];
    for p in &mut s.points {
        *p = turn(turn(*p, [0.0, 0.0, 1.0], 0.3), [1.0, 0.0, 0.0], 0.2);
    }
    let (new, frame) = crate::align::align(&s, "bottom").unwrap();
    assert!((crate::align::angle(&frame) - 20.57).abs() < 0.1, "{}", crate::align::angle(&frame));
    for t in 0..new.triangles.len() {
        assert!(unit(new.area(t)).iter().all(|x| x.abs() < 1e-9 || (x.abs() - 1.0).abs() < 1e-9));
    }
    assert!((new.volume() - s.volume()).abs() < 1e-9);
    let mut mesh = Mesh { points: new.points.clone(), ..block(1) };
    crate::align::back(&mut mesh, &frame);
    assert!(mesh.points.iter().zip(&s.points).all(|(a, b)| dist(*a, *b) < 1e-12));
    assert!(crate::align::align(&s, "walls").unwrap_err().contains("not flat"));
}

#[test]
fn binary_faces_written_one_by_one_are_read() {
    let case = std::env::temp_dir().join(format!("stokesmesh-apart-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&case);
    let mesh = block(3);
    mesh.write(&case).unwrap();
    let mut bytes = b"FoamFile\n{\n    format      binary;\n    class       faceList;\n    object      faces;\n}\n\n".to_vec();
    bytes.extend(format!("{}\n(\n", mesh.faces.len()).bytes());
    for f in 0..mesh.faces.len() {
        let face = &mesh.faces[f];
        bytes.extend(format!("\n{}\n(", face.len()).bytes());
        // Point numbers whose bytes are brackets and digits must not end the list
        face.iter().for_each(|p| bytes.extend((*p).to_le_bytes()));
        bytes.extend(b")\n");
    }
    bytes.extend(b")\n");
    std::fs::write(case.join("constant/polyMesh/faces"), bytes).unwrap();
    let read = Mesh::read(&case).unwrap();
    assert_eq!(read.faces.len(), mesh.faces.len());
    assert!((0..mesh.faces.len()).all(|f| read.faces[f] == mesh.faces[f]));
    std::fs::remove_dir_all(&case).unwrap();
}

fn wish(length: f64) -> remesh::Wish {
    remesh::Wish { length, angle: 30.0, turn: 0.0, shortest: 0.1 * length, gap: 0.25, across: 0.0, across_on: None, passes: 5, on: vec![], growth: 0.3, finer: Default::default(), same: None }
}

/// Six tetrahedra in each cube of a grid, all the same way round, and the outside of it all.
fn grid_of_tetrahedra(n: usize) -> (Vec<V3>, Vec<[u32; 4]>, Vec<[u32; 3]>) {
    let id = |p: [usize; 3]| ((p[0] * (n + 1) + p[1]) * (n + 1) + p[2]) as u32;
    let points = (0..(n + 1).pow(3))
        .map(|i| [i / (n + 1) / (n + 1), i / (n + 1) % (n + 1), i % (n + 1)].map(|x| x as f64 / n as f64))
        .collect();
    let (mut cells, mut outside) = (vec![], vec![]);
    for i in 0..n * n * n {
        let base = [i / n / n, i / n % n, i % n];
        for way in [[0, 1, 2], [1, 2, 0], [2, 0, 1], [0, 2, 1], [2, 1, 0], [1, 0, 2]] {
            let mut p = base;
            let mut t = [id(p); 4];
            for (k, axis) in way.into_iter().enumerate() {
                p[axis] += 1;
                t[k + 1] = id(p);
            }
            cells.push(t);
        }
    }
    let mut seen: std::collections::HashMap<[u32; 3], [u32; 3]> = Default::default();
    let at: &Vec<V3> = &points;
    for t in &cells {
        for k in 0..4 {
            let f: Vec<u32> = (0..4).filter(|j| *j != k).map(|j| t[j]).collect();
            let mut key = [f[0], f[1], f[2]];
            key.sort_unstable();
            if seen.remove(&key).is_none() {
                let [a, b, c] = [f[0], f[1], f[2]].map(|p| at[p as usize]);
                let out = dot(cross(sub(b, a), sub(c, a)), sub(a, at[t[k] as usize])) > 0.0;
                seen.insert(key, if out { [f[0], f[1], f[2]] } else { [f[0], f[2], f[1]] });
            }
        }
    }
    outside.extend(seen.into_values());
    outside.sort_unstable();
    (points, cells, outside)
}

#[test]
fn polyhedra_fill_the_same_volume() {
    let (mut points, cells, outside) = grid_of_tetrahedra(4);
    let tets = fill::tets::Tets::new(&points, cells, &outside).unwrap();
    let front = layers::Front {
        points: points.clone(),
        from: vec![layers::From::Patch(0); outside.len()],
        triangles: outside,
        ..layers::Front::empty()
    };
    let plain = vec![false; points.len()];
    let (parts, of) = fill::dual::polyhedra(&tets, &front, None, &mut points, 30.0, &[false], &Default::default(), (&plain, &vec![false; plain.len()], &vec![false; plain.len()]));
    let n = of.len();
    let patch = Patch { name: "all".into(), kind: "wall".into(), extra: vec![], start: 0, size: 0 };
    let m = parts.finish(points, n, vec![patch]);
    // One cell for each point; the box is met exactly because its edges and corners are kept
    assert_eq!(m.n_cells(), 125);
    let g = m.geometry();
    assert!((g.cell_volume.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    assert!(g.cell_volume.iter().all(|v| *v > 0.0));
    for (c, faces) in m.cells().iter().enumerate() {
        let sum = faces.iter().fold([0.0; 3], |s, (f, out)| add(s, mul(g.face_area[*f as usize], if *out { 1.0 } else { -1.0 })));
        assert!(norm(sum) < 1e-12, "cell {c} is not closed");
    }
    // Faces in the order OpenFOAM wants
    let order: Vec<(u32, u32)> = m.neighbour.iter().enumerate().map(|(f, n)| (m.owner[f], *n)).collect();
    assert!(order.windows(2).all(|w| w[0] <= w[1]) && order.iter().all(|x| x.0 < x.1));
}

/// A box of tetrahedra in a shell of two layers, which has none on the middle of its top.
fn box_in_layers() -> (Vec<V3>, fill::tets::Tets, layers::Front) {
    let (mut points, cells, outside) = grid_of_tetrahedra(4);
    let tets = fill::tets::Tets::new(&points, cells, &outside).unwrap();
    let mut on: Vec<u32> = outside.iter().flatten().copied().collect();
    on.sort_unstable();
    on.dedup();
    // Two layers round the box, but none on the middle of its top
    let bare = |p: V3| dist(p, [0.5, 0.5, 1.0]) < 1e-9;
    let mut columns = vec![];
    for p in &on {
        let top = points[*p as usize];
        let foot = add([0.5; 3], mul(sub(top, [0.5; 3]), 1.1));
        let below = [0.0, 0.5].map(|x| add(mul(foot, 1.0 - x), mul(top, x)));
        let column: Vec<u32> = if bare(top) {
            vec![*p; 3]
        } else {
            points.extend(below);
            vec![points.len() as u32 - 2, points.len() as u32 - 1, *p]
        };
        columns.push(column);
    }
    let column = |p: &u32| on.binary_search(p).unwrap() as u32;
    let made = layers::Layers {
        triangles: outside.iter().map(|t| [0, 1, 2].map(|k| column(&t[k]))).collect(),
        patch: vec![0; outside.len()],
        share: columns.iter().map(|c| if c[0] == c[2] { 0.0 } else { 1.0 }).collect(),
        columns,
    };
    let front = layers::Front {
        points: points.clone(),
        from: (0..outside.len() as u32).map(layers::From::Layer).collect(),
        triangles: outside,
        layers: Some(made),
        ..layers::Front::empty()
    };
    (points, tets, front)
}

#[test]
fn layers_of_polyhedra_run_out_without_slivers() {
    let (mut points, tets, front) = box_in_layers();
    let plain = vec![false; points.len()];
    let (parts, of) = fill::dual::polyhedra(&tets, &front, None, &mut points, 30.0, &[false], &Default::default(), (&plain, &vec![false; plain.len()], &vec![false; plain.len()]));
    let n = of.len();
    let m = parts.finish(points, n, vec![Patch { name: "all".into(), kind: "wall".into(), extra: vec![], start: 0, size: 0 }]);
    let g = m.geometry();
    // One for each point, and two for each side of the wall at every column but the bare one, whose would be slivers
    assert_eq!(m.n_cells(), 125 + 2 * (53 + 2 * 36 + 3 * 8));
    // The box with its shell, less the dent over the six or eight triangles round the bare point
    let whole: f64 = g.cell_volume.iter().sum();
    assert!(whole > 1.32 && whole < 1.331, "{whole}");
    for (c, faces) in m.cells().iter().enumerate() {
        let shape = |(f, out): &(u32, bool)| (g.face_centre[*f as usize], mul(g.face_area[*f as usize], if *out { 1.0 } else { -1.0 }));
        let deep = fill::dual::depth(&faces.iter().map(shape).collect::<Vec<_>>());
        assert!(deep > 0.0 && g.cell_volume[c] > 1e-4, "cell {c}: {deep} {}", g.cell_volume[c]);
    }
}

/// Every cell closed, seen whole from its middle, and together as large as `whole`.
fn assert_sound(m: &Mesh, whole: f64) {
    let g = m.geometry();
    let sum: f64 = g.cell_volume.iter().sum();
    assert!((sum - whole).abs() < 1e-9, "{sum} for {whole}");
    for (c, faces) in m.cells().iter().enumerate() {
        let shape = |(f, out): &(u32, bool)| (g.face_centre[*f as usize], mul(g.face_area[*f as usize], if *out { 1.0 } else { -1.0 }));
        let shape: Vec<(V3, V3)> = faces.iter().map(shape).collect();
        assert!(norm(shape.iter().fold([0.0; 3], |s, f| add(s, f.1))) < 1e-12, "cell {c} is not closed");
        assert!(fill::dual::depth(&shape) > 0.0, "cell {c} is turned over");
        let mut edges: std::collections::HashMap<(u32, u32), i32> = Default::default();
        for (f, out) in faces {
            let k = &m.faces[*f as usize];
            for i in 0..k.len() {
                let (a, b) = (k[i], k[(i + 1) % k.len()]);
                *edges.entry((a.min(b), a.max(b))).or_default() += if (a < b) == *out { 1 } else { -1 };
            }
        }
        assert!(edges.values().all(|n| *n == 0), "cell {c} has an open edge");
    }
}

#[test]
fn plain_points_leave_tetrahedra_and_prisms() {
    let patch = || vec![Patch { name: "all".into(), kind: "wall".into(), extra: vec![], start: 0, size: 0 }];
    let some = |n: usize, one_in: usize| -> Vec<bool> { (0..n).map(|i| (i * 7919 + 13) % 101 % one_in == 0).collect() };
    for one_in in [1, 2, 3, 9] {
        let (mut points, cells, outside) = grid_of_tetrahedra(4);
        let tets = fill::tets::Tets::new(&points, cells, &outside).unwrap();
        let from = vec![layers::From::Patch(0); outside.len()];
        let front = layers::Front { points: points.clone(), from, triangles: outside, ..layers::Front::empty() };
        let plain = some(points.len(), one_in);
        let (parts, of) = fill::dual::polyhedra(&tets, &front, None, &mut points, 30.0, &[false], &Default::default(), (&plain, &vec![false; plain.len()], &vec![false; plain.len()]));
        let m = parts.finish(points, of.len(), patch());
        assert_sound(&m, 1.0);
        if one_in == 1 {
            assert_eq!(m.n_cells(), tets.corners.len());
        }

        let (mut points, tets, front) = box_in_layers();
        // The tetrahedra and prisms of the same box
        let (parts, n) = fill::tetrahedra(&tets, &front, None, false);
        let whole: f64 = parts.finish(points.clone(), n, patch()).geometry().cell_volume.iter().sum();
        let plain = some(points.len(), one_in);
        let (parts, of) = fill::dual::polyhedra(&tets, &front, None, &mut points, 30.0, &[false], &Default::default(), (&plain, &vec![false; plain.len()], &vec![false; plain.len()]));
        let m = parts.finish(points, of.len(), patch());
        // Beside the bare point the polyhedra follow the wall in another way than the prisms
        let sum: f64 = m.geometry().cell_volume.iter().sum();
        assert!((sum - whole).abs() < if one_in == 1 { 1e-9 } else { 5e-3 }, "{sum} for {whole}");
        assert_sound(&m, sum);
    }
}

#[test]
fn layers_keep_their_cells_under_plain_points() {
    let patch = || vec![Patch { name: "all".into(), kind: "wall".into(), extra: vec![], start: 0, size: 0 }];
    // What the wall is divided into, whatever is above it
    let wall = |m: &Mesh| {
        let corners = |f: usize| -> Vec<[u64; 3]> { m.faces[f].iter().map(|p| m.points[*p as usize].map(f64::to_bits)).collect() };
        let mut all: Vec<Vec<[u64; 3]>> = (m.n_internal()..m.owner.len()).map(corners).collect();
        all.iter_mut().for_each(|f| f.sort_unstable());
        all.sort_unstable();
        all
    };
    let make = |one_in: usize| {
        let (mut points, tets, front) = box_in_layers();
        let l = front.layers.as_ref().unwrap();
        // Only where all layers round a point are whole
        let mut fine = vec![true; points.len()];
        for (t, f) in l.triangles.iter().zip(&front.triangles) {
            if t.iter().any(|c| l.share[*c as usize] < 1.0) {
                f.iter().for_each(|p| fine[*p as usize] = false);
            }
        }
        let plain: Vec<bool> = (0..points.len()).map(|i| one_in > 0 && fine[i] && (i * 7919 + 13) % 101 % one_in == 0).collect();
        let above = vec![true; points.len()];
        let (parts, of) = fill::dual::polyhedra(&tets, &front, None, &mut points, 30.0, &[false], &Default::default(), (&plain, &above, &vec![false; plain.len()]));
        parts.finish(points, of.len(), patch())
    };
    let all = make(0);
    let whole: f64 = all.geometry().cell_volume.iter().sum();
    for one_in in [0, 9, 3, 2, 1] {
        let m = make(one_in);
        assert_sound(&m, whole);
        assert!(wall(&m) == wall(&all), "the wall changed with one in {one_in}");
    }
}

#[test]
fn a_needle_in_the_surface_cuts_nothing() {
    // A flat strip whose middle triangle is next to nothing but an edge, and leans over
    let at: [V3; 5] = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.6, 1e-3, 1e-3], [0.5, 1.0, 0.0], [0.5, -1.0, 0.0]];
    let triangles = [[0, 1, 2], [1, 3, 2], [3, 0, 2], [1, 0, 4]];
    assert_eq!(fill::dual::sharp_edges(&triangles, &at, 30.0), 0);
    // A real edge stays one
    let mut bent = at;
    bent[4] = [0.5, 0.0, -1.0];
    assert!(fill::dual::sharp_edges(&triangles, &bent, 30.0) > 0);
}

#[test]
fn a_warped_wall_face_is_cut_along_the_surface() {
    use crate::fill::{assemble::{Parts, PATCH}, dual::unbent};
    // Round a point of the surface, the first: flat, and with a fold along its diagonal
    for (height, faces) in [(0.0, 1), (0.5, 2)] {
        let points = [[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, height], [0.0, 1.0, 0.0]];
        let mut parts = Parts::default();
        parts.face(&[0, 1, 2, 3], 0, PATCH);
        parts.face(&[3, 2, 1, 0], 0, 1);
        let out = unbent(parts, &points, 1);
        assert_eq!(out.sides.iter().filter(|s| s.1 == PATCH).count(), faces);
        assert_eq!(out.sides.len(), faces + 1);
    }
}

#[test]
fn a_cell_that_cannot_see_its_faces_is_divided() {
    let limits = improve::Limits { non_orthogonality: 65.0, skewness: 20.0, pyramid: 1e-5, ..improve::Limits::NONE };
    let mended = |points: Vec<V3>, faces: Vec<Vec<u32>>| {
        let mut b = crate::build::Builder::default();
        b.points = points;
        b.patches = vec![Patch { name: "wall".into(), kind: "wall".into(), extra: vec![], start: 0, size: 0 }];
        for f in &faces {
            b.boundary(f, 0);
        }
        b.cells = vec![faces];
        let m = b.finish().unwrap();
        assert!(improve::improve(&m, limits, 12, |_| false).folded > 0);
        let done = improve::repair(&m, limits, 12, |_| false);
        assert!(done.changed > 0 && done.folded == 0, "{} still turned over", done.folded);
        let volume = |m: &Mesh| m.geometry().cell_volume;
        assert!((volume(&done.mesh).iter().sum::<f64>() - volume(&m)[0]).abs() < 1e-12);
        assert!(volume(&done.mesh).iter().all(|v| *v > 0.0));
        // A wall that is held, as one that two bodies share, keeps its faces
        let held = improve::repair(&m, limits, 12, |_| true).mesh;
        assert_eq!(held.faces.len() - held.n_internal(), m.faces.len());
        done.mesh
    };
    // A prism over an arrowhead, the ends in two triangles: the middle is outside, a place inside sees all faces
    let dart = [[-1.0, 0.0], [0.0, 0.8], [1.0, 0.0], [0.0, 1.0]];
    let mut faces = vec![vec![3, 1, 0], vec![3, 2, 1], vec![4, 5, 7], vec![5, 6, 7]];
    faces.extend((0..4).map(|k| vec![k, (k + 1) % 4, (k + 1) % 4 + 4, k + 4]));
    mended([0.0, 1.0].iter().flat_map(|z| dart.map(|p| [p[0], p[1], *z])).collect(), faces);
    // A block without two opposite eighths: only the corner where they meet sees all faces
    let mut points: Vec<V3> = vec![];
    let mut faces = vec![];
    let ends = [[-1.3, 0.0, 1.0], [-1.0, 0.0, 1.0], [-1.0, 0.0, 1.0]];
    for axis in 0..3 {
        for side in [-1i32, 1] {
            // On the outside all but one quarter, and that quarter in the middle
            let whole = [[1, 0], [1, -1], [-1, -1], [-1, 1], [0, 1], [0, 0]].to_vec();
            for (level, ring) in [(1, whole), (0, vec![[0, 0], [1, 0], [1, 1], [0, 1]])] {
                let mut face: Vec<u32> = vec![];
                for [u, v] in ring {
                    let mut at = [0; 3];
                    (at[axis], at[(axis + 1) % 3], at[(axis + 2) % 3]) = (level * side, u * side, v * side);
                    let p: V3 = std::array::from_fn(|k| ends[k][(at[k] + 1) as usize]);
                    face.push(points.iter().position(|q| *q == p).unwrap_or_else(|| {
                        points.push(p);
                        points.len() - 1
                    }) as u32);
                }
                // Both look away from the block: towards this side
                if crate::mesh::face_geometry(&points, &face).1[axis] * (side as f64) < 0.0 {
                    face.reverse();
                }
                faces.push(face);
            }
        }
    }
    mended(points, faces);
}

#[test]
fn points_are_not_put_on_each_other() {
    let mut m = block(2);
    let mut x = 1296 * 7919 + 1u64;
    let mut any = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x % 100000) as f64 / 1e5 - 0.5
    };
    for x in m.points.iter_mut().flatten().filter(|x| **x > 1e-9 && **x < 1.0 - 1e-9) {
        *x = 0.5 + 0.98 * any();
    }
    let shortest = |m: &Mesh| {
        let at = |p: u32| m.points[p as usize];
        let edges = m.faces.iter().flat_map(|f| (0..f.len()).map(move |i| (f[i], f[(i + 1) % f.len()])));
        edges.map(|(a, b)| dist(at(a), at(b))).fold(1.0, f64::min)
    };
    assert!(shortest(&m) > 0.03);
    // Cells of a mesh as bad as this are not all mended, but none may shrink to nothing for it
    let done = improve::improve(&m, LIMITS, 12, |_| false).mesh;
    assert!(shortest(&done) > 0.01, "{}", shortest(&done));
}

#[test]
fn what_is_filled_behind_the_surface_is_dropped() {
    // A box with a hole in its middle, and tetrahedra in the hole as well
    let (points, cells, mut shell) = grid_of_tetrahedra(4);
    let hole = |t: &[u32; 4]| mean(t.map(|p| points[p as usize])).iter().all(|x| *x > 0.25 && *x < 0.75);
    let mut count: std::collections::HashMap<[u32; 3], ([u32; 3], usize)> = Default::default();
    for t in cells.iter().filter(|t| hole(t)) {
        for k in 0..4 {
            let f: Vec<u32> = (0..4).filter(|j| *j != k).map(|j| t[j]).collect();
            let mut key = [f[0], f[1], f[2]];
            key.sort_unstable();
            let [a, b, c] = [f[0], f[1], f[2]].map(|p| points[p as usize]);
            // Pointing into the hole, out of what is to be filled
            let into = dot(cross(sub(b, a), sub(c, a)), sub(a, points[t[k] as usize])) < 0.0;
            count.entry(key).or_insert((if into { [f[0], f[1], f[2]] } else { [f[0], f[2], f[1]] }, 0)).1 += 1;
        }
    }
    shell.extend(count.into_values().filter(|x| x.1 == 1).map(|x| x.0));
    let left = cells.iter().filter(|t| !hole(t)).count();
    assert!(left < cells.len());
    let tets = fill::tets::Tets::new(&points, cells, &shell).unwrap();
    assert_eq!(tets.corners.len(), left);
}

#[test]
fn slivers_are_not_cut_into_thousands_of_points() {
    // A rod as CAD systems write one: 1500 strips from end to end, each a fiftieth as wide as the edges wanted
    let n = 1500u32;
    let mut s = Surface { names: vec!["rod".into()], ..Default::default() };
    for i in 0..n {
        let (y, x) = (i as f64 / n as f64 * std::f64::consts::TAU).sin_cos();
        s.points.extend([[x, y, 0.0], [x, y, 40.0]]);
    }
    s.points.extend([[0.0; 3], [0.0, 0.0, 40.0]]);
    for i in 0..n {
        let (a, b) = (2 * i, 2 * ((i + 1) % n));
        s.triangles.extend([[a, b, b + 1], [a, b + 1, a + 1], [2 * n, b, a], [2 * n + 1, a + 1, b + 1]]);
    }
    s.solid = vec![0; s.triangles.len()];
    let tree = Tree::new(&s);
    let mut w = remesh::Work::new(&s, 30.0);
    let lines = w.lines();
    let guide = remesh::Guide::new(&tree, lines, 0.2, |_| 0.2);
    guide.pass(&mut w, &Default::default());
    // Four million before the short edges went between rounds of cutting; points that went are counted here too
    assert!(w.points.len() < 200_000, "{} points", w.points.len());
    let even = remesh::remesh(&s, &wish(0.2)).unwrap();
    assert!((even.volume() / s.volume() - 1.0).abs() < 0.01, "{}", even.volume());
    assert!(even.edges().values().all(|e| e.len() == 2));
}

#[test]
fn splitting_ends_beside_edges_that_have_to_stay() {
    // Layers that grow outwards from a thin rod: the edges of their rim get longer than those wanted beside it
    let (n, across) = (12u32, 8.0);
    let ring = |r: f64| (0..n).map(move |i| (i as f64 / n as f64 * std::f64::consts::TAU).sin_cos()).map(move |(y, x)| [r * x, r * y, 0.0]);
    let mut s = Surface { names: vec!["opening".into()], ..Default::default() };
    s.points.extend(ring(1.0).chain(ring(across)));
    for i in 0..n {
        let j = (i + 1) % n;
        s.triangles.extend([[i, i + n, j + n], [i, j + n, j]]);
    }
    s.solid = vec![0; s.triangles.len()];
    let tree = Tree::new(&s);
    let mut w = remesh::Work::new(&s, 30.0);
    let lines = w.lines();
    let still = (0..n).map(|i| (i.min((i + 1) % n), i.max((i + 1) % n))).collect();
    let guide = remesh::Guide::new(&tree, lines, 0.2, |_| 0.2);
    for _ in 0..3 {
        guide.pass(&mut w, &still);
    }
    assert!(w.points.len() < 60_000, "{} points", w.points.len());
}

#[test]
fn cubes_do_not_halve_for_nothing_along_a_wall_of_large_triangles() {
    // A box five hundred times as large as the one in its middle. Halving down to the small one's size all along the
    // large one's walls takes minutes.
    let mut front = remesh::remesh(&skin(1), &wish(0.25)).unwrap();
    let (n, small) = (front.points.len() as u32, front.clone());
    front.points.extend(small.points.iter().map(|p| p.map(|x| 0.5 + (x - 0.5) / 500.0)));
    front.triangles.extend(small.triangles.iter().map(|t| [t[0] + n, t[2] + n, t[1] + n]));
    front.solid.extend(&small.solid);
    let wish = fill::core::Wish { largest: 0.25, growth: 0.3, rows: 0.5 };
    let core = fill::core::fill(&front, &wish, &Default::default(), None, true, &mut front.points.clone()).unwrap();
    assert!(core.cells > 1000, "{}", core.cells);
}

#[test]
fn cubes_have_a_closed_outside() {
    let s = skin(1);
    for (length, largest) in [(0.12, 0.1), (0.05, 0.2), (0.04, 0.3)] {
        let mut front = remesh::remesh(&s, &wish(length)).unwrap();
        // Finer in one corner, so that cubes of all sizes meet
        for p in &mut front.points {
            *p = p.map(|x| x * (0.4 + 0.6 * x));
        }
        let mut points = front.points.clone();
        let wish = fill::core::Wish { largest, growth: 0.3, rows: 1.0 };
        let core = fill::core::fill(&front, &wish, &Default::default(), None, true, &mut points).unwrap();
        let mut edges: std::collections::HashMap<(u32, u32), i32> = Default::default();
        let mut volume = 0.0;
        for t in &core.triangles {
            let [a, b, c] = t.map(|p| points[p as usize]);
            assert!(norm(cross(sub(b, a), sub(c, a))) > 1e-12, "a triangle without an area");
            volume -= dot(a, cross(b, c)) / 6.0;
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                *edges.entry((a.min(b), a.max(b))).or_default() += if a < b { 1 } else { -1 };
                *edges.entry((a.max(b), a.min(b))).or_default() += 1;
            }
        }
        assert!(edges.iter().all(|((a, b), n)| if a < b { *n == 0 } else { *n == 2 }), "an open edge at {length}");
        assert!(volume > 0.01 && volume < 1.0, "volume {volume}");
    }
}

#[test]
fn work_shared_out_gives_what_one_core_gives() {
    let mut x = 1u64;
    let list: Vec<(u64, u32)> = (0..100_000u32)
        .map(|i| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 50, i)
        })
        .collect();
    let mut sorted = list.clone();
    sorted.sort_unstable();
    let front = remesh::remesh(&skin(1), &wish(0.03)).unwrap();
    assert!(front.triangles.len() > 8192, "{}", front.triangles.len());
    let cubes = || {
        let mut points = front.points.clone();
        let core = fill::core::fill(&front, &fill::core::Wish { largest: 0.2, growth: 0.3, rows: 1.0 }, &Default::default(), None, true, &mut points).unwrap();
        (points, core.triangles, core.inner.sides, core.inner.flat, core.edges)
    };
    let mut seen = vec![];
    for cores in [1, 3] {
        fill::par::use_threads(cores);
        let mut a = list.clone();
        fill::par::sort(&mut a);
        assert!(a == sorted);
        let m = fill::only_surface(&front, &vec!["wall".to_string(); front.names.len()]);
        let g = m.geometry();
        seen.push((cubes(), m.points, m.faces.points, g.cell_centre, g.cell_volume));
    }
    fill::par::use_threads(0);
    assert!(seen[0] == seen[1]);
}

#[test]
fn a_large_tree_finds_what_a_search_of_all_finds() {
    let s = remesh::remesh(&skin(1), &wish(0.03)).unwrap();
    let tree = Tree::new(&s);
    for i in 0..60 {
        let p = [i % 5, i / 5 % 4, i / 20].map(|x| 0.31 * x as f64 - 0.13);
        let to = |t: usize| dist(p, improve::nearest_on(&s.corners(t), p));
        let (t, d) = (0..s.triangles.len()).map(|t| (t as u32, to(t))).min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0))).unwrap();
        // The same whether or not it is known before about how far away it is
        for within in [f64::MAX, 1.000001 * d] {
            let near = tree.nearest(p, within).unwrap();
            assert_eq!((near.0, near.2), (t, d));
        }
        assert!(tree.any_within(p, 1.001 * d) && !tree.any_within(p, 0.999 * d) && tree.nearest(p, 0.999 * d).is_none());
        let inside = p.iter().all(|x| *x > 0.0 && *x < 1.0);
        assert_eq!(tree.winding(p) > 0.5, inside);
    }
}

#[test]
fn tetrahedra_are_read_from_gmsh() {
    // A triangle and the two tetrahedra on both sides of it, the last point being new
    let places: [V3; 5] = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.1, 0.2, -1.0]];
    let mut b = b"$MeshFormat\n4.1 1 8\n\x01\0\0\0\n$EndMeshFormat\n$Nodes\n".to_vec();
    let long = |b: &mut Vec<u8>, list: &[u64]| list.iter().for_each(|x| b.extend(x.to_le_bytes()));
    let ints = |b: &mut Vec<u8>, list: [i32; 3]| list.iter().for_each(|x| b.extend(x.to_le_bytes()));
    long(&mut b, &[2, 5, 3, 9]);
    for (dim, ids, from) in [(2, &[9u64, 4, 5, 3][..], 0), (3, &[7][..], 4)] {
        ints(&mut b, [dim, 1, 0]);
        long(&mut b, &[ids.len() as u64]);
        long(&mut b, ids);
        places[from..from + ids.len()].iter().flatten().for_each(|x| b.extend(x.to_le_bytes()));
    }
    b.extend(b"\n$EndNodes\n$Elements\n");
    long(&mut b, &[2, 3, 1, 3]);
    ints(&mut b, [2, 1, 2]);
    long(&mut b, &[1, 1, 9, 4, 5]);
    ints(&mut b, [3, 1, 4]);
    long(&mut b, &[2, 2, 9, 4, 5, 3, 3, 9, 5, 4, 7]);
    b.extend(b"\n$EndElements\n");
    let mut points = places[..4].to_vec();
    let sent = points.clone();
    assert_eq!(fill::gmsh::read(&b, &mut points, &sent, &[0, 1, 2, 3], 4).unwrap(), [[0, 1, 2, 3], [0, 2, 1, 4]]);
    assert_eq!(points, places);
    // Cut off anywhere it is refused, not read in part
    for n in 0..b.len() - 14 {
        assert!(fill::gmsh::read::<4>(&b[..n], &mut sent.clone(), &sent, &[0, 1, 2, 3], 4).is_none(), "{n}");
    }
}

#[test]
fn layers_have_the_heights_asked_for() {
    let h = layers::heights(5, 0.01, 0.1);
    assert!((h[0] - 0.01).abs() < 1e-12 && (h.iter().sum::<f64>() - 0.1).abs() < 1e-9);
    assert!((h[4] / h[3] - h[1] / h[0]).abs() < 1e-9);
    // Where there is less room than equal heights need, all are alike
    assert_eq!(layers::heights(4, 0.01, 0.02), vec![0.005; 4]);

    let front = remesh::remesh(&skin(1), &wish(0.15)).unwrap();
    let made = layers::grow(&front, &layers::Wish { walls: vec![Some(layers::How { count: 3, first: 0.01, total: 0.04 }); front.names.len()], held: vec![false; front.names.len()] }, None).unwrap();
    let l = made.layers.as_ref().unwrap();
    assert!(l.share.iter().all(|s| *s == 1.0));
    // A box stays a box, smaller by the thickness on every side
    let inner = Surface { points: made.points.clone(), triangles: made.triangles.clone(), solid: vec![0; made.triangles.len()], names: vec!["a".into()] };
    assert!((inner.volume() - 0.92f64.powi(3)).abs() < 2e-3, "volume {}", inner.volume());
}

/// A blade of 37 degrees along its two sharp edges, twisted, in the middle of a box, and how many solids are the blade's.
fn blade() -> (Surface, usize) {
    let mut blade = remesh::remesh(&skin(1), &wish(0.1)).unwrap();
    for p in &mut blade.points {
        let [u, v, z] = p.map(|x| x - 0.5);
        let q = [u + v, 0.33 * (v - u), 1.5 * z];
        *p = turn(q, [0.0, 0.0, 1.0], z);
    }
    for t in &mut blade.triangles {
        t.swap(1, 2);
    }
    let mut room = remesh::remesh(&skin(1), &wish(0.25)).unwrap();
    room.points.iter_mut().for_each(|p| *p = p.map(|x| 8.0 * (x - 0.5)));
    let shift = blade.names.len() as u32;
    room.solid.iter_mut().for_each(|s| *s += shift);
    let mut s = together(&blade, &room);
    s.names.extend(room.names.clone());
    assert!(blade.volume() < 0.0);
    (s, shift as usize)
}

#[test]
fn walls_that_meet_may_have_any_number_of_layers() {
    assert_eq!(layers::heights(1, 0.01, 0.03), vec![0.03]);
    // One layer and none next to four: neither ends the program nor leaves a point without a place
    let s = skin(6);
    let how = |count: usize| Some(layers::How { count, first: 0.004, total: 0.004 * count as f64 });
    let walls: Vec<_> = (0..s.names.len()).map(|i| [how(4), how(1), how(3), None, how(2), how(1)][i % 6]).collect();
    let made = layers::grow(&s, &layers::Wish { held: vec![false; walls.len()], walls }, None).unwrap();
    assert!(made.points.iter().flatten().all(|x| x.is_finite()));
    let front = Surface { points: made.points.clone(), triangles: made.triangles.clone(), solid: vec![0; made.triangles.len()], names: vec!["front".into()] };
    assert!(surface::crossing(&front).is_empty());
    let high = made.layers.unwrap().high();
    assert_eq!((high.iter().min(), high.iter().max()), (Some(&1), Some(&4)));
}

#[test]
fn layers_that_run_out_on_a_flat_wall_are_told_of() {
    // One side of a box in two halves, and layers on one of them
    let mut s = skin(6);
    let side = s.solid[0];
    let own: Vec<usize> = (0..s.triangles.len()).filter(|t| s.solid[*t] == side).collect();
    let n = unit(s.area(own[0]));
    let k = (0..3).find(|k| n[*k].abs() < 0.5).unwrap();
    let at = |s: &Surface, t: usize| s.corners(t).iter().map(|p| p[k]).sum::<f64>();
    let half = own.iter().map(|t| at(&s, *t)).sum::<f64>() / own.len() as f64;
    let new = s.names.len() as u32;
    s.names.push("smooth".into());
    for t in own {
        if at(&s, t) > half {
            s.solid[t] = new;
        }
    }
    let how = Some(layers::How { count: 3, first: 0.004, total: 0.014 });
    let wish = |smooth| {
        let walls = (0..=new).map(|i| if i == side || (i == new && smooth) { how } else { None }).collect();
        layers::Wish { walls, held: vec![false; new as usize + 1] }
    };
    let found = layers::cut_short(&s, &wish(false));
    assert_eq!(found.iter().map(|f| (f.0, f.1)).collect::<Vec<_>>(), vec![(side, new)]);
    assert!(found[0].2 > 0.0);
    assert!(layers::cut_short(&s, &wish(true)).is_empty());
}

#[test]
fn all_solids_are_walls_but_the_ones_named() {
    let mut s = skin(6);
    let how = |s: &Surface, body: &str, shared: &[bool], words: &str| {
        let args = crate::Args::parse(words.split(' ').chain(["--layers", "3", "--first", "0.004"]).map(String::from).collect()).unwrap();
        crate::how_to_fill(body, s, shared, &args)
    };
    let grown = |w: &fill::Wish| w.layers.as_ref().unwrap().walls.iter().map(Option::is_some).collect::<Vec<_>>();
    let alone = [false; 3];
    let named = how(&s, "", &alone, "--walls sides").unwrap();
    let but = how(&s, "", &alone, "--walls-except x0,x1").unwrap();
    assert_eq!((grown(&but), &but.kinds), (grown(&named), &named.kinds));
    assert_eq!(but.kinds, ["patch", "patch", "wall"]);
    // Symmetry planes, bare walls and the sides of a square box have none without being named again
    let but = how(&s, "", &alone, "--walls-except x0 --symmetry x1").unwrap();
    assert_eq!((grown(&but), but.kinds[1].as_str()), (vec![false, false, true], "symmetry"));
    let but = how(&s, "", &alone, "--walls-except x0 --bare x1").unwrap();
    assert_eq!((grown(&but), but.kinds[1].as_str()), (vec![false, false, true], "wall"));
    let but = how(&s, "", &alone, "--walls-except x0 --square x1").unwrap();
    assert_eq!((grown(&but), but.kinds[1].as_str()), (vec![false, false, true], "patch"));
    // A slip of the pen would put layers on an inlet
    assert!(how(&s, "", &alone, "--walls-except x0,x9").is_err());
    assert!(how(&s, "", &alone, "--walls-except x0 --walls sides").is_err());
    // One of several bodies: a solid of this one, of another one, and a whole body
    s.names[2] = "water_to_metal".into();
    let shared = [false, false, true];
    assert_eq!(grown(&how(&s, "water", &shared, "--walls-except water/x0,metal/x1").unwrap()), [false, true, true]);
    assert_eq!(grown(&how(&s, "water", &shared, "--walls-except x0,metal").unwrap()), [false, true, true]);
    let metal = how(&s, "water", &shared, "--walls-except water").unwrap();
    assert!(metal.layers.is_none());
    assert_eq!(metal.kinds, ["patch", "patch", "wall"]);
}

#[test]
fn strict_stops_where_layers_run_out_on_a_flat_wall() {
    // Half of each side of the box is another solid
    let mut s = skin(6);
    s.names.push("smooth".into());
    for t in 0..s.triangles.len() {
        if s.solid[t] == 2 && s.corners(t).iter().map(|p| p[0]).sum::<f64>() > 1.5 {
            s.solid[t] = 3;
        }
    }
    let how = |words: &str| {
        let args = crate::Args::parse(words.split(' ').chain(["--layers", "3", "--first", "0.004"]).map(String::from).collect()).unwrap();
        crate::how_to_fill("", &s, &[false; 4], &args)
    };
    assert!(how("--walls sides").is_ok());
    let said = how("--walls sides --strict").err().unwrap();
    assert!(said.contains("sides") && said.contains("smooth"), "{said}");
    assert!(how("--walls-except x0,x1 --strict").is_ok());
}

#[test]
fn narrow_faces_get_triangles_side_by_side() {
    // A plate one wide and 0.06 thick, with triangles of 0.2
    let mut s = skin(4);
    s.points.iter_mut().for_each(|p| p[2] *= 0.06);
    let made = |across: f64, on: Option<Vec<bool>>| {
        remesh::remesh(&s, &remesh::Wish { across, across_on: on, shortest: 0.001, ..wish(0.2) }).unwrap()
    };
    // The mean area of the triangles on the narrow sides, as the length of an even one, and how many the wide ones have
    let look = |m: &Surface| {
        let narrow = |t: &usize| unit(m.area(*t))[2].abs() < 0.5;
        let (own, wide): (Vec<usize>, Vec<usize>) = (0..m.triangles.len()).partition(narrow);
        let area = own.iter().map(|t| norm(m.area(*t))).sum::<f64>() / own.len() as f64;
        ((area * 2.31).sqrt(), wide.len())
    };
    let (before, after) = (look(&made(0.0, None)), look(&made(3.0, None)));
    assert!(before.0 > 0.05 && (0.012..0.028).contains(&after.0), "{before:?} {after:?}");
    // It grows away from there, so the middle of the plate is not that fine all over
    assert!((after.1 as f64) < 0.5 * 2.0 / (0.433 * 0.02 * 0.02), "{after:?}");
    assert_eq!(look(&made(3.0, Some(vec![false; s.names.len()]))), before);
    // Nothing is narrow on a cube, and what two edges make in a corner is no width
    let cube = |across: f64| remesh::remesh(&skin(4), &remesh::Wish { across, ..wish(0.2) }).unwrap().triangles.len();
    assert_eq!(cube(0.0), cube(3.0));
}

#[test]
fn layers_go_round_sharp_edges() {
    let (s, own) = blade();
    let how = layers::How { count: 5, first: 0.004, total: 0.03 };
    let walls: Vec<_> = (0..s.names.len()).map(|i| (i < own).then_some(how)).collect();
    let made = layers::grow(&s, &layers::Wish { held: vec![false; walls.len()], walls }, None).unwrap();
    let share = &made.layers.as_ref().unwrap().share;
    let cut = share.iter().filter(|s| **s < 1.0).count();
    assert_eq!(cut, 0, "of {}", share.len());
}

#[test]
fn layers_that_end_on_a_sharp_edge_are_not_skewed() {
    // The blade's two ends keep their triangles, so nothing grows from their corners
    let (mut s, own) = blade();
    let end = s.names.len();
    s.names.push("ends".into());
    for t in 0..s.triangles.len() {
        if (s.solid[t] as usize) < own && unit(s.area(t))[2].abs() > 0.99 {
            s.solid[t] = end as u32;
        }
    }
    // Long triangles on both sides of the last bit of the edge
    for p in &mut s.points {
        if p[0].hypot(p[1]) > 0.999 && p[0].hypot(p[1]) < 1.001 && p[2].abs() > 0.5 && p[2].abs() < 0.74 {
            let z = 0.64f64.copysign(p[2]);
            *p = turn([p[0].signum(), 0.0, z], [0.0, 0.0, 1.0], z / 1.5);
        }
    }
    let how = layers::How { count: 12, first: 0.004, total: 0.2 };
    let walls = (0..=end).map(|i| (i < own).then_some(how)).collect();
    let ends = (0..=end).map(|i| i == end).collect();
    let made = layers::grow(&s, &layers::Wish { walls, held: ends }, None).unwrap();
    let l = made.layers.as_ref().unwrap();
    let count = l.columns[0].len() - 1;
    let tets = fill::tets::Tets { corners: vec![], near: vec![] };
    let (mut parts, n) = fill::tetrahedra(&tets, &made, None, false);
    for (j, t) in l.triangles.iter().enumerate() {
        let top = t.map(|c| l.columns[c as usize][count]);
        parts.face(&[top[0], top[2], top[1]], (j * count + count - 1) as u32, fill::assemble::PATCH);
    }
    let patch = |n: &String| Patch { name: n.clone(), kind: "wall".into(), extra: vec![], start: 0, size: 0 };
    let m = parts.finish(made.points.clone(), n, s.names.iter().map(patch).collect());
    let all = quality::measure(&m);
    let skew = all.iter().find(|x| x.name == "skewness").unwrap();
    let bare: Vec<V3> = l.columns.iter().zip(&l.share).filter(|x| *x.1 <= 0.0).map(|x| made.points[x.0[0] as usize]).collect();
    let ends = (0..m.n_internal()).filter(|f| m.faces[*f].iter().any(|p| bare.contains(&m.points[*p as usize])));
    let worst = ends.map(|f| skew.values[f]).fold(0.0, f64::max);
    assert!(worst < 4.0, "{worst}");
}

#[test]
fn layers_too_skewed_on_a_sharp_edge_are_left_out() {
    let (s, own) = blade();
    let how = layers::How { count: 5, first: 0.004, total: 0.03 };
    let walls: Vec<_> = (0..s.names.len()).map(|i| (i < own).then_some(how)).collect();
    let wish = layers::Wish { held: vec![false; walls.len()], walls };
    let tets = fill::tets::Tets { corners: vec![], near: vec![] };
    let mesh = |made: &layers::Front| {
        let l = made.layers.as_ref().unwrap();
        let count = l.columns[0].len() - 1;
        let (mut parts, n) = fill::tetrahedra(&tets, made, None, false);
        for (j, t) in l.triangles.iter().enumerate() {
            let top = t.map(|c| l.columns[c as usize][count]);
            parts.face(&[top[0], top[2], top[1]], (j * count + count - 1) as u32, fill::assemble::PATCH);
        }
        let patch = |n: &String| Patch { name: n.clone(), kind: "wall".into(), extra: vec![], start: 0, size: 0 };
        parts.finish(made.points.clone(), n, s.names.iter().map(patch).collect())
    };
    let first = layers::grow(&s, &wish, None).unwrap();
    let (many, bare) = fill::skewed_layers(&mesh(&first), &first);
    assert!(many > 0 && !bare.is_empty());
    let next = layers::grow_without(&s, &wish, None, &bare).unwrap();
    let share = &next.layers.as_ref().unwrap().share;
    let none = share.iter().filter(|s| **s <= 0.0).count();
    assert!(none >= bare.len() && 2 * none < share.len(), "{none} of {}, {} asked for", share.len(), bare.len());
    let (left, _) = fill::skewed_layers(&mesh(&next), &next);
    assert!(left < many, "{left} of {many}");
}

#[test]
fn folded_triangles_are_mended() {
    let mut s = remesh::remesh(&skin(1), &wish(0.3)).unwrap();
    assert!(folded::folds(&s).is_empty());
    // A point in the middle of a face pulled across one of its neighbours' edges
    let inner = (0..s.points.len()).find(|p| s.points[*p].iter().filter(|x| **x > 0.2 && **x < 0.8).count() == 2).unwrap();
    let t = *s.triangles.iter().find(|t| t.contains(&(inner as u32))).unwrap();
    let far = t.iter().copied().find(|p| *p != inner as u32).unwrap();
    let d = sub(s.points[far as usize], s.points[inner]);
    s.points[inner] = add(s.points[inner], mul(d, 1.4));
    if !folded::folds(&s).is_empty() {
        let (new, left) = folded::unfold(&s);
        assert_eq!(left, 0);
        closed(&new);
    }
}

#[test]
fn a_surface_is_shown_as_the_outside_of_one_cell() {
    let s = remesh::remesh(&skin(1), &wish(0.3)).unwrap();
    let kinds: Vec<String> = s.names.iter().map(|_| "wall".into()).collect();
    let m = fill::only_surface(&s, &kinds);
    assert_eq!((m.n_cells(), m.n_internal(), m.faces.len()), (1, 0, s.triangles.len()));
    assert!((m.geometry().cell_volume[0] - 1.0).abs() < 1e-9);
}

#[test]
fn squares_cover_a_box() {
    let s = quads::squares(&skin(1), &wish(0.1));
    closed(&s);
    assert!((s.volume() - 1.0).abs() < 1e-6, "{}", s.volume());
    let with = quads::pairs(&s, 20.0, 0.8);
    let paired = with.iter().flatten().count();
    assert!(paired as f64 > 0.97 * with.len() as f64, "{paired} of {}", with.len());
    for (t, o) in with.iter().enumerate() {
        assert!(o.map_or(true, |o| with[o as usize] == Some(t as u32) && s.solid[o as usize] == s.solid[t]));
    }
}

#[test]
fn repairs_keep_every_point_in_the_body() {
    // A block whose inner points near one side were pushed about, right up to that side
    let mut m = block(6);
    for (i, p) in m.points.iter_mut().enumerate() {
        if p.iter().all(|x| *x > 1e-9 && *x < 1.0 - 1e-9) {
            let push = |k: usize| ((i * (7 + 6 * k)) % 11) as f64 / 11.0 - 0.5;
            *p = [p[0] * 0.55, p[1] + 0.16 * push(1), p[2] + 0.16 * push(2)];
        }
    }
    let limits = improve::Limits { non_orthogonality: 30.0, skewness: 0.6, pyramid: 0.02, ..improve::Limits::NONE };
    let done = improve::improve(&m, limits, 20, |_| false);
    assert!(done.bad_before > 50 && done.bad_after < done.bad_before / 2, "{} {}", done.bad_before, done.bad_after);
    let g = done.mesh.geometry();
    assert!((g.cell_volume.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    for p in &done.mesh.points {
        assert!(p.iter().all(|x| (-1e-12..=1.0 + 1e-12).contains(x)), "outside at {p:?}");
    }
}

#[test]
fn touching_bodies_share_one_sheet() {
    // A block on part of another's top, the outline of the wall between them with other points on either side
    let quad = |a: V3, b: V3, c: V3, d: V3| vec![[a, b, c], [a, c, d]];
    let cube = |low: V3, high: V3, top: Vec<[V3; 3]>, names: [&str; 2]| {
        let p = |i: usize| [0, 1, 2].map(|k| if i >> k & 1 == 1 { high[k] } else { low[k] });
        let mut s = Surface { names: names.map(String::from).to_vec(), ..Default::default() };
        let mut add = |t: [V3; 3], solid: u32| {
            let n = s.points.len() as u32;
            s.points.extend(t);
            s.triangles.push([n, n + 1, n + 2]);
            s.solid.push(solid);
        };
        for q in [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1]] {
            for t in quad(p(q[0]), p(q[1]), p(q[2]), p(q[3])) {
                add(t, 0);
            }
        }
        for t in top {
            add(t, 1);
        }
        s
    };
    // Both bodies turned so that the wall is each one's last side, the upper one upside down
    let mut low = cube([0.0; 3], [1.0; 3], vec![], ["sides", "low_to_high"]);
    let (a, b, c, d, m) = ([0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0], [0.5, 0.0, 1.0]);
    for t in quad(a, b, c, d) {
        let n = low.points.len() as u32;
        low.points.extend(t);
        low.triangles.push([n, n + 1, n + 2]);
        low.solid.push(1);
    }
    let mut high = cube([0.0; 3], [1.0; 3], vec![[a, m, d], [m, b, c], [m, c, d]], ["sides", "high_to_low"]);
    // Upside down about the wall: z becomes 2 - z, and every triangle turns round
    high.points.iter_mut().for_each(|p| p[2] = 2.0 - p[2]);
    high.triangles.iter_mut().for_each(|t| t.swap(1, 2));
    // Its side at y = 0 has the point as well
    let names = ["low", "high"];
    let weld = |s: &Surface| {
        let mut seen: Vec<V3> = vec![];
        let of: Vec<u32> = s.points.iter().map(|p| seen.iter().position(|q| dist(*p, *q) < 1e-9).unwrap_or_else(|| { seen.push(*p); seen.len() - 1 }) as u32).collect();
        Surface { points: seen, triangles: s.triangles.iter().map(|t| t.map(|p| of[p as usize])).collect(), ..s.clone() }
    };
    let joined = fill::bodies::join(&names, &[weld(&low), weld(&high)], 0.01).unwrap();
    for i in 0..2 {
        let (shell, shared) = joined.shell(i, &names);
        closed(&shell);
        assert!((shell.volume() - 1.0).abs() < 1e-12, "{}", shell.volume());
        assert_eq!(shared.iter().filter(|s| **s).count(), 1);
    }
    let wall = |i: usize| {
        let (shell, shared) = joined.shell(i, &names);
        let own = shell.triangles.iter().zip(&shell.solid).filter(|x| shared[*x.1 as usize]);
        own.map(|(t, _)| { let mut t = *t; t.sort_unstable(); t }).collect::<std::collections::BTreeSet<_>>()
    };
    assert_eq!(wall(0), wall(1));
}

/// A pipe drawn with points along its length, its ends with edges far longer than the wall's. No triangle of the wall may
/// lie flat against an end, and the remeshing has to come to an end.
#[test]
fn longer_edges_on_an_opening_grow_from_its_rim() {
    let (n, rows) = (96u32, 20u32);
    let mut s = Surface { names: ["wall", "inlet", "outlet"].map(String::from).to_vec(), ..Default::default() };
    for k in 0..=rows {
        for i in 0..n {
            let a = std::f64::consts::TAU * i as f64 / n as f64;
            s.points.push([0.01 * a.cos(), 0.01 * a.sin(), 0.08 * k as f64 / rows as f64]);
        }
    }
    let (low, high) = (s.points.len() as u32, s.points.len() as u32 + 1);
    s.points.extend([[0.0; 3], [0.0, 0.0, 0.08]]);
    for i in 0..n {
        let j = (i + 1) % n;
        for k in 0..rows {
            let (a, b, c, d) = (k * n + i, k * n + j, (k + 1) * n + j, (k + 1) * n + i);
            s.triangles.extend([[a, b, c], [a, c, d]]);
            s.solid.extend([0, 0]);
        }
        s.triangles.extend([[low, j, i], [high, rows * n + i, rows * n + j]]);
        s.solid.extend([1, 2]);
    }
    for long in [2e-3, 3e-3, 6e-3] {
        let on = vec![(1, long), (2, long)];
        let wish = remesh::Wish { length: 1e-3, angle: 30.0, turn: 0.0, shortest: 1e-4, gap: 0.25, across: 0.0, across_on: None, passes: 6, on, growth: 0.3, finer: Default::default(), same: None };
        let new = remesh::remesh(&s, &wish).unwrap();
        assert!(new.edges().values().all(|l| l.len() == 2));
        for t in (0..new.triangles.len()).filter(|t| new.solid[*t] == 0) {
            assert!(unit(new.area(t))[2].abs() < 0.3, "{long}: a triangle of the wall faces along the pipe");
        }
        let ends = new.solid.iter().filter(|s| **s > 0).count();
        assert!(ends < 700, "{long}: {ends} triangles on the ends");
    }
}

#[test]
fn every_cell_is_split_at_its_corners() {
    let mut m = block(3);
    m.cell_zones.insert("low".into(), vec![0, 1, 2]);
    m.face_zones.insert("cut".into(), vec![(1, false), (3, true)]);
    let new = multiply::split(&m).unwrap();
    sound(&new, 1.0);
    assert_eq!((new.n_cells(), new.points.len(), new.n_internal()), (27 * 8, 7 * 7 * 7, 3 * 6 * 6 * 5));
    assert_eq!(new.patches.iter().map(|p| p.size).collect::<Vec<_>>(), m.patches.iter().map(|p| p.size * 4).collect::<Vec<_>>());
    assert_eq!((new.cell_zones["low"].len(), new.face_zones["cut"].len()), (24, 8));
    let (before, after) = (m.geometry(), new.geometry());
    // The faces of a zone still point the same way
    for (k, (g, flip)) in new.face_zones["cut"].iter().enumerate() {
        let (f, was) = m.face_zones["cut"][k / 4];
        assert!(*flip == was && dot(before.face_area[f as usize], after.face_area[*g as usize]) > 0.0);
    }

    // Prisms, tetrahedra and what a plane leaves of cubes
    let mut odd = cut::cut(&m, &cut::Plane { point: [0.4, 0.45, 0.52], normal: unit([1.0, 0.7, 0.4]) }, |_| true).unwrap().mesh;
    edit::map_points(&mut odd, |p| add(p, [0.1 * p[1], 0.0, 0.05 * p[0]]));
    let corners = odd.cells().into_iter().map(|c| {
        let mut v: Vec<u32> = c.iter().flat_map(|(f, _)| odd.faces[*f as usize].to_vec()).collect();
        v.sort_unstable();
        v.dedup();
        v.len()
    });
    let two = multiply::split(&multiply::split(&odd).unwrap()).unwrap();
    assert_eq!(multiply::split(&odd).unwrap().n_cells(), corners.sum::<usize>());
    sound(&two, odd.geometry().cell_volume.iter().sum());

    let mut flat = block(2);
    flat.patches[0].kind = "empty".into();
    assert!(multiply::split(&flat).unwrap_err().contains("2D"));
}

/// What is taken out of a mesh to be repaired is a mesh itself, and says where its points were.
#[test]
fn a_part_of_a_mesh_stands_by_itself() {
    let m = block(6);
    let (part, from) = multiply::part_near(&m, &[0]);
    // Three rings round the cell in the corner: four cells each way
    sound(&part, (4.0f64 / 6.0).powi(3));
    assert_eq!((part.n_cells(), part.patches[0].size, part.patches[1].size), (64, 16, 0));
    assert_eq!(part.patches.last().unwrap().size, 48);
    assert!(from.iter().zip(&part.points).all(|(p, at)| m.points[*p as usize] == *at));
}

/// A cell with a dent as deep as its middle: its corners are only right with the middle put elsewhere.
#[test]
fn a_dented_cell_is_split_soundly() {
    let mut m = block(3);
    let p = m.points.iter().position(|p| dist(*p, [1.0 / 3.0; 3]) < 1e-9).unwrap();
    m.points[p] = [0.42; 3];
    let new = multiply::split(&m).unwrap();
    sound(&new, 1.0);
    assert_eq!(new.n_cells(), 216);
}

#[test]
fn split_periodic_sides_still_correspond() {
    let mut m = block(3);
    periodic::pair(&mut m, 0, 1).unwrap();
    let new = multiply::split(&multiply::split(&m).unwrap()).unwrap();
    check_pair(&new, |p| add(p, [1.0, 0.0, 0.0]));
}

/// Half of a block as decomposePar leaves it: the faces it was cut at in the same order for both halves, turned round
/// from the same corner on for the cells on their far side.
fn half(m: &Mesh, me: usize) -> Mesh {
    let g = m.geometry();
    let mine = |c: u32| usize::from(g.cell_centre[c as usize][0] > 0.5) == me;
    let seam = |f: &usize| *f < m.n_internal() && mine(m.owner[*f]) != mine(m.neighbour[*f]);
    let mut b = Builder { points: m.points.clone(), patches: m.patches.clone(), ..Default::default() };
    let entry = |k: &str, v: usize| (k.to_string(), v.to_string());
    let extra = vec![entry("myProcNo", me), entry("neighbProcNo", 1 - me)];
    b.patches.push(Patch { name: format!("procBoundary{me}to{}", 1 - me), kind: "processor".into(), extra, start: 0, size: 0 });
    let outward = |f: usize, out: bool| if out { m.faces[f].to_vec() } else { reversed(&m.faces[f]) };
    let cells = m.cells();
    b.cells = (0..m.n_cells())
        .filter(|c| mine(*c as u32))
        .map(|c| cells[c].iter().map(|(f, out)| outward(*f as usize, *out)).collect())
        .collect();
    for (p, patch) in m.patches.iter().enumerate() {
        (patch.start..patch.start + patch.size).for_each(|f| b.boundary(&m.faces[f], p));
    }
    (0..m.faces.len()).filter(seam).for_each(|f| b.boundary(&m.faces[f], m.patches.len()));
    let mut new = b.finish().unwrap();
    // The builder has an order of its own
    let p = new.patches.last().unwrap().clone();
    let there = |q: &u32| new.points.iter().position(|x| *x == m.points[*q as usize]).unwrap() as u32;
    let want: Vec<Vec<u32>> =
        (0..m.faces.len()).filter(seam).map(|f| outward(f, mine(m.owner[f])).iter().map(there).collect()).collect();
    let owner_of = |w: &Vec<u32>| new.owner[(p.start..p.start + p.size).find(|f| key(&new.faces[*f]) == key(w)).unwrap()];
    let owners: Vec<u32> = want.iter().map(owner_of).collect();
    let at = new.faces.offset[p.start];
    new.faces.points[at..at + want.len() * 4].copy_from_slice(&want.concat());
    new.owner[p.start..].copy_from_slice(&owners);
    new
}

#[test]
fn pieces_split_one_at_a_time_fit() {
    let dir = std::env::temp_dir().join(format!("stokesmesh-pieces-{}", std::process::id()));
    let mut m = block(4);
    edit::map_points(&mut m, |p| add(p, [0.1 * p[1] * p[2], 0.05 * p[0] * p[2], 0.0]));
    for me in 0..2 {
        half(&m, me).write(&dir.join(format!("processor{me}"))).unwrap();
    }
    let limits = crate::check::Limits { non_orthogonality: 70.0, skewness: 4.0, regions: vec![], checkmesh_only: true };
    let wish = multiply::Wish { times: 2, check: Some(&limits), dry: false, as_made: false, format: Format::Binary };
    let mut said = vec![];
    assert_eq!(multiply::multiply(&dir, &dir.join("new"), &wish, &mut |l| said.push(l)).unwrap(), 0, "{said:?}");
    assert!(said.iter().any(|l| l == "All 1 boundaries between pieces match, face by face"), "{said:?}");
    assert!(said.last().unwrap().starts_with("4096 cells in all"), "{said:?}");
    // What was written, in binary, corner for corner
    let two = [0, 1].map(|i| Mesh::read(&dir.join(format!("new/processor{i}"))).unwrap());
    let seam = two.each_ref().map(|m| m.patches.last().unwrap().clone());
    assert_eq!((seam[0].size, seam[1].size), (256, 256));
    for i in 0..256 {
        let (f, g) = (&two[0].faces[seam[0].start + i], &two[1].faces[seam[1].start + i]);
        for j in 0..4 {
            assert!(dist(two[0].points[f[j] as usize], two[1].points[g[(4 - j) % 4] as usize]) < 1e-12, "face {i}");
        }
    }
    // A piece that was not split with the others is found out
    let odd = Mesh::read(&dir.join("processor1")).unwrap();
    odd.write(&dir.join("new/processor1")).unwrap();
    let once = multiply::Wish { times: 0, dry: true, ..wish };
    assert_eq!(multiply::multiply(&dir.join("new"), &dir, &once, &mut |_| ()).unwrap(), 1);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_step_is_closed_without_touching_what_is_near_it() {
    // A block hovers over the lower half of the top, nearer than half the step is high
    let h = 0.04;
    let mut s = stepped(h);
    let n = s.points.len() as u32;
    let (low, high) = ([0.2, 1.0 + 0.3 * h, 0.5], [0.9, 1.5, 1.5]);
    s.points.extend((0..8).map(|i| [0, 1, 2].map(|k| if i >> k & 1 == 0 { low[k] } else { high[k] })));
    for q in [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]] {
        s.triangles.extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]].map(|t: [u32; 3]| t.map(|i| i + n)));
    }
    s.solid = vec![0; s.triangles.len()];
    let whole = |s: &crate::surface::Surface| {
        let c = crate::surface::check(s);
        c.open_edges + c.crowded_edges + c.turned_edges + c.crossings.len() + crate::skin::folds(s).len()
    };
    assert_eq!(whole(&s), 0);
    let (new, said) = crate::pinch::pinch(&s, 0.05, 30.0);
    assert_eq!((whole(&new), said.crossings.len(), said.short, said.thin), (0, 0, 0, 0), "{said:?}");
    assert!((new.volume() - s.volume()).abs() < 4.0 * h);
}

/// A cell squeezed flat between good ones passes checkMesh; the targets see it and the repairs mend it.
#[test]
fn a_squeezed_cell_misses_the_targets() {
    let mut m = block(5);
    // The points at 0.4 nearly up to those at 0.6, inside
    for p in m.points.iter_mut().filter(|p| (p[2] - 0.4).abs() < 1e-9 && p[0] > 0.1 && p[0] < 0.9 && p[1] > 0.1 && p[1] < 0.9) {
        p[2] = 0.5995;
    }
    let missed = |m: &Mesh, name: &str| quality::targets(&quality::measure(m)).into_iter().find(|t| t.name == name).unwrap().missed;
    assert!(missed(&m, "volume ratio") > 0, "{}", quality::against(&quality::targets(&quality::measure(&m))));
    let old = improve::Limits { non_orthogonality: 65.0, skewness: 3.5, pyramid: 1e-5, ..improve::Limits::NONE };
    let new = improve::repair(&m, improve::Limits { quality: 0.15, growth: 50.0, flatness: 0.8, ..old }, 20, |_| true);
    let left = quality::targets(&quality::measure(&new.mesh));
    assert!(left.iter().all(|t| t.missed == 0), "{}", quality::against(&left));
    assert!((new.mesh.geometry().cell_volume.iter().sum::<f64>() - 1.0).abs() < 1e-12);
}

/// The summary that comes with every mesh measures on its own, to be quick, and says the same as all the measures do.
#[test]
fn the_summary_agrees_with_the_measures() {
    for m in [shaken(6, 0.1), shaken(5, 0.45)] {
        let (quick, whole) = (quality::asked(&m), quality::targets(&quality::measure(&m)));
        assert_eq!(quality::against(&quick), quality::against(&whole));
        assert!(quick.iter().zip(&whole).all(|(a, b)| a.missed == b.missed && (a.worst - b.worst).abs() < 1e-9 * b.worst.abs()));
    }
}

/// A round only ever gives a better mesh, and none for one that misses nothing.
#[test]
fn rounds_end_with_a_better_mesh() {
    let long = std::time::Duration::from_secs(100);
    let limits = improve::Limits { non_orthogonality: 65.0, skewness: 3.5, pyramid: 1e-5, quality: 0.15, growth: 50.0, flatness: 0.0, weight: improve::Limits::LITTLE, ..improve::Limits::NONE };
    let m = shaken(6, 0.45);
    let missed = |m: &Mesh| rounds::missed(&quality::asked(m));
    assert!(missed(&m) > 0);
    let new = rounds::go_on(&m, limits, |_| false, rounds::Until::Tries(3), None, long).unwrap();
    assert!(missed(&new) < missed(&m));
    assert!(rounds::go_on(&block(4), limits, |_| false, rounds::Until::Tries(3), None, long).is_none());
}

/// A flat tetrahedron between four others, all corners on the boundary: nothing can move, so its place is filled anew.
#[test]
fn flat_tetrahedra_on_held_walls_are_made_anew() {
    let h = 1e-4;
    let points = vec![[1.0, 0.0, h], [-1.0, 0.0, h], [0.0, 1.0, -h], [0.0, -1.0, -h], [0.0, 0.0, 1.0], [0.0, 0.0, -1.0]];
    let cells = [[0, 1, 2, 3], [0, 1, 2, 4], [0, 1, 3, 4], [2, 3, 0, 5], [2, 3, 1, 5]];
    let mut b = Builder { points: points.clone(), patches: vec![Patch { name: "wall".into(), kind: "wall".into(), extra: vec![], start: 0, size: 0 }], ..Default::default() };
    let mut seen: std::collections::BTreeMap<Vec<u32>, (Vec<u32>, usize)> = Default::default();
    for t in cells {
        let faces: Vec<Vec<u32>> = (0..4)
            .map(|k| {
                let mut f: Vec<u32> = (0..4).filter(|i| *i != k).map(|i| t[i]).collect();
                let [p, q, r, s] = [f[0], f[1], f[2], t[k]].map(|i| points[i as usize]);
                if dot(cross(sub(q, p), sub(r, p)), sub(s, p)) > 0.0 {
                    f.swap(1, 2);
                }
                f
            })
            .collect();
        for f in &faces {
            let mut key = f.clone();
            key.sort_unstable();
            seen.entry(key).or_insert((f.clone(), 0)).1 += 1;
        }
        b.cells.push(faces);
    }
    for (f, _) in seen.into_values().filter(|x| x.1 == 1) {
        b.boundary(&f, 0);
    }
    let m = b.finish().unwrap();
    let limits = improve::Limits { non_orthogonality: 65.0, skewness: 3.5, pyramid: 0.01, quality: 0.15, growth: 50.0, flatness: 0.0, weight: improve::Limits::LITTLE, ..improve::Limits::NONE };
    assert!(improve::improve(&m, limits, 20, |_| true).bad_after > 0);
    let (new, many) = improve::renew_flat(&m, limits).unwrap();
    assert_eq!((many, new.n_cells()), (1, 8));
    assert_eq!(new.faces.len() - new.n_internal(), m.faces.len() - m.n_internal());
    let (old, now) = (m.geometry().cell_volume, new.geometry().cell_volume);
    assert!((old.iter().sum::<f64>() - now.iter().sum::<f64>()).abs() < 1e-12);
    assert!(now.iter().all(|v| *v > 0.1));
    assert!(improve::renew_flat(&new, limits).is_none());
}

#[test]
fn a_cell_far_to_the_side_of_its_face_is_cut_in_two() {
    // Two tetrahedra joined at 1 2 3, of which the first has a small face on the wall
    let points = vec![[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [-10.0, -1.0, 2.0], [-24.0, 0.0, 8.0]];
    let mut parts = fill::assemble::Parts::default();
    for f in [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 4], [1, 4, 3], [2, 3, 4]] {
        parts.face(&f, 0, fill::assemble::PATCH);
    }
    let wall = Patch { name: "wall".into(), kind: "wall".into(), extra: vec![], start: 0, size: 0 };
    let mesh = parts.finish(points, 1, vec![wall]);
    let worst = |m: &Mesh| quality::measure(m).iter().find(|x| x.name == "skewness").unwrap().values.iter().copied().fold(0.0, f64::max);
    assert!(worst(&mesh) > 4.0, "{}", worst(&mesh));
    let limits = improve::Limits { non_orthogonality: 65.0, skewness: 3.5, pyramid: 1e-5, quality: 0.05, growth: 50.0, flatness: 0.8, weight: improve::Limits::LITTLE, ..improve::Limits::NONE };
    // Neither half is much of a cell: with a higher quality asked for the one that is skewed would stay
    // The wall is held, or two of its faces would be made one, which also does
    let done = improve::repair(&mesh, limits, 12, |_| true);
    let volume = |m: &Mesh| m.geometry().cell_volume.iter().sum::<f64>();
    assert_eq!((done.mesh.n_cells(), done.mesh.points.len(), done.mesh.faces.len()), (2, 5, 7));
    assert!(worst(&done.mesh) < 3.5, "{}", worst(&done.mesh));
    assert!((volume(&done.mesh) - volume(&mesh)).abs() < 1e-9 * volume(&mesh));
    assert!(done.stuck.is_empty() && done.folded == 0);
}

/// Every other triangle of two touching blocks is written the wrong way round: no fold, and the same mesh as without.
#[test]
fn bodies_with_mixed_up_triangles_are_filled() {
    let case = std::env::temp_dir().join(format!("stokesmesh-mixed-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&case);
    std::fs::create_dir_all(case.join("constant/geometry")).unwrap();
    let block = |up: f64, wall: &str| {
        let mut s = skin(4);
        s.names = vec!["sides".into(), wall.into()];
        for t in 0..s.triangles.len() {
            let z = mean(s.corners(t))[2];
            s.solid[t] = u32::from((z - (1.0 - up)).abs() < 1e-9);
        }
        s.points.iter_mut().for_each(|p| p[2] += up);
        s
    };
    let bodies = [("low", block(0.0, "low_to_high")), ("high", block(1.0, "high_to_low"))];
    for (name, body) in &bodies {
        let mut mixed = body.clone();
        for t in (0..mixed.triangles.len()).step_by(2) {
            mixed.triangles[t].swap(1, 2);
        }
        assert!(surface::check(&mixed).turned_edges > 0);
        assert_eq!(crate::skin::folds(&mixed).len(), 0, "{name}");
        assert!(fill::closed(&mixed).unwrap_err().contains("different ways"));
        mixed.write(&case.join(format!("constant/geometry/body_{name}.stl"))).unwrap();
    }
    let order = |names: Vec<&'static str>| fill::bodies::Order {
        names,
        triangles: crate::remesh::Wish {
            length: 0.25, angle: 30.0, turn: 0.0, shortest: 0.025, gap: 0.25, across: 0.0, across_on: None, passes: 2, on: vec![],
            growth: 0.3, finer: Default::default(), same: None,
        },
        on: vec![],
        finer: vec![],
        only_surface: true,
        known: vec![],
    };
    let wish = |_: &str, s: &Surface, _: &[bool]| Ok(fill::Wish {
        with: fill::With::Tetrahedra, layers: None, quads: false, gmsh: "gmsh".into(), filler: fill::space::Filler::Own,
        kinds: vec!["wall".into(); s.names.len()], shared: vec![false; s.names.len()],
        core: fill::core::Wish { largest: 0.25, growth: 0.3, rows: 1.0 }, finer: Default::default(), square: vec![], repair: None, same: None,
    });
    let said = fill::bodies::mesh(&case, &order(vec!["low", "high"]), wish).unwrap();
    assert!(said.contains("low: ") && said.contains("turned round") && !said.contains("folded"), "{said}");
    // A hole is said with the name of its body
    let mut torn = bodies[1].1.clone();
    torn.triangles.pop();
    torn.solid.pop();
    torn.write(&case.join("constant/geometry/body_high.stl")).unwrap();
    let why = fill::bodies::mesh(&case, &order(vec!["low", "high"]), wish).unwrap_err();
    assert!(why.contains("high is not closed"), "{why}");
    std::fs::remove_dir_all(&case).unwrap();
}

/// A wall with an opening close opposite, half a triangle away: the lengths of the triangles alone must not say that some
/// points have layers and others next to them none.
#[test]
fn a_narrow_slot_has_layers_at_every_point_of_its_wall() {
    let mut s = skin(1);
    let low: Vec<bool> = (0..s.triangles.len()).map(|t| mean(s.corners(t))[1] < 1e-9).collect();
    s.names = vec!["open".into(), "wall".into()];
    s.solid = low.iter().map(|l| u32::from(*l)).collect();
    s.points.iter_mut().for_each(|p| *p = [4.0 * p[0], 0.1 * p[1], 3.0 * p[2]]);
    let fine = remesh::remesh(&s, &wish(0.18)).unwrap();
    let how = fill::layers::How { count: 10, first: 0.0037, total: 0.0751 };
    let layers = fill::layers::Wish { walls: vec![None, Some(how)], held: vec![false; 2] };
    let front = fill::layers::grow(&fine, &layers, None).unwrap();
    let share = front.layers.unwrap().share;
    assert!(share.len() > 300 && share.iter().all(|x| *x > 0.3), "{} of {} are bare, the least {:.3}", share.iter().filter(|x| **x <= 0.0).count(), share.len(), share.iter().copied().fold(1.0, f64::min));
}
