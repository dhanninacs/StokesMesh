//! Meshes small enough to work out by hand.

use crate::build::*;
use crate::mesh::*;
use crate::vec3::*;
use crate::{convert, edit, export, quality};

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
