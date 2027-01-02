//! Writing meshes for other programs.

use crate::build::outward;
use crate::convert::standard;
use crate::hdf5::{cgns, Data, Node};
use crate::mesh::*;
use std::collections::BTreeMap;
use std::fmt::Write as _;

/// Corners of a standard cell in the order VTK, CGNS and SU2 share, with VTK's number for the shape.
pub fn corners(faces: &[Vec<u32>]) -> Option<(u8, Vec<u32>)> {
    let shape = standard(faces)?;
    let base = match shape {
        "pyramid" => faces.iter().find(|f| f.len() == 4),
        "prism" => faces.iter().find(|f| f.len() == 3),
        _ => faces.first(),
    }?;
    // The base seen from inside the cell
    let mut out: Vec<u32> = base.iter().rev().copied().collect();
    // The other end of the edge that leaves a base point upwards
    let above = |p: u32| {
        faces.iter().filter(|f| f.contains(&p)).flat_map(|f| {
            let i = f.iter().position(|q| *q == p).unwrap();
            [f[(i + 1) % f.len()], f[(i + f.len() - 1) % f.len()]]
        })
        .find(|q| !base.contains(q))
    };
    match shape {
        "tetrahedron" | "pyramid" => out.push(above(out[0])?),
        _ => {
            for i in 0..base.len() {
                out.push(above(out[i])?);
            }
        }
    }
    Some((
        match shape {
            "tetrahedron" => 10,
            "hexahedron" => 12,
            "prism" => 13,
            _ => 14,
        },
        out,
    ))
}

pub fn su2(mesh: &Mesh) -> Result<String> {
    let mut s = format!("NDIME= 3\nNELEM= {}\n", mesh.n_cells());
    for (c, cell) in mesh.cells().iter().enumerate() {
        let (kind, points) = corners(&outward(mesh, cell)).ok_or(
            "SU2 only knows tetrahedra, pyramids, prisms and hexahedra. Convert the mesh with --standard-shapes first",
        )?;
        let _ = write!(s, "{kind}");
        for p in points {
            let _ = write!(s, " {p}");
        }
        let _ = writeln!(s, " {c}");
    }
    let _ = writeln!(s, "NPOIN= {}", mesh.points.len());
    for (i, p) in mesh.points.iter().enumerate() {
        let _ = writeln!(s, "{} {} {} {i}", p[0], p[1], p[2]);
    }
    let _ = writeln!(s, "NMARK= {}", mesh.patches.len());
    for p in &mesh.patches {
        let _ = writeln!(s, "MARKER_TAG= {}\nMARKER_ELEMS= {}", p.name, p.size);
        for f in p.start..p.start + p.size {
            let f = &mesh.faces[f];
            let _ = write!(s, "{}", if f.len() == 3 { 5 } else { 9 });
            for q in f {
                let _ = write!(s, " {q}");
            }
            s.push('\n');
        }
    }
    Ok(s)
}

/// Whether a body by this name is metal and not fluid, where nobody says.
fn solid_by_name(name: &str) -> bool {
    let name = name.to_lowercase();
    name.split(|c: char| !c.is_alphabetic()).any(|w| w == "solid" || w == "metal")
}

/// Whether a cell zone is solid: one of those named, or where none are, by its name.
fn is_solid(name: &str, solids: Option<&[&str]>) -> bool {
    solids.map_or_else(|| solid_by_name(name), |s| s.contains(&name))
}

fn known_zones(mesh: &Mesh, solids: Option<&[&str]>) -> Result<()> {
    let held = |name: &str| mesh.cell_zones.get(name).is_some_and(|cells| !cells.is_empty());
    let Some(wrong) = solids.into_iter().flatten().find(|s| !held(s)) else { return Ok(()) };
    let names: Vec<&str> = mesh.cell_zones.iter().filter(|z| !z.1.is_empty()).map(|z| z.0.as_str()).collect();
    Err(format!("no cell zone is called {wrong}; there are: {}", names.join(", ")))
}

/// Fluent's ASCII mesh format. Polyhedra are allowed. Every cell zone becomes one of Fluent's, fluid or solid, and the
/// faces between a solid and another zone a wall with a cell on both sides, which Fluent couples when it reads the file.
/// A patch on several zones is written once for each, as Fluent wants it. `solids` names the solid zones; without it
/// their names tell.
pub fn fluent(mesh: &Mesh, solids: Option<&[&str]>) -> Result<String> {
    let (np, nf, nc) = (mesh.points.len(), mesh.faces.len(), mesh.n_cells());
    // The bodies: each cell's, and those in none as one more
    let mut names: Vec<&str> = mesh.cell_zones.iter().filter(|z| !z.1.is_empty()).map(|z| z.0.as_str()).collect();
    known_zones(mesh, solids)?;
    let none = names.len();
    let mut body = vec![none; nc];
    for (i, name) in names.iter().enumerate() {
        for c in &mesh.cell_zones[*name] {
            if std::mem::replace(&mut body[*c as usize], i) != none {
                return Err(format!("cell {c} is in two cell zones, which Fluent has no way to say"));
            }
        }
    }
    if body.contains(&none) {
        names.push(if names.contains(&"fluid") { "rest" } else { "fluid" });
    }
    let solid: Vec<bool> = names.iter().map(|n| is_solid(n, solids)).collect();

    // Fluent has the cells of a zone in one run
    let mut order: Vec<u32> = (0..nc as u32).collect();
    order.sort_by_key(|c| body[*c as usize]);
    let mut number = vec![0; nc];
    for (new, old) in order.iter().enumerate() {
        number[*old as usize] = new + 1;
    }

    let mut s = format!("(0 \"Written by StokesMesh\")\n(2 3)\n(10 (0 1 {np:x} 0 3))\n(12 (0 1 {nc:x} 0 0))\n(13 (0 1 {nf:x} 0 0))\n");
    let _ = writeln!(s, "(10 (1 1 {np:x} 1 3)(");
    for p in &mesh.points {
        let _ = writeln!(s, "{:.16e} {:.16e} {:.16e}", p[0], p[1], p[2]);
    }
    s.push_str("))\n");
    let cells = mesh.cells();
    let mixed = crate::solver::polyhedral(mesh);
    let shape = |c: u32| match standard(&outward(mesh, &cells[c as usize])) {
        Some("hexahedron") => 4,
        // Among polyhedra Fluent has these as polyhedra as well, and rates them as such
        _ if mixed => 7,
        Some("tetrahedron") => 2,
        Some("pyramid") => 5,
        Some("prism") => 6,
        _ => 7,
    };
    // What every zone is called, for the end of the file
    let mut said: Vec<(&str, String)> = vec![];
    let (mut zone, mut first) = (2, 0);
    for (i, name) in names.iter().enumerate() {
        let size = order[first..].iter().take_while(|c| body[**c as usize] == i).count();
        let _ = writeln!(s, "(12 ({zone:x} {:x} {:x} {:x} 0)(", first + 1, first + size, if solid[i] { 17 } else { 1 });
        for line in order[first..first + size].chunks(40) {
            for c in line {
                let _ = write!(s, "{} ", shape(*c));
            }
            s.push('\n');
        }
        s.push_str("))\n");
        said.push((if solid[i] { "solid" } else { "fluid" }, name.to_string()));
        (zone, first) = (zone + 1, first + size);
    }

    // The faces that go together: inside a body, between two of them, and each patch by the body it is on
    let mut groups: Vec<(usize, &str, String, Vec<u32>)> = vec![];
    let mut between: BTreeMap<(usize, usize), Vec<u32>> = BTreeMap::new();
    for f in 0..mesh.n_internal() {
        let (a, b) = (body[mesh.owner[f] as usize], body[mesh.neighbour[f] as usize]);
        between.entry((a.min(b), a.max(b))).or_default().push(f as u32);
    }
    for ((a, b), faces) in between {
        if a == b {
            let name = if names.len() == 1 { "interior".into() } else { format!("interior-{}", names[a]) };
            groups.push((2, "interior", name, faces));
            continue;
        }
        // Meshes in several bodies name what lies between them by a patch without faces
        let ways = [format!("{}_to_{}", names[a], names[b]), format!("{}_to_{}", names[b], names[a])];
        let fluid_first = if solid[a] && !solid[b] { &ways[1] } else { &ways[0] };
        let name = mesh.patches.iter().find(|p| p.size == 0 && ways.contains(&p.name)).map_or(fluid_first, |p| &p.name);
        let (kind, word) = if solid[a] || solid[b] { (3, "wall") } else { (2, "interior") };
        groups.push((kind, word, name.clone(), faces));
    }
    for p in mesh.patches.iter().filter(|p| p.size > 0) {
        let name = p.name.to_lowercase();
        let (kind, word) = if p.kind.starts_with("symmetry") {
            (7, "symmetry")
        } else if p.kind == "wall" {
            (3, "wall")
        } else if name.contains("inlet") {
            (10, "velocity-inlet")
        } else if name.contains("outlet") {
            (5, "pressure-outlet")
        } else if name.split(|c: char| !c.is_alphabetic()).any(|w| w == "sym" || w == "symmetry") {
            (7, "symmetry")
        } else {
            (3, "wall")
        };
        let mut on: BTreeMap<usize, Vec<u32>> = BTreeMap::new();
        for f in p.start..p.start + p.size {
            on.entry(body[mesh.owner[f] as usize]).or_default().push(f as u32);
        }
        let several = on.len() > 1;
        for (b, faces) in on {
            // Nothing flows through metal
            let (kind, word) = if solid[b] && matches!(kind, 5 | 10) { (3, "wall") } else { (kind, word) };
            groups.push((kind, word, if several { format!("{}-{}", p.name, names[b]) } else { p.name.clone() }, faces));
        }
    }
    let mut first = 1;
    for (kind, word, name, faces) in groups {
        let _ = writeln!(s, "(13 ({zone:x} {first:x} {:x} {kind:x} 5)(", first + faces.len() - 1);
        for i in &faces {
            let i = *i as usize;
            let f = &mesh.faces[i];
            let _ = write!(s, "{:x}", f.len());
            // Fluent has the face turn the other way
            for p in f.iter().rev() {
                let _ = write!(s, " {:x}", p + 1);
            }
            let other = mesh.neighbour.get(i).map_or(0, |n| number[*n as usize]);
            let _ = writeln!(s, " {:x} {other:x}", number[mesh.owner[i] as usize]);
        }
        s.push_str("))\n");
        said.push((word, name));
        (zone, first) = (zone + 1, first + faces.len());
    }
    for (i, (word, name)) in said.iter().enumerate() {
        let _ = writeln!(s, "(45 ({} {word} {name})())", 2 + i);
    }
    Ok(s)
}

/// A CGNS file with polyhedral cells, which every CGNS reader since version 4 knows. The cells of every body are a
/// `ZoneSubRegion_t` with its name: one zone keeps the faces between two bodies, which zones of their own would double.
/// The format has no word for a solid, so a `Descriptor_t` called `Kind` says `solid` or `fluid`, chosen as for Fluent.
pub fn cgns_file(mesh: &Mesh, solids: Option<&[&str]>) -> Result<Vec<u8>> {
    known_zones(mesh, solids)?;
    let (np, nf, nc) = (mesh.points.len() as i32, mesh.faces.len() as i32, mesh.n_cells() as i32);
    let list = |v: Vec<i32>| {
        let n = v.len();
        Data::I32(v, vec![n])
    };
    let axis = |k: usize| Data::F64(mesh.points.iter().map(|p| p[k]).collect());
    let mut parents = vec![0; 2 * nf as usize];
    for (i, c) in mesh.owner.iter().enumerate() {
        parents[i] = nf + 1 + *c as i32;
    }
    for (i, c) in mesh.neighbour.iter().enumerate() {
        parents[nf as usize + i] = nf + 1 + *c as i32;
    }
    let (mut start, mut signed) = (vec![0], vec![]);
    for cell in mesh.cells() {
        signed.extend(cell.iter().map(|(f, out)| if *out { *f as i32 + 1 } else { -(*f as i32 + 1) }));
        start.push(signed.len() as i32);
    }
    let range = |a: i32, b: i32| Node::new("ElementRange", "IndexRange_t", list(vec![a, b]));
    let bcs = mesh
        .patches
        .iter()
        .filter(|p| p.size > 0)
        .map(|p| {
            let name = p.name.to_lowercase();
            let kind = if p.kind.starts_with("symmetry") {
                "BCSymmetryPlane"
            } else if name.contains("inlet") {
                "BCInflow"
            } else if name.contains("outlet") {
                "BCOutflow"
            } else {
                "BCWall"
            };
            let (a, b) = (p.start as i32 + 1, (p.start + p.size) as i32);
            Node::new(p.name.chars().take(32).collect::<String>(), "BC_t", Data::Text(kind.into())).with(vec![
                Node::new("PointRange", "IndexRange_t", Data::I32(vec![a, b], vec![2, 1])),
                Node::new("GridLocation", "GridLocation_t", Data::Text("FaceCenter".into())),
            ])
        })
        .collect();
    let bodies = mesh.cell_zones.iter().filter(|z| !z.1.is_empty()).map(|(name, cells)| {
        let held = Data::I32(cells.iter().map(|c| nf + 1 + *c as i32).collect(), vec![1, cells.len()]);
        Node::new(name.as_str(), "ZoneSubRegion_t", list(vec![3])).with(vec![
            Node::new("PointList", "IndexArray_t", held),
            Node::new("GridLocation", "GridLocation_t", Data::Text("CellCenter".into())),
            Node::new("Kind", "Descriptor_t", Data::Text(if is_solid(name, solids) { "solid" } else { "fluid" }.into())),
        ])
    });
    let mut zone = Node::new("Zone", "Zone_t", Data::I32(vec![np, nc, 0], vec![3, 1])).with(vec![
        Node::new("ZoneType", "ZoneType_t", Data::Text("Unstructured".into())),
        Node::new("GridCoordinates", "GridCoordinates_t", Data::None).with(vec![
            Node::new("CoordinateX", "DataArray_t", axis(0)),
            Node::new("CoordinateY", "DataArray_t", axis(1)),
            Node::new("CoordinateZ", "DataArray_t", axis(2)),
        ]),
        Node::new("Faces", "Elements_t", list(vec![22, 0])).with(vec![
            range(1, nf),
            Node::new("ElementStartOffset", "DataArray_t", list(mesh.faces.offset.iter().map(|x| *x as i32).collect())),
            Node::new("ElementConnectivity", "DataArray_t", list(mesh.faces.points.iter().map(|p| *p as i32 + 1).collect())),
            Node::new("ParentElements", "DataArray_t", Data::I32(parents, vec![2, nf as usize])),
        ]),
        Node::new("Cells", "Elements_t", list(vec![23, 0])).with(vec![
            range(nf + 1, nf + nc),
            Node::new("ElementStartOffset", "DataArray_t", list(start)),
            Node::new("ElementConnectivity", "DataArray_t", list(signed)),
        ]),
        Node::new("ZoneBC", "ZoneBC_t", Data::None).with(bcs),
    ]);
    for mut body in bodies.collect::<Vec<_>>() {
        // A name holds 32 letters, and may not be that of another part of the zone
        let whole: Vec<char> = body.name.chars().collect();
        body.name = whole.iter().take(32).collect();
        for n in 2.. {
            if zone.children.iter().all(|c| c.name != body.name) {
                break;
            }
            body.name = whole.iter().take(28).collect::<String>() + &format!("_{n}");
        }
        zone.children.push(body);
    }
    cgns(&[
        Node::new("CGNSLibraryVersion", "CGNSLibraryVersion_t", Data::F32(vec![4.0])),
        Node::new("Base", "CGNSBase_t", list(vec![3, 3])).with(vec![zone]),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::block;
    use crate::vec3::V3;

    /// A box whose upper half is metal, with the empty patch that a mesh of several bodies has for what is between.
    fn two_bodies() -> Mesh {
        let mut m = block(4);
        let upper = |c: &V3| c[2] > 0.5;
        let middles = m.geometry().cell_centre;
        for (name, up) in [("water", false), ("fin-metal", true)] {
            m.cell_zones.insert(name.into(), (0..64).filter(|c| upper(&middles[*c as usize]) == up).collect());
        }
        m.patches[0].name = "inlet".into();
        m.patches[1].name = "outlet".into();
        m.patches.push(Patch { name: "water_to_fin-metal".into(), kind: "wall".into(), extra: vec![], start: m.faces.len(), size: 0 });
        m
    }

    /// The kinds and names at the end of the file.
    fn zones(text: &str) -> Vec<String> {
        text.lines().filter_map(|l| l.strip_prefix("(45 (")).map(|l| l.split(' ').skip(1).collect::<Vec<_>>().join(" ").trim_end_matches(")())").to_string()).collect()
    }

    #[test]
    fn fluent_gets_every_body_by_its_name() {
        let text = fluent(&two_bodies(), None).unwrap();
        let zones = zones(&text);
        for want in [
            "solid fin-metal", "fluid water", "interior interior-water", "interior interior-fin-metal", "wall water_to_fin-metal",
            "velocity-inlet inlet-water", "wall inlet-fin-metal", "pressure-outlet outlet-water", "wall outlet-fin-metal",
        ] {
            assert!(zones.iter().any(|z| z == want), "{want} is not among {zones:?}");
        }
        // The wall between the two has a cell on both sides: 16 faces, all of kind 3, none on the outside
        let at = text.lines().position(|l| l.starts_with("(13 (") && l.contains(" 3 5)(") && !l.contains("(13 (0")).unwrap();
        let faces: Vec<&str> = text.lines().skip(at + 1).take_while(|l| !l.starts_with(')')).collect();
        assert_eq!(faces.len(), 16);
        assert!(faces.iter().all(|f| !f.ends_with(" 0")));
    }

    #[test]
    fn cgns_gets_the_cells_of_every_body() {
        let count = |file: &[u8], word: &str| file.windows(word.len()).filter(|w| *w == word.as_bytes()).count();
        let mut m = two_bodies();
        let file = cgns_file(&m, None).unwrap();
        assert_eq!(count(&file, "ZoneSubRegion_t"), 2);
        assert_eq!((count(&file, "solid"), count(&file, "fluid")), (1, 1));
        assert_eq!(count(&cgns_file(&m, Some(&["water", "fin-metal"])).unwrap(), "solid"), 2);
        assert!(cgns_file(&m, Some(&["ice"])).unwrap_err().contains("ice"));
        assert!(count(&file, "fin-metal") > 0 && count(&file, "water") > 0);
        // A body called like a part of the zone, and two whose first 32 letters are one
        let cells = m.cell_zones.remove("water").unwrap();
        for name in ["Cells", "a_body_with_a_name_longer_than_32_x", "a_body_with_a_name_longer_than_32_y"] {
            m.cell_zones.insert(name.into(), cells.clone());
        }
        let file = cgns_file(&m, None).unwrap();
        assert_eq!(count(&file, "ZoneSubRegion_t"), 4);
        assert!(count(&file, "Cells_2") > 0 && count(&file, "a_body_with_a_name_longer_th_2") > 0);
        m.cell_zones.clear();
        assert_eq!(count(&cgns_file(&m, None).unwrap(), "ZoneSubRegion_t"), 0);
    }

    #[test]
    fn solids_can_be_named() {
        let m = two_bodies();
        let text = fluent(&m, Some(&["water"])).unwrap();
        assert!(zones(&text).contains(&"solid water".to_string()) && zones(&text).contains(&"fluid fin-metal".to_string()));
        assert!(fluent(&m, Some(&["ice"])).unwrap_err().contains("ice"));
        let mut twice = m;
        twice.cell_zones.get_mut("water").unwrap().push(63);
        twice.cell_zones.get_mut("fin-metal").unwrap().push(63);
        assert!(fluent(&twice, None).unwrap_err().contains("two cell zones"));
    }
}
