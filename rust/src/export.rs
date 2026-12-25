//! Writing meshes for other programs.

use crate::build::outward;
use crate::convert::standard;
use crate::hdf5::{cgns, Data, Node};
use crate::mesh::*;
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

/// Fluent's ASCII mesh format. Polyhedra are allowed.
pub fn fluent(mesh: &Mesh) -> String {
    let (np, nf, nc) = (mesh.points.len(), mesh.faces.len(), mesh.n_cells());
    let mut s = format!("(0 \"Written by StokesMesh\")\n(2 3)\n(10 (0 1 {np:x} 0 3))\n(12 (0 1 {nc:x} 0 0))\n(13 (0 1 {nf:x} 0 0))\n");
    let _ = writeln!(s, "(10 (1 1 {np:x} 1 3)(");
    for p in &mesh.points {
        let _ = writeln!(s, "{:.16e} {:.16e} {:.16e}", p[0], p[1], p[2]);
    }
    s.push_str("))\n");
    let shapes: Vec<u8> = mesh
        .cells()
        .iter()
        .map(|c| match standard(&outward(mesh, c)) {
            Some("tetrahedron") => 2,
            Some("hexahedron") => 4,
            Some("pyramid") => 5,
            Some("prism") => 6,
            _ => 7,
        })
        .collect();
    let _ = writeln!(s, "(12 (2 1 {nc:x} 1 0)(");
    for line in shapes.chunks(40) {
        for x in line {
            let _ = write!(s, "{x} ");
        }
        s.push('\n');
    }
    s.push_str("))\n");
    let mut section = |zone: usize, from: usize, to: usize, kind: usize| {
        if from == to {
            return;
        }
        let _ = writeln!(s, "(13 ({zone:x} {:x} {to:x} {kind:x} 5)(", from + 1);
        for i in from..to {
            let f = &mesh.faces[i];
            let _ = write!(s, "{:x}", f.len());
            // Fluent has the face turn the other way
            for p in f.iter().rev() {
                let _ = write!(s, " {:x}", p + 1);
            }
            let other = mesh.neighbour.get(i).map_or(0, |n| n + 1);
            let _ = writeln!(s, " {:x} {other:x}", mesh.owner[i] + 1);
        }
        s.push_str("))\n");
    };
    section(3, 0, mesh.n_internal(), 2);
    let kinds: Vec<(usize, &str)> = mesh
        .patches
        .iter()
        .map(|p| {
            let name = p.name.to_lowercase();
            if p.kind.starts_with("symmetry") {
                (7, "symmetry")
            } else if p.kind == "wall" {
                (3, "wall")
            } else if name.contains("inlet") {
                (10, "velocity-inlet")
            } else if name.contains("outlet") {
                (5, "pressure-outlet")
            } else {
                (3, "wall")
            }
        })
        .collect();
    for (i, p) in mesh.patches.iter().enumerate() {
        section(4 + i, p.start, p.start + p.size, kinds[i].0);
    }
    s.push_str("(45 (2 fluid fluid)())\n(45 (3 interior interior)())\n");
    for (i, p) in mesh.patches.iter().enumerate() {
        let _ = writeln!(s, "(45 ({} {} {})())", 4 + i, kinds[i].1, p.name);
    }
    s
}

/// A CGNS file with polyhedral cells, which every CGNS reader since version 4 knows.
pub fn cgns_file(mesh: &Mesh) -> Result<Vec<u8>> {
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
    let zone = Node::new("Zone", "Zone_t", Data::I32(vec![np, nc, 0], vec![3, 1])).with(vec![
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
    cgns(&[
        Node::new("CGNSLibraryVersion", "CGNSLibraryVersion_t", Data::F32(vec![4.0])),
        Node::new("Base", "CGNSBase_t", list(vec![3, 3])).with(vec![zone]),
    ])
}
