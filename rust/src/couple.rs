//! Bodies meshed one at a time, then coupled across the walls they share.
//!
//! A patch named `a_to_b` in region `a` and `b_to_a` in region `b` are the two sides of one wall. Their faces need
//! not match: OpenFOAM's `mappedWall` works out the shares between them (`method intersection`).

use crate::build::{outward, Builder};
use crate::edit;
use crate::improve::{mend, Limits};
use crate::fill::par;
use crate::mesh::{face_geometry, Mesh, Result};
use crate::vec3::*;
use std::fs;
use std::path::{Path, PathBuf};

/// The two sides may differ in area by this share: a curved wall has slightly different facets on each.
const AREA: f64 = 0.05;

pub fn region(case: &Path, name: &str) -> Result<PathBuf> {
    let good = name.starts_with(|c: char| c.is_ascii_alphabetic()) && name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
    if !good || name == "polyMesh" || name == "geometry" {
        return Err(format!("{name:?} cannot be the name of a region"));
    }
    Ok(case.join("constant").join(name))
}

fn gone(path: &Path) -> Result<()> {
    if path.exists() {
        fs::remove_dir_all(path).map_err(|e| format!("Cannot replace {}: {e}", path.display()))?;
    }
    Ok(())
}

/// Make one region's `system/<name>/meshDict` the case's, and its surface `constant/geometry/body_<name>.stl` the
/// `domain.stl` beside it, and clear the mesh before it.
pub fn start(case: &Path, name: &str) -> Result<()> {
    region(case, name)?;
    let from = case.join("system").join(name).join("meshDict");
    fs::copy(&from, case.join("system/meshDict")).map_err(|e| format!("Cannot copy {}: {e}", from.display()))?;
    let surface = case.join(format!("constant/geometry/body_{name}.stl"));
    if surface.exists() {
        fs::copy(&surface, case.join("constant/geometry/domain.stl")).map_err(|e| format!("Cannot copy {}: {e}", surface.display()))?;
    }
    gone(&case.join("constant/polyMesh"))
}

/// Put the case's mesh away as one region's.
pub fn store(case: &Path, name: &str) -> Result<()> {
    let (from, to) = (case.join("constant/polyMesh"), region(case, name)?.join("polyMesh"));
    gone(&to)?;
    fs::create_dir_all(to.parent().unwrap()).map_err(|e| e.to_string())?;
    fs::rename(&from, &to).map_err(|e| format!("Cannot move {}: {e}", from.display()))
}

/// Make one region's mesh the case's, its coupled walls plain ones, and its `system/<name>/meshDict` the case's: what
/// `generateBoundaryLayers` reads.
pub fn layers_start(case: &Path, name: &str) -> Result<()> {
    let mut mesh = Mesh::read_from(&region(case, name)?.join("polyMesh"))?;
    for p in mesh.patches.iter_mut().filter(|p| p.kind == "mappedWall") {
        p.kind = "wall".into();
        p.extra.clear();
    }
    let from = case.join("system").join(name).join("meshDict");
    fs::copy(&from, case.join("system/meshDict")).map_err(|e| format!("Cannot copy {}: {e}", from.display()))?;
    gone(&case.join("constant/polyMesh"))?;
    mesh.write(case)
}

/// Put the case's mesh, with its new layers, back as the region's. The layers grow inwards, so the walls have to be the
/// same as before; a mesh whose walls changed is not taken. Cells worse than the limits are improved, every wall held.
pub fn layers_finish(case: &Path, name: &str, limits: Limits) -> Result<()> {
    let to = region(case, name)?.join("polyMesh");
    let (old, new) = (Mesh::read_from(&to)?, Mesh::read(case)?);
    for p in old.patches.iter().filter(|p| p.kind == "mappedWall") {
        let now = new.patches.iter().find(|q| q.name == p.name).map_or(0, |q| q.size);
        if now != p.size {
            return Err(format!(
                "The wall {} had {} faces and has {now} with its layers: a wall beside it cannot have layers when this one is shared",
                p.name, p.size
            ));
        }
        if !same(&side(&old, old.patch(&p.name)?), &side(&new, new.patch(&p.name)?)) {
            return Err(format!("The wall {} moved while its layers were made: use fewer or thinner layers", p.name));
        }
    }
    // Numbered again, because layer cells are added at the end and OpenFOAM wants faces in the order of their cells
    let mut b = Builder { points: new.points.clone(), patches: new.patches.clone(), ..Default::default() };
    for f in new.n_internal()..new.faces.len() {
        b.boundary(&new.faces[f], new.patch_of(f));
    }
    b.cells = new.cells().iter().map(|c| outward(&new, c)).collect();
    let shared: Vec<&str> = old.patches.iter().filter(|p| p.kind == "mappedWall").map(|p| p.name.as_str()).collect();
    mend(&b.finish()?, limits, |p| shared.contains(&p.name.as_str()))?.0.write_to(&to)
}

/// The region of every cell, as `constant/cellToRegion` has it.
pub fn regions(case: &Path) -> Result<Vec<u32>> {
    let path = case.join("constant/cellToRegion");
    let text = fs::read_to_string(&path).map_err(|e| format!("Cannot read {}: {e}", path.display()))?;
    let list = text.rfind('(').zip(text.rfind(')')).filter(|(a, b)| a < b).map(|(a, b)| &text[a + 1..b]);
    let of: Option<Vec<u32>> = list.and_then(|l| l.split_whitespace().map(|w| w.parse().ok()).collect());
    of.filter(|l| !l.is_empty()).ok_or(format!("{} has no list of regions", path.display()))
}

struct Side {
    area: f64,
    centres: Vec<V3>,
    size: f64,
}

fn side(mesh: &Mesh, patch: usize) -> Side {
    let p = &mesh.patches[patch];
    let all: Vec<(V3, V3)> = (p.start..p.start + p.size).map(|f| face_geometry(&mesh.points, &mesh.faces[f])).collect();
    let area: f64 = all.iter().map(|(_, a)| norm(*a)).sum();
    let mut centres: Vec<V3> = all.iter().map(|(c, _)| *c).collect();
    centres.sort_by(|a, b| a.partial_cmp(b).unwrap());
    Side { area, size: (area / p.size.max(1) as f64).sqrt(), centres }
}

/// Whether the two sides have the same faces.
fn same(a: &Side, b: &Side) -> bool {
    if a.centres.len() != b.centres.len() {
        return false;
    }
    let near = 1e-4 * a.size;
    let mut left: std::collections::HashMap<[i64; 3], Vec<V3>> = Default::default();
    let cell = |p: V3| p.map(|x| (x / (4.0 * near).max(1e-300)).round() as i64);
    for c in &b.centres {
        left.entry(cell(*c)).or_default().push(*c);
    }
    a.centres.iter().all(|c| {
        let k = cell(*c);
        (-1..=1).any(|i| {
            (-1..=1).any(|j| {
                (-1..=1).any(|l| {
                    left.get(&[k[0] + i, k[1] + j, k[2] + l]).is_some_and(|v| v.iter().any(|d| norm(sub(*c, *d)) < near))
                })
            })
        })
    })
}

/// The regions as one mesh, with a plain wall on both sides where the faces of two do not match.
fn write_whole(case: &Path, meshes: &[Mesh], names: &[&str]) -> Result<Mesh> {
    let mut whole = meshes.to_vec();
    for (mesh, name) in whole.iter_mut().zip(names) {
        for p in mesh.patches.iter_mut().filter(|p| p.kind == "mappedWall") {
            p.kind = "wall".into();
            p.extra.clear();
        }
        mesh.cell_zones.clear();
        mesh.face_zones.clear();
        mesh.cell_zones.insert((*name).into(), (0..mesh.n_cells() as u32).collect());
    }
    let size = whole.iter().map(|m| m.points.iter().fold(0.0f64, |a, p| a.max(norm(sub(*p, m.points[0]))))).fold(0.0, f64::max);
    let (joined, _) = edit::join(&whole, 1e-9 * size)?;
    joined.write(case)?;
    Ok(joined)
}

/// Couple the regions' walls, and write the whole mesh beside them with the region of every cell.
pub fn couple(case: &Path, names: &[&str]) -> Result<String> {
    let read = |i: usize| Mesh::read_from(&region(case, names[i])?.join("polyMesh"));
    let mut meshes = par::abreast(names.len(), read).into_iter().collect::<Result<Vec<Mesh>>>()?;
    let mut rows = vec![];
    for i in 0..names.len() {
        for j in i + 1..names.len() {
            let (here, there) = (format!("{}_to_{}", names[i], names[j]), format!("{}_to_{}", names[j], names[i]));
            let find = |m: &Mesh, n: &str| m.patches.iter().position(|p| p.name == n && p.size > 0);
            let (a, b) = match (find(&meshes[i], &here), find(&meshes[j], &there)) {
                (Some(a), Some(b)) => (a, b),
                (None, None) => continue,
                (a, _) => {
                    let lost = if a.is_none() { names[i] } else { names[j] };
                    return Err(format!("The wall between {} and {} is missing in the mesh of {lost}: use smaller cells there", names[i], names[j]));
                }
            };
            let (one, two) = (side(&meshes[i], a), side(&meshes[j], b));
            if (one.area - two.area).abs() > AREA * one.area.max(two.area) {
                return Err(format!(
                    "The wall between {} and {} is {:.4e} m2 on one side and {:.4e} m2 on the other: use smaller cells there",
                    names[i], names[j], one.area, two.area
                ));
            }
            let matching = same(&one, &two);
            for (m, patch, region, other) in [(i, a, names[j], &there), (j, b, names[i], &here)] {
                let p = &mut meshes[m].patches[patch];
                p.kind = "mappedWall".into();
                p.extra = vec![("neighbourRegion".into(), region.into()), ("neighbourPatch".into(), other.clone())];
                if !matching {
                    p.extra.push(("method".into(), "intersection".into()));
                    // Two meshes of a curved wall have their middles a little apart; the areas are checked above
                    p.extra.push(("matchTolerance".into(), "0.01".into()));
                }
            }
            rows.push((here, i, j, one.centres.len(), matching));
        }
    }
    // The regions, and beside them the whole mesh
    let written = par::abreast(names.len() + 1, |i| match names.get(i) {
        Some(name) => meshes[i].write_to(&region(case, name)?.join("polyMesh")).map(|_| None),
        None => write_whole(case, &meshes, names).map(Some),
    });
    let joined = written.into_iter().collect::<Result<Vec<_>>>()?.pop().flatten().ok_or("No mesh was written")?;
    let of: Vec<usize> = meshes.iter().enumerate().flat_map(|(i, m)| std::iter::repeat(i).take(m.n_cells())).collect();
    let list = |of: &[usize]| of.iter().map(|i| i.to_string()).collect::<Vec<_>>().join("\n");
    let head = |class: &str, location: &str| {
        format!("FoamFile\n{{\n    format      ascii;\n    class       {class};\n    location    \"{location}\";\n    object      cellToRegion;\n}}\n\n")
    };
    let write = |path: PathBuf, text: String| -> Result<()> {
        fs::create_dir_all(path.parent().unwrap()).map_err(|e| e.to_string())?;
        fs::write(&path, text).map_err(|e| format!("Cannot write {}: {e}", path.display()))
    };
    write(case.join("constant/cellToRegion"), format!("{}{}\n(\n{}\n)\n", head("labelList", "constant"), of.len(), list(&of)))?;
    let patches: String =
        joined.patches.iter().map(|p| format!("    {}\n    {{\n        type            calculated;\n        value           uniform 0;\n    }}\n", p.name)).collect();
    write(
        case.join("0/cellToRegion"),
        format!(
            "{}dimensions      [];\n\ninternalField   nonuniform List<scalar>\n{}\n(\n{}\n)\n;\n\nboundaryField\n{{\n{patches}}}\n",
            head("volScalarField", "0"),
            of.len(),
            list(&of)
        ),
    )?;

    let mut out = String::from("Region  nCells  cellZone\n------  ------  --------\n");
    for (mesh, name) in meshes.iter().zip(names) {
        out += &format!("{name}  {}  {name}\n", mesh.n_cells());
    }
    out += "\nInterface  Owner Region  Neighbour Region  nFaces\n---------  ------------  ----------------  ------\n";
    for (name, i, j, n, _) in &rows {
        out += &format!("{name}  {}  {}  {n}\n", names[*i], names[*j]);
    }
    out += "\n";
    for (name, _, _, _, matching) in &rows {
        out += &format!("The faces of {name} {}\n", if *matching { "match" } else { "do not match: heat is shared by overlap" });
    }
    Ok(out)
}
