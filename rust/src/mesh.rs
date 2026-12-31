//! An OpenFOAM mesh in memory: reading and writing constant/polyMesh, ASCII and binary, and its geometry.

use crate::cores;
use crate::fill::par;
use crate::gz;
use crate::lists::List;
use crate::vec3::*;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};

pub type Result<T> = std::result::Result<T, String>;

#[derive(Clone, Debug, PartialEq)]
pub struct Patch {
    pub name: String,
    pub kind: String,
    /// Any other entries, kept as they were written.
    pub extra: Vec<(String, String)>,
    pub start: usize,
    pub size: usize,
}

impl Patch {
    /// Whether its points and faces have to stay as they are, because another patch or another process has the same.
    pub fn coupled(&self) -> bool {
        self.kind == "cyclic" || self.kind.starts_with("processor")
    }
}

/// Faces as one long list of point numbers.
#[derive(Clone, Debug, Default)]
pub struct Faces {
    pub offset: Vec<usize>,
    pub points: Vec<u32>,
}

impl Faces {
    pub fn new() -> Self {
        Faces { offset: vec![0], points: vec![] }
    }
    pub fn len(&self) -> usize {
        self.offset.len() - 1
    }
    pub fn push(&mut self, f: &[u32]) {
        self.points.extend_from_slice(f);
        self.offset.push(self.points.len());
    }
    pub fn iter(&self) -> impl Iterator<Item = &[u32]> + '_ {
        self.offset.windows(2).map(|w| &self.points[w[0]..w[1]])
    }
}

impl std::ops::Index<usize> for Faces {
    type Output = [u32];
    fn index(&self, i: usize) -> &[u32] {
        &self.points[self.offset[i]..self.offset[i + 1]]
    }
}

#[derive(Clone, Debug, Default)]
pub struct Mesh {
    pub points: Vec<V3>,
    pub faces: Faces,
    pub owner: Vec<u32>,
    pub neighbour: Vec<u32>,
    pub patches: Vec<Patch>,
    pub cell_zones: BTreeMap<String, Vec<u32>>,
    /// Face number, and whether it points against the zone's direction.
    pub face_zones: BTreeMap<String, Vec<(u32, bool)>>,
}

/// Centre and area vector of a face, summed over the triangles about its middle, as OpenFOAM does it.
pub fn face_geometry(p: &[V3], f: &[u32]) -> (V3, V3) {
    let at = |i: usize| p[f[i % f.len()] as usize];
    if f.len() == 3 {
        let area = mul(cross(sub(at(1), at(0)), sub(at(2), at(0))), 0.5);
        return (mean([at(0), at(1), at(2)]), area);
    }
    let middle = mean((0..f.len()).map(at));
    let part = |i: usize| mul(cross(sub(at(i + 1), at(i)), sub(middle, at(i))), 0.5);
    let area = (0..f.len()).fold([0.0; 3], |s, i| add(s, part(i)));
    let n = unit(area);
    let (mut centre, mut total) = ([0.0; 3], 0.0);
    for i in 0..f.len() {
        let w = dot(part(i), n);
        centre = add(centre, mul(mean([at(i), at(i + 1), middle]), w));
        total += w;
    }
    (if total > 1e-300 { mul(centre, 1.0 / total) } else { middle }, area)
}

/// The same from the corners themselves, wherever they are kept.
pub fn shape_of(corners: impl ExactSizeIterator<Item = V3> + Clone) -> (V3, V3) {
    let n = corners.len();
    let middle = mean(corners.clone());
    let sides = || corners.clone().zip(corners.clone().cycle().skip(1));
    let first = corners.clone().next().unwrap();
    if n == 3 {
        let mut c = corners.clone().skip(1);
        let (b, d) = (c.next().unwrap(), c.next().unwrap());
        return (middle, mul(cross(sub(b, first), sub(d, first)), 0.5));
    }
    let area_of = |a: V3, b: V3| mul(cross(sub(b, a), sub(middle, a)), 0.5);
    let area = sides().fold([0.0; 3], |s, (a, b)| add(s, area_of(a, b)));
    let up = unit(area);
    let (mut centre, mut total) = ([0.0; 3], 0.0);
    for (a, b) in sides() {
        let w = dot(area_of(a, b), up);
        centre = add(centre, mul(add(add(a, b), middle), w / 3.0));
        total += w;
    }
    (if total > 1e-300 { mul(centre, 1.0 / total) } else { middle }, area)
}

/// Centre and area vector of a face as flow solvers have them: its triangles count by their whole area, on a bent face more
/// than what is seen of it, and those that are folded over count against the others. Compared with Fluent 2025 R2 on every
/// cell of a mesh of a million, middles and volumes from these are the same.
pub fn solver_shape_of(corners: impl ExactSizeIterator<Item = V3> + Clone) -> (V3, V3) {
    if corners.len() == 3 {
        return shape_of(corners);
    }
    let middle = mean(corners.clone());
    let parts = || corners.clone().zip(corners.clone().cycle().skip(1)).map(|(a, b)| (a, b, mul(cross(sub(b, a), sub(middle, a)), 0.5)));
    let area = parts().fold([0.0; 3], |s, x| add(s, x.2));
    let (mut centre, mut total) = ([0.0; 3], 0.0);
    for (a, b, part) in parts() {
        let w = norm(part).copysign(dot(part, area));
        centre = add(centre, mul(add(add(a, b), middle), w / 3.0));
        total += w;
    }
    (if total > 1e-300 { mul(centre, 1.0 / total) } else { middle }, area)
}

pub struct Geometry {
    pub face_centre: Vec<V3>,
    pub face_area: Vec<V3>,
    pub cell_centre: Vec<V3>,
    pub cell_volume: Vec<f64>,
}

impl Mesh {
    pub fn n_cells(&self) -> usize {
        let top = |v: &[u32]| v.iter().max().map_or(0, |m| *m as usize + 1);
        top(&self.owner).max(top(&self.neighbour))
    }
    pub fn n_internal(&self) -> usize {
        self.neighbour.len()
    }
    pub fn patch(&self, name: &str) -> Result<usize> {
        self.patches.iter().position(|p| p.name == name).ok_or_else(|| {
            let known: Vec<_> = self.patches.iter().map(|p| p.name.as_str()).collect();
            format!("There is no patch {name}. The mesh has: {}", known.join(", "))
        })
    }
    /// Patch number of a boundary face.
    pub fn patch_of(&self, face: usize) -> usize {
        self.patches.iter().position(|p| face >= p.start && face < p.start + p.size).expect("a boundary face")
    }

    /// For every cell its faces, and whether they point out of it.
    pub fn cells(&self) -> Vec<Vec<(u32, bool)>> {
        self.per_cell(vec![], |cell, _, f, sign| cell.push((f as u32, sign > 0.0)))
    }

    /// Something for every cell from its faces, always in the same order: those it owns, then the others. `act` is given
    /// what there is so far, the cell, the face, and 1 or -1 for one that points out or in.
    fn per_cell<T: Clone + Send + Sync>(&self, start: T, act: impl Fn(&mut T, usize, usize, f64) + Sync) -> Vec<T> {
        let mut out = vec![start; self.n_cells()];
        let size = out.len().div_ceil(par::threads()).max(1 << 12);
        // Everyone goes through all faces and takes those of its own cells
        par::each(out.chunks_mut(size).enumerate().collect(), |(i, mine)| {
            for (cells, sign) in [(&self.owner, 1.0), (&self.neighbour, -1.0)] {
                for (f, c) in cells.iter().enumerate() {
                    if let Some(x) = mine.get_mut((*c as usize).wrapping_sub(i * size)) {
                        act(x, *c as usize, f, sign);
                    }
                }
            }
        });
        out
    }

    /// The mean of a cell's points, from which flow solvers divide it into pyramids to find its middle; OpenFOAM does that
    /// from the mean of its faces' centres. Where the faces of a flat cell are bent the two middles are apart.
    pub fn hub(&self, cell: &[(u32, bool)]) -> V3 {
        let mut own: Vec<u32> = cell.iter().flat_map(|(f, _)| &self.faces[*f as usize]).copied().collect();
        own.sort_unstable();
        own.dedup();
        mean(own.iter().map(|p| self.points[*p as usize]))
    }

    pub fn geometry(&self) -> Geometry {
        let (face_centre, face_area): (Vec<V3>, Vec<V3>) =
            par::map(self.faces.len(), |f| face_geometry(&self.points, &self.faces[f])).into_iter().unzip();
        let middle: Vec<(V3, f64)> = self.per_cell(([0.0; 3], 0.0), |m, _, f, _| *m = (add(m.0, face_centre[f]), m.1 + 1.0));
        let middle: Vec<V3> = middle.into_iter().map(|(m, k)| mul(m, 1.0 / f64::max(k, 1.0))).collect();
        let sum: Vec<(f64, V3)> = self.per_cell((0.0, [0.0; 3]), |s, c, f, sign| {
            let v = sign * dot(face_area[f], sub(face_centre[f], middle[c])) / 3.0;
            *s = (s.0 + v, add(s.1, mul(add(mul(face_centre[f], 0.75), mul(middle[c], 0.25)), v)));
        });
        let cell_centre =
            sum.iter().zip(&middle).map(|((v, m), middle)| if v.abs() > 1e-300 { mul(*m, 1.0 / v) } else { *middle }).collect();
        let volume = sum.into_iter().map(|s| s.0).collect();
        Geometry { face_centre, face_area, cell_centre, cell_volume: volume }
    }

    pub fn read(case: &Path) -> Result<Mesh> {
        let (points, rest) = find_mesh(case)?;
        Mesh::read_parts(&points, &rest)
    }

    /// Read the folder that holds points, faces, owner, neighbour and boundary.
    pub fn read_from(dir: &Path) -> Result<Mesh> {
        Mesh::read_parts(dir, dir)
    }

    fn read_parts(moved: &Path, dir: &Path) -> Result<Mesh> {
        // At the same time, for those that are compressed: one core can unpack one file
        let [points, faces, owner, neighbour] = std::thread::scope(|s| {
            [(moved, "points"), (dir, "faces"), (dir, "owner"), (dir, "neighbour")]
                .map(|(d, name)| s.spawn(move || List::open(d, name)))
                .map(|h| h.join().expect("a thread stopped"))
        });
        let points = points.and_then(|l| l.vectors()).map_or_else(|| Text::open(moved, "points")?.vectors(), Ok)?;
        cores::lap("reading points");
        let faces = faces.and_then(|l| l.faces()).map_or_else(|| Text::open(dir, "faces")?.faces(), Ok)?;
        cores::lap("reading faces");
        let labels = |list: Option<List>, name| list.and_then(|l| l.labels()).map_or_else(|| Text::open(dir, name)?.labels(), Ok);
        let (owner, mut neighbour) = (labels(owner, "owner")?, labels(neighbour, "neighbour")?);
        cores::lap("reading owner and neighbour");
        // Some programs, cfMesh among them, list boundary faces too, with -1
        neighbour.truncate(neighbour.iter().position(|n| *n == u32::MAX).unwrap_or(neighbour.len()));
        let patches = read_patches(&Text::open(dir, "boundary")?)?;
        let mut mesh = Mesh { points, faces, owner, neighbour, patches, ..Default::default() };
        if mesh.owner.len() != mesh.faces.len() || mesh.neighbour.len() > mesh.owner.len() {
            return Err("The mesh files do not belong together: faces, owner and neighbour differ in length".into());
        }
        let far = |r: std::ops::Range<usize>| mesh.faces.points[r].iter().any(|p| *p as usize >= mesh.points.len());
        if cores::pieces(mesh.faces.points.len(), far).contains(&true) {
            return Err("A face refers to a point that does not exist".into());
        }
        let end = mesh.patches.iter().map(|p| p.start + p.size).max().unwrap_or(mesh.faces.len());
        if end != mesh.faces.len() {
            return Err("The patches in boundary do not cover the faces".into());
        }
        if gz::exists(dir, "cellZones") {
            for (name, _, body) in dictionaries(&Text::open(dir, "cellZones")?)? {
                mesh.cell_zones.insert(name, body.labels_of(&["indices", "cellLabels"])?);
            }
        }
        if gz::exists(dir, "faceZones") {
            for (name, _, body) in dictionaries(&Text::open(dir, "faceZones")?)? {
                let labels = body.labels_of(&["indices", "faceLabels"])?;
                let mut flips = body.flags_of("flipMap")?;
                flips.resize(labels.len(), false);
                mesh.face_zones.insert(name, labels.into_iter().zip(flips).collect());
            }
        }
        Ok(mesh)
    }

    /// Write as ASCII. Files left in the folder that no longer fit the mesh are removed.
    pub fn write(&self, case: &Path) -> Result<()> {
        self.write_to(&case.join("constant/polyMesh"))
    }

    pub fn write_to(&self, dir: &Path) -> Result<()> {
        self.write_as(dir, Format::Text)
    }

    pub fn write_as(&self, dir: &Path, format: Format) -> Result<()> {
        let binary = format != Format::Text;
        let bits = if format == Format::Wide { 64 } else { 32 };
        let label = |s: &mut Vec<u8>, x: u32| match format {
            Format::Wide => s.extend((x as u64).to_le_bytes()),
            _ => s.extend(x.to_le_bytes()),
        };
        fs::create_dir_all(dir).map_err(|e| format!("Cannot make {}: {e}", dir.display()))?;
        for old in ["cellZones", "faceZones", "pointZones", "cellLevel", "pointLevel", "level0Edge", "surfaceIndex"] {
            let _ = fs::remove_file(dir.join(old));
            let _ = fs::remove_file(dir.join(format!("{old}.gz")));
        }
        let _ = fs::remove_dir_all(dir.join("sets"));

        if binary {
            save_raw(
                dir,
                bits,
                "points",
                "vectorField",
                "",
                &[(self.points.len(), &|s, i| {
                    self.points[i].iter().for_each(|x| s.extend(x.to_le_bytes()));
                })],
            )?;
            save_raw(
                dir,
                bits,
                "faces",
                "faceCompactList",
                "",
                &[
                    (self.faces.offset.len(), &|s, i| label(s, self.faces.offset[i] as u32)),
                    (self.faces.points.len(), &|s, i| label(s, self.faces.points[i])),
                ],
            )?;
        } else {
            save_list(dir, "points", "vectorField", "", self.points.len(), |s, i| {
                let p = self.points[i];
                let _ = writeln!(s, "({} {} {})", p[0], p[1], p[2]);
            })?;
            save_list(dir, "faces", "faceList", "", self.faces.len(), |s, i| {
                let f = &self.faces[i];
                digits(s, f.len());
                s.push(b'(');
                for (i, p) in f.iter().enumerate() {
                    if i > 0 {
                        s.push(b' ');
                    }
                    digits(s, *p as usize);
                }
                s.extend(b")\n");
            })?;
        }

        let note = format!(
            "    note        \"nPoints: {} nCells: {} nFaces: {} nInternalFaces: {}\";\n",
            self.points.len(),
            self.n_cells(),
            self.faces.len(),
            self.n_internal()
        );
        for (name, list) in [("owner", &self.owner), ("neighbour", &self.neighbour)] {
            if binary {
                save_raw(dir, bits, name, "labelList", &note, &[(list.len(), &|s, i| label(s, list[i]))])?;
                continue;
            }
            save_list(dir, name, "labelList", &note, list.len(), |s, i| {
                digits(s, list[i] as usize);
                s.push(b'\n');
            })?;
        }

        let mut s = format!("{}\n(\n", self.patches.len());
        for p in &self.patches {
            let _ = writeln!(s, "    {}\n    {{\n        type            {};", p.name, p.kind);
            for (k, v) in &p.extra {
                let _ = writeln!(s, "        {k:<15} {v};");
            }
            let _ = writeln!(s, "        nFaces          {};\n        startFace       {};\n    }}", p.size, p.start);
        }
        save(dir, "boundary", "polyBoundaryMesh", "", &(s + ")\n"))?;

        if !self.cell_zones.is_empty() {
            let mut s = format!("{}\n(\n", self.cell_zones.len());
            for (name, cells) in &self.cell_zones {
                let list = label_list(cells);
                let _ = writeln!(s, "{name}\n{{\n    type cellZone;\n    cellLabels List<label>\n{list};\n}}");
            }
            save(dir, "cellZones", "cellZoneList", "", &(s + ")\n"))?;
        }
        if !self.face_zones.is_empty() {
            let mut s = format!("{}\n(\n", self.face_zones.len());
            for (name, faces) in &self.face_zones {
                let list = label_list(&faces.iter().map(|f| f.0).collect::<Vec<_>>());
                let _ = writeln!(s, "{name}\n{{\n    type faceZone;\n    faceLabels List<label>\n{list};");
                let _ = writeln!(s, "    flipMap List<bool>\n{}\n(", faces.len());
                for f in faces {
                    s.push_str(if f.1 { "1\n" } else { "0\n" });
                }
                s.push_str(")\n;\n}\n");
            }
            save(dir, "faceZones", "faceZoneList", "", &(s + ")\n"))?;
        }
        Ok(())
    }
}

fn label_list(v: &[u32]) -> String {
    let mut s = String::with_capacity(v.len() * 8 + 16);
    let _ = writeln!(s, "{}\n(", v.len());
    for x in v {
        let _ = writeln!(s, "{x}");
    }
    s.push_str(")\n");
    s
}

fn digits(s: &mut Vec<u8>, mut x: usize) {
    let mut b = [0u8; 20];
    let mut i = b.len();
    loop {
        i -= 1;
        b[i] = b'0' + (x % 10) as u8;
        x /= 10;
        if x == 0 {
            break;
        }
    }
    s.extend_from_slice(&b[i..]);
}

/// A list of n things, some at a time so that there is never all of its text in memory.
fn save_list(dir: &Path, name: &str, class: &str, note: &str, n: usize, one: impl Fn(&mut Vec<u8>, usize) + Sync) -> Result<()> {
    const SOME: usize = 1 << 18;
    save_parts(dir, name, class, note, &mut |file| {
        writeln!(file, "{n}\n(")?;
        for from in (0..n).step_by(SOME) {
            for text in par::ranges(SOME.min(n - from), 1024, |r| {
                let mut s = vec![];
                r.for_each(|i| one(&mut s, from + i));
                s
            }) {
                file.write_all(&text)?;
            }
        }
        writeln!(file, ")")
    })
}

/// Writes one thing of a list as bytes.
type Raw<'a> = &'a (dyn Fn(&mut Vec<u8>, usize) + Sync);

/// How the long lists of a mesh are written. In binary they take a third of the size, and OpenFOAM reads labels only as
/// long as those it was built with: 32 bits unless built with WM_LABEL_SIZE=64, which is what `Wide` is for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Format {
    Text,
    Binary,
    Wide,
}

/// Lists one after the other in binary: how many, and their bytes between brackets.
fn save_raw(dir: &Path, bits: usize, name: &str, class: &str, note: &str, lists: &[(usize, Raw)]) -> Result<()> {
    const SOME: usize = 1 << 20;
    let note = format!("    arch        \"LSB;label={bits};scalar=64\";\n{note}");
    save_as("binary", dir, name, class, &note, &mut |file| {
        for (n, one) in lists {
            write!(file, "{n}\n")?;
            // An empty list has no brackets in this format
            if *n == 0 {
                continue;
            }
            file.write_all(b"(")?;
            for from in (0..*n).step_by(SOME) {
                for bytes in par::ranges(SOME.min(n - from), 1 << 15, |r| {
                    let mut s = vec![];
                    r.for_each(|i| one(&mut s, from + i));
                    s
                }) {
                    file.write_all(&bytes)?;
                }
            }
            file.write_all(b")\n")?;
        }
        Ok(())
    })
}

fn save(dir: &Path, name: &str, class: &str, note: &str, body: &str) -> Result<()> {
    save_parts(dir, name, class, note, &mut |file| file.write_all(body.as_bytes()))
}

type Body<'a> = &'a mut dyn FnMut(&mut fs::File) -> std::io::Result<()>;

fn save_parts(dir: &Path, name: &str, class: &str, note: &str, body: Body) -> Result<()> {
    save_as("ascii", dir, name, class, note, body)
}

fn save_as(format: &str, dir: &Path, name: &str, class: &str, note: &str, body: Body) -> Result<()> {
    let head = format!(
        "FoamFile\n{{\n    version     2.0;\n    format      {format};\n    class       {class};\n{note}    \
         location    \"constant/polyMesh\";\n    object      {name};\n}}\n\n"
    );
    let mut write = || {
        let mut file = fs::File::create(dir.join(name))?;
        file.write_all(head.as_bytes())?;
        body(&mut file)?;
        file.write_all(b"\n")
    };
    write().map_err(|e: std::io::Error| format!("Cannot write {name}: {e}"))?;
    // The one from before, had it been compressed
    let _ = fs::remove_file(dir.join(format!("{name}.gz")));
    Ok(())
}

/// The mesh of a case: in constant, or in the last time folder that has one. The folder of its points comes first: a
/// mesh that moves writes nothing else, and has its faces from before.
fn find_mesh(case: &Path) -> Result<(PathBuf, PathBuf)> {
    // A region's own folder
    if gz::exists(&case.join("polyMesh"), "points") {
        return Ok((case.join("polyMesh"), case.join("polyMesh")));
    }
    let mut found = vec![];
    for entry in fs::read_dir(case).map_err(|e| format!("Cannot open {}: {e}", case.display()))?.flatten() {
        let name = entry.file_name().to_string_lossy().into_owned();
        let time = if name == "constant" { Some(f64::NEG_INFINITY) } else { name.parse::<f64>().ok() };
        let dir = entry.path().join("polyMesh");
        if let Some(t) = time {
            if gz::exists(&dir, "points") {
                found.push((t, dir));
            }
        }
    }
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    let last = found.first().ok_or_else(|| format!("There is no mesh in {}", case.display()))?.1.clone();
    let whole = found.into_iter().map(|f| f.1).find(|d| gz::exists(d, "faces"));
    Ok((last.clone(), whole.unwrap_or(last)))
}

/// One OpenFOAM file: its bytes after the header, and how numbers are stored in it.
pub struct Text {
    name: String,
    pub bytes: Vec<u8>,
    pub binary: bool,
    /// Binary faces one by one, each a list of its own, as cfMesh's programs write them.
    pub apart: bool,
    pub label: usize,
    pub scalar: usize,
}

impl Text {
    fn open(dir: &Path, name: &str) -> Result<Text> {
        Text::new(name, gz::read(dir, name)?)
    }

    pub fn new(name: &str, bytes: Vec<u8>) -> Result<Text> {
        let open = bytes.iter().position(|b| *b == b'{').ok_or(format!("{name} has no header"))?;
        let close = open + bytes[open..].iter().position(|b| *b == b'}').ok_or(format!("{name} has no header"))?;
        let head = String::from_utf8_lossy(&bytes[open..close]).into_owned();
        let bits = |key: &str| {
            head.find(key)
                .and_then(|i| head[i + key.len()..].chars().take_while(|c| c.is_ascii_digit()).collect::<String>().parse().ok())
        };
        let binary =
            head.trim_start_matches('{').split(';').any(|e| e.split_whitespace().collect::<Vec<_>>() == ["format", "binary"]);
        Ok(Text {
            name: name.into(),
            binary,
            apart: head.split(';').any(|e| e.split_whitespace().collect::<Vec<_>>() == ["class", "faceList"]),
            label: bits("label=").unwrap_or(32) / 8,
            scalar: bits("scalar=").unwrap_or(64) / 8,
            bytes: bytes[close + 1..].to_vec(),
        })
    }

    fn bad<T>(&self, what: &str) -> Result<T> {
        Err(format!("{}: {what}", self.name))
    }

    /// The count before a list and where its contents start.
    pub fn list_at(&self, from: usize) -> Result<(usize, usize)> {
        let mut c = Cursor { b: &self.bytes, i: from };
        let n = c.integer().ok_or(format!("{}: expected the length of a list", self.name))?;
        c.blank();
        match self.bytes.get(c.i) {
            Some(b'(') => Ok((n as usize, c.i + 1)),
            _ if n == 0 => Ok((0, c.i)),
            _ => self.bad("expected ( after the length of a list"),
        }
    }

    fn raw_labels(&self, at: usize, n: usize) -> Result<Vec<u32>> {
        let b = self.bytes.get(at..at + n * self.label).ok_or(format!("{} ends too early", self.name))?;
        Ok(b.chunks_exact(self.label).map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect())
    }

    fn labels(&self) -> Result<Vec<u32>> {
        let (n, at) = self.list_at(0)?;
        if self.binary {
            return self.raw_labels(at, n);
        }
        let mut c = Cursor { b: &self.bytes, i: at };
        (0..n).map(|_| c.integer().map(|x| x as u32).ok_or(format!("{} ends too early", self.name))).collect()
    }

    fn vectors(&self) -> Result<Vec<V3>> {
        let (n, at) = self.list_at(0)?;
        if self.binary {
            let size = self.scalar;
            let b = self.bytes.get(at..at + 3 * n * size).ok_or(format!("{} ends too early", self.name))?;
            let number = |c: &[u8]| {
                if size == 4 {
                    f32::from_le_bytes(c.try_into().unwrap()) as f64
                } else {
                    f64::from_le_bytes(c.try_into().unwrap())
                }
            };
            return Ok(b
                .chunks_exact(3 * size)
                .map(|c| [number(&c[..size]), number(&c[size..2 * size]), number(&c[2 * size..])])
                .collect());
        }
        let mut c = Cursor { b: &self.bytes, i: at };
        let mut next = || c.number().ok_or(format!("{}: expected a number", self.name));
        (0..n).map(|_| Ok([next()?, next()?, next()?])).collect()
    }

    fn faces(&self) -> Result<Faces> {
        let (n, at) = self.list_at(0)?;
        let mut out = Faces::new();
        if self.binary && self.apart {
            let mut i = at;
            for _ in 0..n {
                let (k, from) = self.list_at(i)?;
                out.push(&self.raw_labels(from, k)?);
                i = from + k * self.label + 1;
            }
            return Ok(out);
        }
        if self.binary {
            // Compact: a list of offsets, then one of points
            let offsets = self.raw_labels(at, n)?;
            let (m, at) = self.list_at(at + n * self.label + 1)?;
            out.offset = offsets.iter().map(|x| *x as usize).collect();
            out.points = self.raw_labels(at, m)?;
            if out.offset.last() != Some(&m) || out.offset.windows(2).any(|w| w[0] > w[1]) {
                return self.bad("the faces are damaged");
            }
            return Ok(out);
        }
        let mut c = Cursor { b: &self.bytes, i: at };
        let mut f = vec![];
        for _ in 0..n {
            let k = c.integer().ok_or(format!("{} ends too early", self.name))?;
            f.clear();
            for _ in 0..k {
                f.push(c.integer().ok_or(format!("{} ends too early", self.name))? as u32);
            }
            out.push(&f);
        }
        Ok(out)
    }

    /// The list that follows one of these words in a dictionary.
    fn labels_of(&self, keys: &[&str]) -> Result<Vec<u32>> {
        for key in keys {
            if let Some(i) = find(&self.bytes, key.as_bytes()) {
                let from = i + self.bytes[i..].iter().position(|b| b.is_ascii_digit()).unwrap_or(0);
                let part = Text { bytes: self.bytes[from..].to_vec(), name: self.name.clone(), ..*self };
                return part.labels();
            }
        }
        Ok(vec![])
    }

    fn flags_of(&self, key: &str) -> Result<Vec<bool>> {
        let Some(i) = find(&self.bytes, key.as_bytes()) else { return Ok(vec![]) };
        let from = i + self.bytes[i..].iter().position(|b| b.is_ascii_digit()).unwrap_or(0);
        let part = Text { bytes: self.bytes[from..].to_vec(), name: self.name.clone(), ..*self };
        // All the same: 12{0}
        let mut c = Cursor { b: &part.bytes, i: 0 };
        if let Some(n) = c.integer() {
            c.blank();
            if c.b.get(c.i) == Some(&b'{') {
                c.i += 1;
                let raw = c.b.get(c.i).filter(|b| self.binary && **b < 2).map(|b| *b == 1);
                let one = raw.or_else(|| c.flag()).ok_or(format!("{}: expected true or false", self.name))?;
                return Ok(vec![one; n as usize]);
            }
        }
        let (n, at) = part.list_at(0)?;
        if self.binary {
            return Ok(part.bytes[at..at + n].iter().map(|b| *b != 0).collect());
        }
        let mut c = Cursor { b: &part.bytes, i: at };
        (0..n).map(|_| c.flag().ok_or(format!("{}: expected true or false", self.name))).collect()
    }
}

pub fn find(b: &[u8], what: &[u8]) -> Option<usize> {
    b.windows(what.len()).position(|w| w == what)
}

pub struct Cursor<'a> {
    pub b: &'a [u8],
    pub i: usize,
}

impl Cursor<'_> {
    pub fn blank(&mut self) {
        while self.i < self.b.len() {
            if self.b[self.i].is_ascii_whitespace() {
                self.i += 1;
            } else if self.b[self.i..].starts_with(b"//") {
                while self.i < self.b.len() && self.b[self.i] != b'\n' {
                    self.i += 1;
                }
            } else {
                break;
            }
        }
    }
    fn skip(&mut self) {
        loop {
            self.blank();
            if self.i < self.b.len() && matches!(self.b[self.i], b'(' | b')') {
                self.i += 1;
            } else {
                break;
            }
        }
    }
    pub fn integer(&mut self) -> Option<i64> {
        self.skip();
        let minus = self.b.get(self.i) == Some(&b'-');
        self.i += minus as usize;
        let (from, mut x) = (self.i, 0i64);
        while let Some(d) = self.b.get(self.i).map(|b| b.wrapping_sub(b'0')).filter(|d| *d < 10) {
            x = x.checked_mul(10)?.checked_add(d as i64)?;
            self.i += 1;
        }
        (self.i > from).then_some(if minus { -x } else { x })
    }
    /// 0 and 1, or false and true.
    fn flag(&mut self) -> Option<bool> {
        self.skip();
        for (word, is) in [("true", true), ("false", false), ("1", true), ("0", false)] {
            if self.b[self.i..].starts_with(word.as_bytes()) {
                self.i += word.len();
                return Some(is);
            }
        }
        None
    }
    pub fn number(&mut self) -> Option<f64> {
        self.skip();
        let from = self.i;
        while self.i < self.b.len() && !self.b[self.i].is_ascii_whitespace() && !matches!(self.b[self.i], b'(' | b')') {
            self.i += 1;
        }
        std::str::from_utf8(&self.b[from..self.i]).ok()?.parse().ok()
    }
}

/// name { ... } entries of a file, with the type given in each.
fn dictionaries(text: &Text) -> Result<Vec<(String, String, Text)>> {
    let (n, mut i) = text.list_at(0)?;
    let b = &text.bytes;
    let mut out = vec![];
    for _ in 0..n {
        let open = i + b[i..].iter().position(|x| *x == b'{').ok_or(format!("{} ends too early", text.name))?;
        let name = String::from_utf8_lossy(&b[i..open]).trim().trim_matches('"').to_string();
        let close = if text.binary && text.name != "boundary" {
            // Bytes of a list can look like a bracket. Entries end with ; and } on their own lines
            open + find(&b[open..], b";\n}").map(|x| x + 2).ok_or(format!("{} ends too early", text.name))?
        } else {
            open + b[open..].iter().position(|x| *x == b'}').ok_or(format!("{} ends too early", text.name))?
        };
        let body = Text { bytes: b[open + 1..close].to_vec(), name: format!("{} {name}", text.name), ..*text };
        let head = String::from_utf8_lossy(&body.bytes[..body.bytes.len().min(200)]).into_owned();
        let kind = head.split("type").nth(1).and_then(|s| s.split(';').next()).unwrap_or("").trim().to_string();
        out.push((name, kind, body));
        i = close + 1;
    }
    Ok(out)
}

fn read_patches(text: &Text) -> Result<Vec<Patch>> {
    let mut out = vec![];
    for (name, kind, body) in dictionaries(text)? {
        let mut patch = Patch { name, kind, extra: vec![], start: usize::MAX, size: usize::MAX };
        for entry in String::from_utf8_lossy(&body.bytes).split(';') {
            let entry = entry.trim();
            let Some((key, value)) = entry.split_once(char::is_whitespace) else { continue };
            let value = value.trim();
            match key {
                "type" => {}
                "nFaces" => patch.size = value.parse().map_err(|_| "boundary: bad nFaces")?,
                "startFace" => patch.start = value.parse().map_err(|_| "boundary: bad startFace")?,
                _ => patch.extra.push((key.into(), value.into())),
            }
        }
        if patch.start == usize::MAX || patch.size == usize::MAX {
            return Err(format!("boundary: patch {} has no nFaces or startFace", patch.name));
        }
        out.push(patch);
    }
    Ok(out)
}
