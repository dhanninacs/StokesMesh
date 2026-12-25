//! stokesmesh: inspect, convert, edit and export finished OpenFOAM meshes.

mod build;
mod convert;
mod edit;
mod export;
mod hdf5;
mod mesh;
mod quality;
#[cfg(test)]
mod tests;
mod vec3;

use mesh::{face_geometry, Mesh, Result};
use std::path::{Path, PathBuf};
use vec3::*;

const HELP: &str = "\
stokesmesh: inspect, convert, edit and export finished OpenFOAM meshes

  stokesmesh <command> <case> [options] [-o <other case>]

Without -o the case's own mesh is replaced. Vectors are written as x,y,z and lists as a,b,c.

Looking
  quality     [--worst n] [--json file]        17 measures, and where each is worst

Cells
  convert     --standard-shapes                tetrahedra, pyramids, prisms and hexahedra only
              --hex-core --walls a,b [--rows 3] [--layers 0]   tetrahedra near walls, hexahedra inside
              --tetrahedra | --all-hex
  keep        --cell-zone name | --box low high   [--patch name]

The whole mesh
  move        [--scale s|x,y,z] [--turn axis degrees [--about point]] [--by x,y,z]
              [--mirror normal [--about point]]
  repeat      --count n (--by x,y,z | --turn axis degrees [--about point]) [--tolerance t]
  join        <other case> ... [--tolerance t]
  extrude     --patch name --thickness t [--layers n] [--ratio r] [--along x,y,z]

Boundary
  split-patch --patch name (--angle degrees | --box low high --name new)
  merge-patches a,b,c --into name
  rename-patch old new
  patch-type  name type
  zone-from-plane --name zone --point p --normal n [--box low high]
  zone-from-patch --patch name --name zone
  open-faces  --zone name [--patches a,b] [--type wall] [--apart]   a wall of no thickness

Files
  export      [--su2 file] [--fluent file] [--cgns file]
";

struct Args {
    plain: Vec<String>,
    named: Vec<(String, Vec<String>)>,
}

/// How many words follow each option.
fn words_after(option: &str) -> Option<usize> {
    Some(match option {
        "--box" | "--turn" => 2,
        "--standard-shapes" | "--hex-core" | "--tetrahedra" | "--all-hex" | "--apart" => 0,
        "-o" | "--worst" | "--json" | "--walls" | "--rows" | "--layers" | "--cell-zone" | "--patch" | "--scale"
        | "--about" | "--by" | "--mirror" | "--count" | "--tolerance" | "--thickness" | "--ratio" | "--along"
        | "--angle" | "--name" | "--into" | "--point" | "--normal" | "--zone" | "--patches" | "--type" | "--su2"
        | "--fluent" | "--cgns" => 1,
        _ => return None,
    })
}

impl Args {
    fn parse(words: Vec<String>) -> Result<Args> {
        let mut args = Args { plain: vec![], named: vec![] };
        let mut words = words.into_iter();
        while let Some(w) = words.next() {
            if w.starts_with("--") || w == "-o" {
                let n = words_after(&w).ok_or(format!("There is no option {w}"))?;
                let values: Vec<String> = words.by_ref().take(n).collect();
                if values.len() < n {
                    return Err(format!("{w} needs {n} value{}", if n == 1 { "" } else { "s" }));
                }
                args.named.push((w, values));
            } else {
                args.plain.push(w);
            }
        }
        Ok(args)
    }
    fn has(&self, name: &str) -> bool {
        self.named.iter().any(|x| x.0 == name)
    }
    fn get(&self, name: &str) -> Option<&str> {
        self.named.iter().find(|x| x.0 == name).and_then(|x| x.1.first()).map(String::as_str)
    }
    fn need(&self, name: &str) -> Result<&str> {
        self.get(name).ok_or(format!("{name} is missing"))
    }
    fn plain(&self, i: usize, what: &str) -> Result<&str> {
        self.plain.get(i).map(String::as_str).ok_or(format!("{what} is missing"))
    }
    fn number(&self, name: &str, otherwise: f64) -> Result<f64> {
        self.get(name).map_or(Ok(otherwise), |t| number(name, t))
    }
    fn count(&self, name: &str, otherwise: usize) -> Result<usize> {
        self.get(name).map_or(Ok(otherwise), |t| t.parse().map_err(|_| format!("{name}: {t} is not a whole number")))
    }
    fn point(&self, name: &str) -> Result<Option<V3>> {
        self.get(name).map(|t| vector(name, t)).transpose()
    }
    fn turn(&self) -> Result<Option<(V3, f64, V3)>> {
        let Some((_, v)) = self.named.iter().find(|x| x.0 == "--turn") else { return Ok(None) };
        let about = self.point("--about")?.unwrap_or([0.0; 3]);
        Ok(Some((vector("--turn", &v[0])?, number("--turn", &v[1])?.to_radians(), about)))
    }
    fn inside(&self) -> Result<Option<impl Fn(V3) -> bool>> {
        let Some((_, v)) = self.named.iter().find(|x| x.0 == "--box") else { return Ok(None) };
        let (a, b) = (vector("--box", &v[0])?, vector("--box", &v[1])?);
        Ok(Some(move |p: V3| (0..3).all(|i| p[i] >= a[i].min(b[i]) && p[i] <= a[i].max(b[i]))))
    }
}

fn number(name: &str, text: &str) -> Result<f64> {
    text.parse().ok().filter(|x: &f64| x.is_finite()).ok_or(format!("{name}: {text} is not a number"))
}

fn vector(name: &str, text: &str) -> Result<V3> {
    let v: Vec<f64> = text.split(',').map(|x| number(name, x.trim())).collect::<Result<_>>()?;
    v.try_into().map_err(|_| format!("{name}: expected three numbers as x,y,z, got {text}"))
}

fn turned(mesh: &mut Mesh, (axis, angle, about): (V3, f64, V3), times: f64) {
    edit::map_points(mesh, |p| add(turn(sub(p, about), axis, angle * times), about));
}

fn tolerance(args: &Args, mesh: &Mesh) -> Result<f64> {
    let (mut low, mut high) = ([f64::MAX; 3], [f64::MIN; 3]);
    for p in &mesh.points {
        for i in 0..3 {
            low[i] = low[i].min(p[i]);
            high[i] = high[i].max(p[i]);
        }
    }
    args.number("--tolerance", 1e-7 * dist(low, high))
}

fn run() -> Result<()> {
    let mut words: Vec<String> = std::env::args().skip(1).collect();
    if words.is_empty() || words.iter().any(|w| w == "--help" || w == "-h" || w == "help") {
        print!("{HELP}");
        return Ok(());
    }
    let command = words.remove(0);
    let args = Args::parse(words)?;
    let case = PathBuf::from(args.plain(0, "The case folder")?);
    let mut mesh = Mesh::read(&case)?;
    let to = args.get("-o").map_or(case, PathBuf::from);
    let write = |mesh: &Mesh| -> Result<()> {
        mesh.write(&to)?;
        println!(
            "{} cells, {} faces, {} points, {} patches written to {}",
            mesh.n_cells(),
            mesh.faces.len(),
            mesh.points.len(),
            mesh.patches.len(),
            to.join("constant/polyMesh").display()
        );
        Ok(())
    };
    let ids = |mesh: &Mesh, list: &str| list.split(',').map(|n| mesh.patch(n)).collect::<Result<Vec<_>>>();
    let save = |path: &str, bytes: &[u8]| std::fs::write(Path::new(path), bytes).map_err(|e| format!("Cannot write {path}: {e}"));

    match command.as_str() {
        "quality" => {
            let text = quality::report(&mesh, args.count("--worst", 5)?);
            match args.get("--json") {
                Some(path) => save(path, text.as_bytes()),
                None => {
                    print!("{text}");
                    Ok(())
                }
            }
        }
        "convert" => {
            let all = vec![true; mesh.n_cells()];
            let new = if args.has("--standard-shapes") {
                convert::cut_cells(&mesh, &vec![false; mesh.n_cells()], false)?
            } else if args.has("--hex-core") {
                let (rows, layers) = (args.count("--rows", 3)?, args.count("--layers", 0)?);
                convert::hex_core(&mesh, &ids(&mesh, args.need("--walls")?)?, rows as u32, layers as u32)?
            } else if args.has("--tetrahedra") {
                convert::cut_cells(&mesh, &all, true)?
            } else if args.has("--all-hex") {
                convert::all_hex(&mesh)?
            } else {
                return Err("Say what to convert to: --standard-shapes, --hex-core, --tetrahedra or --all-hex".into());
            };
            for (name, n) in convert::count_shapes(&new) {
                println!("{n:>10} {name}");
            }
            write(&new)
        }
        "keep" => {
            let keep: Vec<bool> = if let Some(zone) = args.get("--cell-zone") {
                let cells = mesh.cell_zones.get(zone).ok_or(format!("There is no cell zone {zone}"))?;
                let mut keep = vec![false; mesh.n_cells()];
                cells.iter().for_each(|c| keep[*c as usize] = true);
                keep
            } else {
                let inside = args.inside()?.ok_or("Say which cells: --cell-zone or --box")?;
                mesh.geometry().cell_centre.iter().map(|c| inside(*c)).collect()
            };
            write(&edit::keep_cells(&mesh, &keep, args.get("--patch").unwrap_or("cut"))?)
        }
        "move" => {
            if let Some(s) = args.get("--scale") {
                let s = if s.contains(',') { vector("--scale", s)? } else { [number("--scale", s)?; 3] };
                if s.iter().any(|x| *x <= 0.0) {
                    return Err("--scale has to be above zero. Use --mirror to turn a mesh over".into());
                }
                edit::map_points(&mut mesh, |p| [p[0] * s[0], p[1] * s[1], p[2] * s[2]]);
            }
            if let Some(t) = args.turn()? {
                turned(&mut mesh, t, 1.0);
            }
            if let Some(n) = args.point("--mirror")? {
                edit::mirror(&mut mesh, args.point("--about")?.unwrap_or([0.0; 3]), n);
            }
            if let Some(by) = args.point("--by")? {
                edit::map_points(&mut mesh, |p| add(p, by));
            }
            write(&mesh)
        }
        "repeat" => {
            let n = args.count("--count", 0)?;
            let (by, turns) = (args.point("--by")?, args.turn()?);
            if n < 2 || (by.is_none() && turns.is_none()) {
                return Err("repeat needs --count of two or more, and --by or --turn".into());
            }
            let copies: Vec<Mesh> = (0..n)
                .map(|i| {
                    let mut copy = mesh.clone();
                    if let Some(t) = turns {
                        turned(&mut copy, t, i as f64);
                    }
                    if let Some(by) = by {
                        edit::map_points(&mut copy, |p| add(p, mul(by, i as f64)));
                    }
                    copy
                })
                .collect();
            let (new, joined) = edit::join(&copies, tolerance(&args, &mesh)?)?;
            println!("{joined} faces joined between the copies");
            write(&new)
        }
        "join" => {
            let near = tolerance(&args, &mesh)?;
            let mut all = vec![mesh];
            for other in &args.plain[1..] {
                all.push(Mesh::read(Path::new(other))?);
            }
            let (new, joined) = edit::join(&all, near)?;
            println!("{joined} faces joined");
            write(&new)
        }
        "extrude" => {
            let patch = mesh.patch(args.need("--patch")?)?;
            let thickness = number("--thickness", args.need("--thickness")?)?;
            let at = edit::grading(args.count("--layers", 1)?, args.number("--ratio", 1.0)?, thickness);
            write(&edit::extrude(&mesh, patch, &at, args.point("--along")?)?)
        }
        "split-patch" => {
            let patch = mesh.patch(args.need("--patch")?)?;
            if let Some(inside) = args.inside()? {
                let (new, n) = edit::split_where(&mesh, patch, args.need("--name")?, inside);
                println!("{n} faces moved");
                write(&new)
            } else {
                write(&edit::split_by_angle(&mesh, patch, number("--angle", args.need("--angle")?)?))
            }
        }
        "merge-patches" => {
            let names: Vec<&str> = args.plain(1, "The list of patches")?.split(',').collect();
            write(&edit::merge_patches(&mesh, &names, args.need("--into")?)?)
        }
        "rename-patch" => {
            let (old, new) = (args.plain(1, "The old name")?, args.plain(2, "The new name")?);
            if mesh.patches.iter().any(|p| p.name == new) {
                return Err(format!("There already is a patch {new}"));
            }
            let i = mesh.patch(old)?;
            mesh.patches[i].name = new.into();
            write(&mesh)
        }
        "patch-type" => {
            let i = mesh.patch(args.plain(1, "The patch")?)?;
            mesh.patches[i].kind = args.plain(2, "The type")?.into();
            write(&mesh)
        }
        "zone-from-plane" => {
            let p = args.point("--point")?.ok_or("--point is missing")?;
            let n = unit(args.point("--normal")?.ok_or("--normal is missing")?);
            let inside = args.inside()?;
            let near = 1e-4;
            let mut zone = vec![];
            for i in 0..mesh.n_internal() {
                let (c, a) = face_geometry(&mesh.points, &mesh.faces[i]);
                let size = norm(a).sqrt();
                let along = dot(unit(a), n);
                if dot(sub(c, p), n).abs() < near * size.max(1e-12) * 100.0
                    && along.abs() > 0.999
                    && inside.as_ref().map_or(true, |f| f(c))
                {
                    zone.push((i as u32, along < 0.0));
                }
            }
            if zone.is_empty() {
                return Err("No faces of the mesh lie in that plane".into());
            }
            println!("{} faces lie in the plane", zone.len());
            mesh.face_zones.insert(args.need("--name")?.into(), zone);
            write(&mesh)
        }
        "zone-from-patch" => {
            let p = &mesh.patches[mesh.patch(args.need("--patch")?)?];
            let zone = (p.start..p.start + p.size).map(|f| (f as u32, false)).collect();
            mesh.face_zones.insert(args.need("--name")?.into(), zone);
            write(&mesh)
        }
        "open-faces" => {
            let name = args.need("--zone")?;
            let zone = mesh.face_zones.get(name).ok_or(format!("There is no face zone {name}"))?.clone();
            let names = args.get("--patches").unwrap_or(name);
            let (one, two) = names.split_once(',').unwrap_or((names, names));
            let kind = args.get("--type").unwrap_or("wall");
            write(&edit::open_faces(&mesh, &zone, (one, two), kind, args.has("--apart"))?)
        }
        "export" => {
            if let Some(path) = args.get("--su2") {
                save(path, export::su2(&mesh)?.as_bytes())?;
            }
            if let Some(path) = args.get("--fluent") {
                save(path, export::fluent(&mesh).as_bytes())?;
            }
            if let Some(path) = args.get("--cgns") {
                save(path, &export::cgns_file(&mesh)?)?;
            }
            if !["--su2", "--fluent", "--cgns"].iter().any(|x| args.has(x)) {
                return Err("Say what to write: --su2, --fluent or --cgns, each with a file name".into());
            }
            Ok(())
        }
        _ => Err(format!("There is no command {command}. See stokesmesh --help")),
    }
}

fn main() {
    if let Err(e) = run() {
        eprintln!("Error: {e}");
        std::process::exit(1);
    }
}
