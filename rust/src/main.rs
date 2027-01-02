//! stokesmesh: inspect, convert, edit and export finished OpenFOAM meshes.

mod align;
mod blocks;
mod build;
mod check;
mod convert;
mod cores;
mod couple;
mod cut;
mod edit;
mod export;
mod solver;
mod fill;
mod fit;
mod guide;
mod gz;
mod hdf5;
mod improve;
mod insert;
mod layered;
mod lists;
mod mesh;
mod multiply;
mod periodic;
mod pinch;
mod place;
mod quads;
mod quality;
mod remesh;
mod rounds;
mod share;
mod sizes;
mod skin;
mod surface;
mod sweep;
mod tees;
mod tidy;
mod twins;
mod together;
mod tools;
#[cfg(test)]
mod tests;
mod vec3;
mod wrap;

use mesh::{face_geometry, Mesh, Result};
use std::path::{Path, PathBuf};
use vec3::*;

const HELP: &str = "\
stokesmesh: inspect, convert, edit and export finished OpenFOAM meshes

  stokesmesh <command> <case> [options] [-o <other case>]

Without -o the case's own mesh is replaced. Vectors are written as x,y,z and lists as a,b,c.

Looking
  check       [--cores n] [--non-orthogonality 70] [--skewness 4] [--regions-apart] [--checkmesh-only] [--times]
                                                what checkMesh checks without options, in its words, on all cores, and then what a flow
                                                solver's own check looks at, as Fluent's does. With --regions-apart a
                                                face between two of constant/cellToRegion is a wall, as it is to the solver
  quality     [--worst n] [--json file]        17 measures, where each is worst, and how many miss what flow solvers ask for
  advise      [--json]                         what is wrong, where, and what to try
  layers-seen [--json]                         how many layers each wall has, how high, and on how much of it
  commands    [name] [--json | --markdown]
                                                the commands and options, what each does, for people and programs
  fit-check   --surface a.stl [--angle 30] [--within 0.1] [--stop]
                                                whether the mesh follows the part's sharp edges, to a share of a cell

Making it better
  improve     [--non-orthogonality 65] [--skewness 3.5] [--orthogonal-quality 0.15] [--volume-ratio 50] [--flatness 0.8] [--pyramid 0.01]
              [--passes 20] [--hold-boundary] [--join] [--tries 3 | --ask] [--minutes 2]
                                                points moved until no face is over the limits. With --join, cells that stay turned
                                                over or skewed go into a neighbour or are divided
              --whole [--weights 1,1,1,1] [--rounds 5]   all of the mesh, not only its faults: angle, skewness, bent faces and
                                                jumps in size, as each counts. No measure gets a worse worst value
              [--small 0.2]                  first take out edges and cells smaller than this share of those next to them
              [--walls-too]                  layers and walls stay as they are without it
  morph       --patch name (--by x,y,z | --scale s|x,y,z [--about p] | --turn axis degrees [--about p])
              [--hold a,b]                   patches that stay; without it, those that do not touch this one
  refill      --around point --radius r      take out cells there and fill the hole again
  merge-cells a,b,c | --near point           each with its best neighbour
  move-point  number | --near point   --to x,y,z | --by x,y,z
  merge-points a b | --near point            bring two points together; by place, a point and the closest one it has an
                                             edge to. A place finds the nearest point or cell middle, so it still
                                             holds when the mesh is made again. An edit that would turn a face
                                             the wrong way is refused

Cells
  convert     --standard-shapes                tetrahedra, pyramids, prisms and hexahedra only
              --hex-core --walls a,b [--rows 3] [--layers 0]   tetrahedra near walls, hexahedra inside
              --tetrahedra | --all-hex
  keep        --cell-zone name | --box low high   [--patch name]

From a surface mesh that stays as it is (Gmsh fills the space; it has to be on the PATH)
  fill        <case> --surface a.stl [--with tetrahedra | hexcore | polyhedra | poly-hexcore | hexahedra]
              [--walls a,b] [--symmetry c,d] [--only-surface]   the second writes the surface mesh alone, to look at
              [--walls-except i,j]          every solid is a wall but these: none is forgotten. fill-bodies takes bodies here too
              [--strict]                    stop where the layers of a wall would run out on a flat one
              [--bare e,f] [--cover name]   walls without layers; the name for openings that surface-wrap covered
              [--layers n --first h1 [--ratio 1.2 | --thickness t]]   layers on the walls; they run out where they do not fit
              [--layers-on a,b n h1 ratio ...]   other layers on these walls; where two walls meet the fewest go on
              [--largest h] [--growth 0.3] [--rows 2]   cubes: the largest, how fast they grow, cells between them and the walls
              [--finer place size ...]      cells no larger than size there, growing with the distance; also for surface-remesh.
                                                A place is box:x0,y0,z0,x1,y1,z1 | ball:x,y,z,r | cylinder:x0,y0,z0,x1,y1,z1,r
                                                | cone:x0,y0,z0,x1,y1,z1,r0,r1 | near:solid,distance
              [--same-sides a,b]            two sides that repeat get the same faces, layers and all: pair-sides then joins
                                                them. Give it to surface-remesh first
              [--square g,h]                these make a box square to the axes round it all, which cubes fill right
                                                up to its sides: fewer and squarer cells in a large open flow
              [--cores n] [--filler automatic|gmsh|own] [--gmsh program] [--as-made]   all cores unless told; --as-made leaves out the repairs
                                                make a.stl with surface-remesh and look at it with surface-check first
  fill-bodies <case> --regions a,b,c --length l [--on solid length ...] [the options of surface-remesh and of fill]
                                                several bodies that touch, from constant/geometry/body_<name>.stl with solids
                                                named <name>_to_<other> where they do. One surface mesh for all of them, so
                                                both sides of a wall have the same faces. A solid that is meant on one body
                                                only is body/solid

Swept meshes (in between, cartesian2DMesh runs)
  sweep-prepare   a.stl -o ribbon.stl --size h [--direction x,y,z | --thin]
  blocks       <case> --surface a.stl --size h [--first h1 [--ratio r]] [--along h2] [--walls a,b]
               [--symmetry c,d] [--zones name=b.stl,...] [--most cells]   structured hexahedra, for a body square to three directions
                                                or one outline (four corners, round, or a ring) carried through
  sweep-finish    <case> --surface a.stl (--layers n | --size h) [--ratio r [--both-ends]] [--walls a,b]
              [--flat name]                     with --layers 1: both ends one empty patch, for a run in 2D

The whole mesh
  move        [--scale s|x,y,z] [--turn axis degrees [--about point]] [--by x,y,z]
              [--mirror normal [--about point]]
  multiply    [--levels 1] [--check] [--dry] [--as-made] [--ascii | --labels 32|64]
                                                every cell split at its corners, a cube into eight: a very large mesh from
                                                a small one. After decomposePar the pieces are done one at a time, so
                                                only one has to fit in memory. --dry makes and checks, and writes nothing
  repeat      --count n (--by x,y,z | --turn axis degrees [--about point]) [--tolerance t]
  reflect     --normal n [--about point]       the mesh and its mirror image, joined on the plane
  join        <other case> ... [--tolerance t]
  insert      --mesh <other case> [--region] --outer name [--by x,y,z] [--turn axis degrees [--about point]] [--zone name]
              [--room 1] [--as-made]       a body meshed by itself put into this mesh, first turned and moved: the cells
                                                there are taken out, and the gap up to its outside, the patch --outer, is
                                                filled with tetrahedra. --room is how wide the gap is, in cells.
                                                With --region the body is this case's region of that name
  extrude     --patch name --thickness t [--layers n] [--ratio r] [--along x,y,z]

Bodies meshed one at a time
  region-start <case> --name a            its system/a/meshDict becomes system/meshDict
  region-store <case> --name a            constant/polyMesh becomes constant/a/polyMesh
  bodies       <case> --body a cartesianMesh --body b tetMesh ... [--cores n] [--mark 30] [--improve 65 3.5]
                                                several of them at the same time, instead of start, mesher and store
  couple       <case> --regions a,b,c     join them across patches a_to_b and b_to_a, whose faces need not match

Bodies meshed as one, then cut apart along the walls they share
  share        <case> --regions a,b,c [--angle 30] [--non-orthogonality 65] [--skewness 3.5]
                                                both sides of a wall get the same faces. Each region but the last needs
                                                constant/geometry/body_<name>.stl with solids named <name>_to_<other>

  layers-start  <case> --name a           region a becomes the case's mesh, for generateBoundaryLayers to grow layers in
  layers-finish <case> --name a           and goes back with them; its shared walls stay as they were. Then couple again

Boundary
  split-patch --patch name (--angle degrees | --box low high --name new)
  merge-patches a,b,c --into name
  rename-patch old new
  patch-type  name type
  pair-sides  --patches a,b                    a periodic pair (cyclic): what leaves by one comes in by the other
  zone-from-plane --name zone --point p --normal n [--box low high]
  zone-from-patch --patch name --name zone
  cut-plane   --point p --normal n [--box low high] [--name zone | --wall patch]
                                                cells cut in two there, so the faces lie on the plane;
                                                with --wall they become a wall of no thickness in that patch
  open-faces  --zone name [--patches a,b] [--type wall] [--apart]   a wall of no thickness

Surfaces (STL files instead of a case)
  surface-check   a.stl [--json file]              holes, crossings, folds, pieces, and the worst triangle
  surface-details a.stl [--size s] [--angle 20] [--most 20] [--json file]   what is small, sharp or loose, how large and
                                                where: open holes, loose pieces, short edges, knife edges, cracks,
                                                thin walls and narrow gaps. s is a hundredth of the part unless told
  surface-clean   a.stl -o b.stl [--merge t] [--holes w] [--pieces d] [--outer-only]
                                                points within t made one, doubled triangles gone, seams whose edges do
                                                not match stitched, openings up to w wide closed,
                                                pieces up to d across gone, and what lies inside others
  surface-orient  a.stl -o b.stl                  all triangles facing the right way
  surface-wrap    a.stl -o b.stl --size h [--on solid h ...] [--growth 0.3] [--sheet solid t ...] [--gap g [--box low high]] [--inside point]
                                                a closed surface, with gaps up to g covered
  surface-leak    a.stl --size h --inside point [--json file]   the widest way out, and how wide
  surface-remesh  a.stl -o b.stl --length l [--angle 30] [--bend degrees [--shortest s]] [--passes 6]
                  [--on solid length ...] [--growth 0.3]   other lengths on some solids, growing from where they meet the rest
                  [--finer place size ...]     shorter edges in the places that fill has
                  [--across n]                 at least n triangles across a narrow face between two sharp edges, as the edge of a thin part
                  [--clearance 0.25]           shorter edges where a curved wall is close to another, so that flat triangles
                                                cut off no more than this share of the room between them; 0 for none
                  [--same-sides a,b]           side b becomes side a turned or moved, triangle for triangle
                  [--quads]                    triangles in pairs as squares, for fill --with hexahedra
  surface-pinch   a.stl -o b.stl --size s [--angle 30]   edges and faces narrower than s closed up
  surface-align   a.stl -o b.stl --patch name   turned so that this flat patch faces along an axis; then mesh, then
  align-back      <case> --surface b.stl        turns the mesh to where the part was
  surface-thicken a.stl -o b.stl --thickness t

Files
  export      [--su2 file] [--fluent file] [--cgns file] [--solids a,b]
";

struct Args {
    plain: Vec<String>,
    named: Vec<(String, Vec<String>)>,
}

/// How many words follow each option.
fn words_after(option: &str) -> Option<usize> {
    Some(match option {
        "--box" | "--turn" | "--body" | "--improve" | "--on" | "--finer" | "--sheet" => 2,
        "--layers-on" => 4,
        "--hold-boundary" | "--ask" | "--yes" | "--join" | "--whole" | "--walls-too" | "--times" | "--stop" | "--thin" | "--both-ends" | "--standard-shapes" | "--hex-core" | "--tetrahedra" | "--all-hex" | "--apart" | "--as-made" | "--quads" | "--only-surface" | "--regions-apart" | "--checkmesh-only" | "--outer-only" | "--region" | "--strict" | "--check" | "--dry" | "--ascii" | "--markdown" => 0,
        "-o" | "--worst" | "--json" | "--walls" | "--walls-except" | "--square" | "--mesh" | "--outer" | "--room" | "--rows" | "--layers" | "--cell-zone" | "--patch" | "--scale"
        | "--about" | "--by" | "--mirror" | "--count" | "--tolerance" | "--thickness" | "--ratio" | "--along"
        | "--angle" | "--name" | "--into" | "--point" | "--normal" | "--zone" | "--patches" | "--type" | "--su2"
        | "--fluent" | "--solids" | "--cgns" | "--non-orthogonality" | "--skewness" | "--pyramid" | "--orthogonal-quality" | "--volume-ratio" | "--flatness" | "--tries" | "--minutes" | "--passes" | "--around"
        | "--hold" | "--within" | "--wall" | "--regions" | "--direction" | "--surface" | "--size" | "--gap" | "--inside" | "--length" | "--bend" | "--shortest" | "--across" | "--clearance" | "--radius" | "--to" | "--first" | "--zones" | "--most" | "--symmetry" | "--cores" | "--mark" | "--flat" | "--weights" | "--rounds" | "--small" | "--same-sides"
        | "--with" | "--filler" | "--bare" | "--cover" | "--gmsh" | "--growth" | "--largest" | "--near" | "--merge" | "--holes" | "--pieces" | "--levels" | "--labels" => 1,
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
    /// Both words of every use of an option that takes two.
    fn pairs(&self, name: &str) -> Vec<(&str, &str)> {
        self.named.iter().filter(|x| x.0 == name).map(|(_, v)| (v[0].as_str(), v[1].as_str())).collect()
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
        self.get(name).map_or(Ok(otherwise), |t| whole(name, t))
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

fn whole(name: &str, text: &str) -> Result<usize> {
    text.parse().map_err(|_| format!("{name}: {text} is not a whole number"))
}

fn vector(name: &str, text: &str) -> Result<V3> {
    let v: Vec<f64> = text.split(',').map(|x| number(name, x.trim())).collect::<Result<_>>()?;
    v.try_into().map_err(|_| format!("{name}: expected three numbers as x,y,z, got {text}"))
}

fn limits(args: &Args) -> Result<improve::Limits> {
    Ok(improve::Limits {
        non_orthogonality: args.number("--non-orthogonality", 65.0)?,
        skewness: args.number("--skewness", 3.5)?,
        pyramid: args.number("--pyramid", 0.01)?,
        quality: args.number("--orthogonal-quality", 0.15)?,
        growth: args.number("--volume-ratio", 50.0)?,
        flatness: args.number("--flatness", 0.8)?,
        weight: improve::Limits::LITTLE,
        solver: false,
        both: false,
        once: false,
    })
}

fn turned(mesh: &mut Mesh, (axis, angle, about): (V3, f64, V3), times: f64) {
    edit::map_points(mesh, |p| add(turn(sub(p, about), axis, angle * times), about));
}

/// `blocks`: a mesh straight from the surface.
fn structured(case: &Path, args: &Args) -> Result<()> {
    let surface = surface::Surface::read(Path::new(args.need("--surface")?))?;
    let list = |name: &str| -> Vec<String> {
        args.get(name).map_or(vec![], |w| w.split(',').map(String::from).collect())
    };
    let mut zones: blocks::Zones = vec![];
    for zone in list("--zones") {
        let (name, path) = zone.split_once('=').ok_or(format!("--zones: {zone} is not name=surface.stl"))?;
        zones.push((name.into(), surface::Surface::read(Path::new(path))?));
    }
    let want = blocks::Want {
        size: number("--size", args.need("--size")?)?,
        first: args.number("--first", 0.0)?,
        ratio: args.number("--ratio", 1.2)?,
        along: args.number("--along", 0.0)?,
        walls: list("--walls"),
        most: args.count("--most", 50_000_000)?,
    };
    let (mut mesh, said) = blocks::build(&surface, &zones, &want)?;
    for p in mesh.patches.iter_mut().filter(|p| want.walls.contains(&p.name)) {
        p.kind = "wall".into();
    }
    let mirrors = list("--symmetry");
    for p in mesh.patches.iter_mut().filter(|p| mirrors.contains(&p.name)) {
        p.kind = "symmetry".into();
    }
    mesh.write(case)?;
    println!("{said}\n{} hexahedra", mesh.n_cells());
    for p in &mesh.patches {
        println!("  {} has {} faces", p.name, p.size);
    }
    Ok(())
}

/// How near two points are the same when meshes are joined: a tenth of the shortest edge on the boundary, because the two
/// sides of one mesh differ by a little where they were smoothed.
fn tolerance(args: &Args, mesh: &Mesh) -> Result<f64> {
    let (mut low, mut high, mut shortest) = ([f64::MAX; 3], [f64::MIN; 3], f64::MAX);
    for p in &mesh.points {
        for i in 0..3 {
            low[i] = low[i].min(p[i]);
            high[i] = high[i].max(p[i]);
        }
    }
    for f in mesh.n_internal()..mesh.faces.len() {
        let f = &mesh.faces[f];
        for (i, p) in f.iter().enumerate() {
            shortest = shortest.min(dist(mesh.points[*p as usize], mesh.points[f[(i + 1) % f.len()] as usize]));
        }
    }
    args.number("--tolerance", (0.1 * shortest).clamp(1e-9 * dist(low, high), 1e-2 * dist(low, high)))
}

/// How to fill a volume, from the options and the names on its surface. A wall shared with another body is always a
/// wall. In a case with several bodies, which `body` is then one of, a name need not be on every one of them.
fn how_to_fill(body: &str, surface: &surface::Surface, shared: &[bool], args: &Args) -> Result<fill::Wish> {
    let mut walls = vec![false; surface.names.len()];
    // Walls with layers of their own
    let mut own_layers: Vec<Option<fill::layers::How>> = vec![None; surface.names.len()];
    let mut kinds: Vec<String> = shared.iter().map(|s| if *s { "wall" } else { "patch" }.to_string()).collect();
    if let Some(not) = args.get("--walls-except") {
        if args.has("--walls") {
            return Err("--walls names the walls and --walls-except what is none: give one of the two".into());
        }
        let not: Vec<&str> = not.split(',').collect();
        if body.is_empty() {
            if let Some(name) = not.iter().find(|n| !surface.names.iter().any(|s| s == *n)) {
                return Err(format!("--walls-except: there is no solid {name}"));
            }
        }
        // Sides that cannot have layers need not be named again
        let sides = ["--square", "--same-sides"].into_iter().filter_map(|o| args.get(o)).flat_map(|w| w.split(','));
        let not: Vec<&str> = not.into_iter().chain(sides).collect();
        if body.is_empty() || !not.contains(&body) {
            for (i, solid) in surface.names.iter().enumerate() {
                if !not.iter().any(|n| fill::bodies::named(body, solid, n)) {
                    (walls[i], kinds[i]) = (true, "wall".into());
                }
            }
        }
    }
    for (option, kind, grows) in [("--walls", "wall", true), ("--symmetry", "symmetry", false), ("--bare", "wall", false)] {
        for name in args.get(option).into_iter().flat_map(|w| w.split(',')) {
            let Some(i) = surface.names.iter().position(|n| fill::bodies::named(body, n, name)) else {
                if body.is_empty() {
                    return Err(format!("There is no solid {name}"));
                }
                continue;
            };
            walls[i] = grows;
            kinds[i] = kind.into();
        }
    }
    for (_, v) in args.named.iter().filter(|x| x.0 == "--layers-on") {
        let how = layers_of(whole("--layers-on", &v[1])?, number("--layers-on", &v[2])?, number("--layers-on", &v[3])?, None)?;
        let mut found = false;
        for name in v[0].split(',') {
            for i in (0..walls.len()).filter(|i| fill::bodies::named(body, &surface.names[*i], name)) {
                (walls[i], kinds[i], own_layers[i], found) = (true, "wall".into(), Some(how), true);
            }
        }
        if !found && body.is_empty() {
            return Err(format!("There is no solid {}", v[0]));
        }
    }
    let mut square = vec![];
    for name in args.get("--square").into_iter().flat_map(|w| w.split(',')) {
        match surface.names.iter().position(|n| fill::bodies::named(body, n, name)) {
            Some(i) if walls[i] && (args.count("--layers", 0)? > 0 || own_layers[i].is_some()) => {
                return Err(format!("{name} cannot have layers and be a side of the --square box"));
            }
            Some(i) => square.push(i as u32),
            None if body.is_empty() => return Err(format!("There is no solid {name}")),
            None => {}
        }
    }
    // The edge of an even triangle of the usual area, those of a box that is not meshed left out
    let own: Vec<usize> = (0..surface.triangles.len()).filter(|t| !square.contains(&surface.solid[*t])).collect();
    let mean = (own.iter().map(|t| norm(surface.area(*t))).sum::<f64>() / own.len().max(1) as f64 * 2.31).sqrt();
    let quads = args.get("--with") == Some("hexahedra");
    // Hexahedra as high as they are wide, when nothing is said of layers. Half a square's area is a triangle's
    let count = args.count("--layers", if quads { 3 } else { 0 })?;
    let mut every = None;
    if count > 0 {
        let first = if quads && args.get("--first").is_none() { 0.93 * mean } else { number("--first", args.need("--first")?)? };
        let ratio = args.number("--ratio", if quads && args.get("--layers").is_none() { 1.0 } else { 1.2 })?;
        let total = args.get("--thickness").map(|t| number("--thickness", t)).transpose()?;
        every = Some(layers_of(count, first, ratio, total)?);
        if !walls.contains(&true) && body.is_empty() {
            return Err("--layers needs --walls, the solids they grow from, or --walls-except, all but some".into());
        }
    }
    let grows: Vec<Option<fill::layers::How>> =
        own_layers.iter().zip(&walls).map(|(own, wall)| own.or(every.filter(|_| *wall))).collect();
    if args.has("--walls-except") {
        let of = |with: bool| {
            let names: Vec<&str> = surface.names.iter().zip(&grows).filter(|x| x.1.is_some() == with).map(|x| x.0.as_str()).collect();
            if names.is_empty() { "none".into() } else { names.join(", ") }
        };
        let whose = if body.is_empty() { String::new() } else { format!("{body}: ") };
        println!("{whose}layers on {}; no layers on {}", of(true), of(false));
    }
    let layers = grows.iter().any(Option::is_some).then(|| {
        let held = shared.iter().zip(&grows).map(|(s, w)| *s && w.is_none()).collect();
        fill::layers::Wish { walls: grows, held }
    });
    let with = match args.get("--with").unwrap_or("tetrahedra") {
        "tetrahedra" => fill::With::Tetrahedra,
        "hexcore" | "hexahedra" => fill::With::Hexcore,
        "polyhedra" => fill::With::Polyhedra,
        "poly-hexcore" => fill::With::PolyHexcore,
        other => return Err(format!("--with {other}: choose tetrahedra, hexcore, polyhedra, poly-hexcore or hexahedra")),
    };
    let core = fill::core::Wish {
        largest: args.number("--largest", 4.0 * mean)?,
        growth: args.number("--growth", 0.3)?,
        rows: args.number("--rows", 2.0)?,
    };
    let finer = if body.is_empty() { finer(args, surface)? } else { Default::default() };
    let repair = if args.has("--as-made") { None } else { Some(limits(args)?) };
    let gmsh = args.get("--gmsh").unwrap_or("gmsh").into();
    let filler = fill::space::Filler::named(args.get("--filler"))?;
    let wish = fill::Wish { with, layers, quads, gmsh, filler, kinds, shared: shared.to_vec(), core, finer, square, repair, same: None };
    if args.has("--strict") {
        let short = fill::cut_short(surface, &wish, body);
        if !short.is_empty() {
            return Err(format!("No mesh was made, because of --strict:\n{}", short.trim_end()));
        }
    }
    Ok(wish)
}

fn layers_of(count: usize, first: f64, ratio: f64, total: Option<f64>) -> Result<fill::layers::How> {
    let total = total.unwrap_or((0..count).map(|k| first * ratio.powi(k as i32)).sum());
    if !(first > 0.0 && ratio >= 1.0 && total >= first) || count == 0 || count > 200 {
        return Err("Layers need --first above zero, --ratio of at least 1 and --thickness not below --first".into());
    }
    Ok(fill::layers::How { count, first, total })
}

/// The two solids of `--same-sides a,b`.
fn same_sides(args: &Args, surface: &surface::Surface) -> Result<Option<(u32, u32)>> {
    let Some(names) = args.get("--same-sides") else { return Ok(None) };
    let find = |name: &str| {
        let i = surface.names.iter().position(|n| n == name);
        i.map(|i| i as u32).ok_or(format!("--same-sides {names}: there is no solid {name}"))
    };
    let (a, b) = names.split_once(',').ok_or("--same-sides needs two names as a,b")?;
    match (find(a)?, find(b)?) {
        (a, b) if a == b => Err("--same-sides needs two different sides".into()),
        both => Ok(Some(both)),
    }
}

/// The places of `--finer`.
fn finer(args: &Args, surface: &surface::Surface) -> Result<sizes::Sizes> {
    let mut finer = sizes::Sizes::new(args.number("--growth", 0.3)?);
    for (text, size) in args.pairs("--finer") {
        if !finer.add(text, number("--finer", size)?, surface, |s, name| surface.names[s as usize] == name)? {
            return Err(format!("--finer {text}: there is no solid of that name"));
        }
    }
    Ok(finer)
}

/// A volume mesh from a surface mesh that is kept as it is.
fn fill_volume(case: &Path, args: &Args) -> Result<()> {
    let mut surface = surface::Surface::read(Path::new(args.need("--surface")?))?;
    // Layers would grow into a body that faces the wrong way, and its inside would be filled as well
    let turned = surface::orient(&mut surface);
    if turned > 0 {
        println!("{turned} triangles faced the wrong way and were turned round");
    }
    fill::par::use_threads(args.count("--cores", 0)?);
    if let Some(say) = skin::narrow(&surface) {
        println!("{say}");
    }
    let mut covered = None;
    if let (Some(name), Some(i)) = (args.get("--cover"), surface.names.iter().position(|n| n == "cover")) {
        if surface.names.iter().any(|n| n == name) {
            return Err(format!("There is a solid {name} already"));
        }
        surface.names[i] = name.into();
        covered = Some(i);
    }
    let mut wish = how_to_fill("", &surface, &vec![false; surface.names.len()], args)?;
    if let Some((a, b)) = same_sides(args, &surface)? {
        for s in [a, b] {
            if wish.layers.as_ref().is_some_and(|l| l.walls[s as usize].is_some()) || wish.square.contains(&s) {
                return Err(format!("--same-sides: {} cannot have layers or be a side of the --square box", surface.names[s as usize]));
            }
            // Faces that depend on nothing but the surface come out alike
            wish.shared[s as usize] = true;
        }
        if wish.quads {
            return Err("--same-sides is not for --with hexahedra: sweep the body from one side to the other".into());
        }
        wish.same = Some((a, b));
    }
    if let Some(i) = covered {
        wish.kinds[i] = "wall".into();
    }
    let to = args.get("-o").map_or(case.to_path_buf(), PathBuf::from);
    if args.has("--only-surface") {
        fill::only_surface(&surface, &wish.kinds).write(&to)?;
        println!("The surface mesh alone, {} triangles, written to {}", surface.triangles.len(), to.display());
        return Ok(());
    }
    let (mesh, said) = fill::fill(case, &surface, &wish)?;
    let asked = quality::asked(&mesh);
    print!("{said}{}", quality::against(&asked));
    let write = |mesh: &Mesh| -> Result<()> {
        mesh.write(&to)?;
        println!("{} cells, {} faces, {} points written to {}", mesh.n_cells(), mesh.faces.len(), mesh.points.len(), to.display());
        Ok(())
    };
    // On the disk before any question: whatever the answer, there is a mesh
    write(&mesh)?;
    if wish.repair.is_none() || rounds::missed(&asked) == 0 {
        return Ok(());
    }
    let shared: Vec<&String> = surface.names.iter().zip(&wish.shared).filter(|x| *x.1).map(|x| x.0).collect();
    let better = more_rounds(&mesh, args, |p| shared.contains(&&p.name), &to)?;
    better.map_or(Ok(()), |m| write(&m))
}

/// How long one round of repairs may take.
fn minutes(args: &Args) -> Result<std::time::Duration> {
    let m = args.number("--minutes", 2.0)?;
    if m > 0.0 && m <= 1e5 { Ok(std::time::Duration::from_secs_f64(60.0 * m)) } else { Err("--minutes has to be above zero".into()) }
}

/// Ask what to do with a mesh that misses a target, or with `--tries` do it. The limits are those of the repairs, without
/// the one for small pyramids, which polyhedra have as they should.
fn more_rounds(mesh: &Mesh, args: &Args, held: impl Fn(&mesh::Patch) -> bool + Sync, at: &Path) -> Result<Option<Mesh>> {
    let mut limits = limits(args)?;
    limits.pyramid *= 1e-3;
    if args.get("--tries").is_some() {
        return Ok(rounds::go_on(mesh, limits, held, rounds::Until::Tries(args.count("--tries", 1)?), None, minutes(args)?));
    }
    if args.has("--yes") || !rounds::someone_there() {
        println!("To get the rest better: stokesmesh improve {} --tries 3", at.display());
        return Ok(None);
    }
    let person = rounds::Person::new();
    if !person.wants_more(|| Ok(guide::advise(mesh, false)))? {
        return Ok(None);
    }
    Ok(rounds::go_on(mesh, limits, held, rounds::Until::Asked, Some(&person), minutes(args)?))
}

/// Several bodies, each filled from the one surface mesh they share.
fn fill_bodies(case: &Path, args: &Args) -> Result<()> {
    fill::par::use_threads(args.count("--cores", 0)?);
    if args.get("--with") == Some("hexahedra") {
        return Err("Hexahedra have squares on the walls, which a body behind them cannot share: choose another --with".into());
    }
    let length = number("--length", args.need("--length")?)?;
    if length <= 0.0 {
        return Err("--length has to be above zero".into());
    }
    let order = fill::bodies::Order {
        names: args.need("--regions")?.split(',').collect(),
        triangles: remesh::Wish {
            length,
            angle: args.number("--angle", 30.0)?,
            turn: args.number("--bend", 0.0)?,
            shortest: args.number("--shortest", 0.1 * length)?,
            gap: args.number("--clearance", 0.25)?,
            across: args.number("--across", 0.0)?,
            across_on: None,
            passes: args.count("--passes", 6)?,
            on: vec![],
            growth: args.number("--growth", 0.3)?,
            finer: Default::default(),
            same: None,
        },
        finer: args.pairs("--finer").into_iter().map(|(t, l)| Ok((t.to_string(), number("--finer", l)?))).collect::<Result<_>>()?,
        on: args.pairs("--on").into_iter().map(|(n, l)| Ok((n.to_string(), number("--on", l)?))).collect::<Result<_>>()?,
        only_surface: args.has("--only-surface"),
        known: args.get("--walls-except").into_iter().flat_map(|w| w.split(',')).collect(),
    };
    print!("{}", fill::bodies::mesh(case, &order, |body, shell, shared| how_to_fill(body, shell, shared, args))?);
    Ok(())
}

fn run() -> Result<()> {
    let mut words: Vec<String> = std::env::args().skip(1).collect();
    if words == ["--version"] {
        println!("stokesmesh {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if words.is_empty() || words.iter().any(|w| w == "--help" || w == "-h" || w == "help") {
        print!("{HELP}");
        return Ok(());
    }
    let command = words.remove(0);
    // Bare --json prints: `advise` and `commands` have nothing else to say
    let json = matches!(command.as_str(), "advise" | "commands" | "layers-seen") && words.iter().any(|w| w == "--json");
    if json {
        words.retain(|w| w != "--json");
    }
    let args = Args::parse(words)?;
    if command == "commands" {
        let how = if json { guide::As::Json } else if args.has("--markdown") { guide::As::Page } else { guide::As::Lines };
        print!("{}", guide::commands(HELP, args.plain.first().map(String::as_str), how)?);
        return Ok(());
    }
    if command.starts_with("surface-") || command == "sweep-prepare" {
        return on_surface(&command, &args);
    }
    let case = PathBuf::from(args.plain(0, "The case folder")?);
    match command.as_str() {
        "blocks" => return structured(&case, &args),
        "fill" => return fill_volume(&case, &args),
        "fill-bodies" => return fill_bodies(&case, &args),
        "region-start" => return couple::start(&case, args.need("--name")?),
        "layers-start" => return couple::layers_start(&case, args.need("--name")?),
        "layers-finish" => return couple::layers_finish(&case, args.need("--name")?, limits(&args)?),
        "region-store" => return couple::store(&case, args.need("--name")?),
        "align-back" => {
            let mut mesh = Mesh::read(&case)?;
            align::back(&mut mesh, &align::load(&Path::new(args.need("--surface")?).with_extension("turn"))?);
            return mesh.write(&case);
        }
        "bodies" => {
            let improve = args.pairs("--improve").first().copied();
            for w in args.get("--mark").into_iter().chain(improve.into_iter().flat_map(|x| [x.0, x.1])) {
                number("--mark and --improve", w)?;
            }
            let plan = together::Plan {
                bodies: args.pairs("--body"),
                cores: args.count("--cores", 1)?,
                mark: args.get("--mark"),
                improve,
            };
            println!("{}", together::mesh(&case, &plan)?);
            return Ok(());
        }
        "couple" => {
            let names: Vec<&str> = args.need("--regions")?.split(',').collect();
            print!("{}", couple::couple(&case, &names)?);
            return Ok(());
        }
        "share" => {
            let names: Vec<&str> = args.need("--regions")?.split(',').collect();
            print!("{}", share::share(&case, &names, args.number("--angle", 30.0)?, limits(&args)?)?);
            return Ok(());
        }
        _ => {}
    }
    cores::set(args.count("--cores", 0)?);
    fill::par::use_threads(args.count("--cores", 0)?);
    if command == "multiply" {
        let limits = check::Limits { non_orthogonality: 70.0, skewness: 4.0, regions: vec![], checkmesh_only: false };
        let wish = multiply::Wish {
            times: args.count("--levels", 1)?,
            check: (args.has("--check") || args.has("--dry")).then_some(&limits),
            dry: args.has("--dry"),
            as_made: args.has("--as-made"),
            format: match (args.has("--ascii"), args.count("--labels", 32)?) {
                (true, _) => mesh::Format::Text,
                (_, 32) => mesh::Format::Binary,
                (_, 64) => mesh::Format::Wide,
                _ => return Err("--labels is 32 or 64, as OpenFOAM was built".into()),
            },
        };
        let to = args.get("-o").map_or(case.clone(), PathBuf::from);
        return match multiply::multiply(&case, &to, &wish, &mut |line| println!("{line}"))? {
            0 => Ok(()),
            n => Err(format!("{n} faults were found")),
        };
    }
    let ask = command == "improve" && args.has("--ask");
    let person = (ask && rounds::someone_there()).then(rounds::Person::new);
    if ask {
        // The mesher has said how the mesh stands. A large one takes a while to read: only when it is wanted
        let advise = || Ok(guide::advise(&Mesh::read(&case)?, false));
        if !person.as_ref().map_or(Ok(false), |p| p.wants_more(advise))? {
            return Ok(());
        }
    }
    if args.has("--times") {
        cores::time_stages();
    }
    let mut mesh = Mesh::read(&case)?;
    let at = case.clone();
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
        "check" => {
            let limits = check::Limits {
                non_orthogonality: args.number("--non-orthogonality", 70.0)?,
                skewness: args.number("--skewness", 4.0)?,
                regions: if args.has("--regions-apart") { couple::regions(&at)? } else { vec![] },
                checkmesh_only: args.has("--checkmesh-only"),
            };
            check::check(&mesh, &limits, &mut |line| println!("{line}"))?;
            // Handing back a large mesh piece by piece takes longer than leaving it to the system
            std::io::Write::flush(&mut std::io::stdout()).map_err(|e| e.to_string())?;
            std::process::exit(0)
        }
        "layers-seen" => {
            let text = layered::report(&mesh, json);
            if json && text == "[]" {
                eprintln!("No patch of this mesh is of type wall; set it with patch-type");
            }
            println!("{}", text.trim_end());
            Ok(())
        }
        "advise" => {
            print!("{}", guide::advise(&mesh, json));
            Ok(())
        }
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
        "improve" => {
            let (limits, passes, hold) = (limits(&args)?, args.count("--passes", 20)?, args.has("--hold-boundary"));
            let apart = !(mesh.cell_zones.is_empty() && mesh.face_zones.is_empty());
            if ask || args.get("--tries").is_some() {
                let until = if ask { rounds::Until::Asked } else { rounds::Until::Tries(args.count("--tries", 1)?) };
                let limits = improve::Limits { pyramid: 1e-3 * limits.pyramid, ..limits };
                if !ask {
                    print!("{}", quality::against(&quality::asked(&mesh)));
                }
                return match rounds::go_on(&mesh, limits, |_| hold, until, person.as_ref(), minutes(&args)?) {
                    Some(new) => write(&new),
                    None => {
                        println!("The mesh stays as it is");
                        Ok(())
                    }
                };
            }
            if let Some(share) = args.get("--small") {
                let share = number("--small", share)?;
                if !(share > 0.0 && share < 1.0) {
                    return Err("--small is a share of the edges or cells next to it, between 0 and 1".into());
                }
                if apart {
                    return Err("--small is for meshes without named sets of cells or faces: they would not fit the new cells".into());
                }
                let (new, taken) = improve::small::take_out(&mesh, share, limits, args.has("--walls-too"))?;
                println!("{} short edges and {} small cells taken out", taken.edges, taken.cells);
                mesh = new;
            }
            if args.has("--whole") {
                let list = args.get("--weights").unwrap_or("1,1,1,1");
                let of: Vec<f64> = list.split(',').map(|x| number("--weights", x)).collect::<Result<_>>()?;
                let [angle, skewness, bent, ratio] = of[..] else {
                    return Err("--weights takes four numbers: angle,skewness,bent faces,volume ratio".into());
                };
                let weights = improve::whole::Weights { angle, skewness, bent, ratio };
                let wish = improve::whole::Wish { weights, limits, rounds: args.count("--rounds", 5)?, walls_too: args.has("--walls-too") };
                let (new, moved) = improve::whole::settle(&mesh, &wish);
                print!("{moved} points moved\n{}", improve::whole::compare(&mesh, &new));
                return write(&new);
            }
            let done = if args.has("--join") {
                if apart {
                    return Err("--join is for meshes without named sets of cells or faces: they would not fit the new cells".into());
                }
                improve::repair(&mesh, limits, passes, |_| hold)
            } else {
                improve::improve(&mesh, limits, passes, |_| hold)
            };
            if done.changed > 0 {
                println!("{} cells joined with a neighbour or divided", done.changed);
            }
            println!("{} faces over the limits before, {} after; {} points moved", done.bad_before, done.bad_after, done.moved);
            print!("{}", quality::against(&quality::asked(&done.mesh)));
            write(&done.mesh)
        }
        "morph" => {
            let i = mesh.patch(args.need("--patch")?)?;
            let faces = mesh.patches[i].start..mesh.patches[i].start + mesh.patches[i].size;
            let points: std::collections::BTreeSet<u32> = faces.flat_map(|f| mesh.faces[f].iter().copied()).collect();
            let about = args.point("--about")?.unwrap_or([0.0; 3]);
            let scale = match args.get("--scale") {
                Some(s) if s.contains(',') => vector("--scale", s)?,
                Some(s) => [number("--scale", s)?; 3],
                None => [1.0; 3],
            };
            let (turns, by) = (args.turn()?, args.point("--by")?.unwrap_or([0.0; 3]));
            let held = match args.get("--hold") {
                Some(list) => ids(&mesh, list)?,
                None => (0..mesh.patches.len())
                    .filter(|j| {
                        let p = &mesh.patches[*j];
                        *j != i && !(p.start..p.start + p.size).any(|f| mesh.faces[f].iter().any(|q| points.contains(q)))
                    })
                    .collect(),
            };
            let moves = points
                .into_iter()
                .map(|p| {
                    let old = mesh.points[p as usize];
                    let mut d = sub(old, about);
                    d = [d[0] * scale[0], d[1] * scale[1], d[2] * scale[2]];
                    if let Some((axis, angle, _)) = turns {
                        d = turn(d, axis, angle);
                    }
                    (p, sub(add(add(d, about), by), old))
                })
                .collect();
            improve::morph(&mut mesh, &moves, &held);
            write(&mesh)
        }
        "refill" => {
            let at = args.point("--around")?.ok_or("--around is missing")?;
            let radius = number("--radius", args.need("--radius")?)?;
            let centres = mesh.geometry().cell_centre;
            let group: Vec<u32> = (0..mesh.n_cells() as u32).filter(|c| dist(centres[*c as usize], at) <= radius).collect();
            if group.is_empty() {
                return Err("No cells have their middle there".into());
            }
            println!("{} cells taken out", group.len());
            write(&improve::refill(&mesh, &[group])?)
        }
        "merge-cells" if args.has("--near") => {
            let c = place::cell(&mesh, args.point("--near")?.unwrap_or_default());
            println!("Cell {c} becomes one with a neighbour");
            let new = improve::merge_cells(&mesh, &[c])?;
            place::sound(&mesh, &new)?;
            write(&new)
        }
        "merge-cells" => {
            let list = args.plain(1, "The list of cells")?;
            let cells: Vec<u32> = list.split(',').map(|x| x.parse().map_err(|_| format!("{x} is not a cell number"))).collect::<Result<_>>()?;
            if cells.iter().any(|c| *c as usize >= mesh.n_cells()) {
                return Err("There is no cell with that number".into());
            }
            write(&improve::merge_cells(&mesh, &cells)?)
        }
        "move-point" | "merge-points" => {
            let point = |i: usize| -> Result<u32> {
                let t = args.plain(i, "A point number")?;
                t.parse().ok().filter(|p| (*p as usize) < mesh.points.len()).ok_or(format!("There is no point {t}"))
            };
            let near = args.point("--near")?.map(|at| place::point(&mesh, at));
            if command == "move-point" {
                let i = near.map_or_else(|| point(1), Ok)? as usize;
                let old = mesh.points[i];
                let new = match (args.point("--to")?, args.point("--by")?) {
                    (Some(to), None) => to,
                    (None, Some(by)) => add(old, by),
                    _ => return Err("Say where to: --to a place, or --by a distance".into()),
                };
                println!("Point {i} moves by {:.6e}", dist(old, new));
                let before = mesh.clone();
                mesh.points[i] = new;
                place::sound(&before, &mesh)?;
                return write(&mesh);
            }
            let (a, b) = match near {
                Some(p) => (p, place::closest(&mesh, p).ok_or("That point has no edges")?),
                None => (point(1)?, point(2)?),
            };
            let inner = |p: u32| !(mesh.n_internal()..mesh.faces.len()).any(|f| mesh.faces[f].contains(&p));
            let (pa, pb) = (mesh.points[a as usize], mesh.points[b as usize]);
            // A point on the boundary stays there
            let at = match (inner(a), inner(b)) {
                (true, false) => pb,
                (false, true) => pa,
                _ => mul(add(pa, pb), 0.5),
            };
            println!("Points {a} and {b} become one");
            let new = improve::merge_points(&mesh, a, b, at)?;
            place::sound(&mesh, &new)?;
            write(&new)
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
        "sweep-finish" => {
            let from = Path::new(args.need("--surface")?);
            let surface = surface::Surface::read(from)?;
            let ribbon = from.with_file_name("ribbon.sweep");
            let w = sweep::load(&ribbon)?;
            let n = match args.get("--size") {
                Some(h) => ((w.to - w.from) / number("--size", h)?).ceil().clamp(1.0, 1e5) as usize,
                None => args.count("--layers", 0)?,
            };
            if n == 0 {
                return Err("--layers has to be one or more".into());
            }
            if args.get("--flat").is_some() && n != 1 {
                return Err("--flat is for one layer: --layers 1".into());
            }
            let at = sweep::heights(n, args.number("--ratio", 1.0)?, args.has("--both-ends"));
            let mut new = sweep::finish(&mesh, &surface, &w, &at, args.get("--flat"))?;
            let walls: Vec<&str> = args.get("--walls").map_or(vec![], |w| w.split(',').collect());
            for p in new.patches.iter_mut().filter(|p| walls.contains(&p.name.as_str())) {
                p.kind = "wall".into();
            }
            write(&new)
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
        "insert" => {
            // Of a case, or of a region of this one
            let from = args.need("--mesh")?;
            let mut body = if args.has("--region") {
                Mesh::read_from(&couple::region(&at, from)?.join("polyMesh"))?
            } else {
                Mesh::read(Path::new(from))?
            };
            if let Some(t) = args.turn()? {
                turned(&mut body, t, 1.0);
            }
            if let Some(by) = args.point("--by")? {
                edit::map_points(&mut body, |p| add(p, by));
            }
            let wish = insert::Wish {
                outer: args.need("--outer")?,
                zone: args.get("--zone"),
                room: args.number("--room", 1.0)?.max(0.3),
                gmsh: args.get("--gmsh").unwrap_or("gmsh"),
                filler: fill::space::Filler::named(args.get("--filler"))?,
            };
            let (new, said) = insert::insert(&at, &mesh, &body, &wish)?;
            print!("{said}");
            if args.has("--as-made") {
                return write(&new);
            }
            let done = improve::improve(&new, limits(&args)?, 12, |_| false);
            println!("{} faces over the limits before the repairs, {} after", done.bad_before, done.bad_after);
            write(&done.mesh)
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
        "reflect" => {
            let n = args.point("--normal")?.ok_or("--normal is missing")?;
            let mut other = mesh.clone();
            edit::mirror(&mut other, args.point("--about")?.unwrap_or([0.0; 3]), n);
            let near = tolerance(&args, &mesh)?;
            let (new, joined) = edit::join(&[mesh, other], near)?;
            if joined == 0 {
                return Err("The mesh has no faces on that plane to join its mirror image to".into());
            }
            println!("{joined} faces joined on the plane");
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
                if n == 0 {
                    return Err("No face of that patch has its middle in the box; nothing is changed".into());
                }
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
        "pair-sides" => {
            let (a, b) = args.need("--patches")?.split_once(',').ok_or("--patches needs two names as a,b")?;
            let (a, b) = (mesh.patch(a)?, mesh.patch(b)?);
            println!("{}", periodic::pair(&mut mesh, a, b)?);
            write(&mesh)
        }
        "fit-check" => {
            let part = surface::Surface::read(Path::new(args.need("--surface")?))?;
            let within = args.number("--within", 0.1)?;
            let fit = fit::check(&mesh, &part, args.number("--angle", 30.0)?, within)?;
            println!("{} points tried along the part's sharp edges, {} missed", fit.tried, fit.missed);
            let (share, away, p) = fit.worst;
            println!("furthest: {away:.4e} m, {share:.2} of the cell there, at ({:.6} {:.6} {:.6})", p[0], p[1], p[2]);
            for (share, p) in fit.places.iter().take(20) {
                println!("  {share:.2} of a cell at ({:.6} {:.6} {:.6})", p[0], p[1], p[2]);
            }
            if fit.missed > 0 && args.has("--stop") {
                return Err(format!(
                    "The mesh misses {} of the part's sharp edges, the worst by {share:.2} of a cell at ({:.4} {:.4} {:.4}). \
                     Mark the sharp edges, or use smaller cells there",
                    fit.places.len(), p[0], p[1], p[2]
                ));
            }
            Ok(())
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
        "cut-plane" => {
            let p = args.point("--point")?.ok_or("--point is missing")?;
            let n = unit(args.point("--normal")?.ok_or("--normal is missing")?);
            let inside = args.inside()?;
            let within = |c: V3| inside.as_ref().map_or(true, |f| f(c));
            let done = cut::cut(&mesh, &cut::Plane { point: p, normal: n }, within)?;
            println!("{} cells cut", done.cells);
            if done.left > 0 {
                println!("Warning: {} cells there could not be cut, so the plane has holes", done.left);
            }
            mesh = done.mesh;
            let zone = cut::faces_on(&mesh, p, n, within);
            if zone.is_empty() {
                return Err("The plane does not cross the mesh there".into());
            }
            println!("{} faces lie in the plane", zone.len());
            if let Some(patch) = args.get("--wall") {
                let kind = mesh.patches.iter().find(|q| q.name == patch).map_or("wall".into(), |q| q.kind.clone());
                return write(&edit::open_faces(&mesh, &zone, (patch, patch), &kind, false)?);
            }
            mesh.face_zones.insert(args.get("--name").unwrap_or("plane").into(), zone);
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
            let solids: Option<Vec<&str>> = args.get("--solids").map(|s| s.split(',').collect());
            if let Some(path) = args.get("--fluent") {
                save(path, export::fluent(&mesh, solids.as_deref())?.as_bytes())?;
            }
            if let Some(path) = args.get("--cgns") {
                save(path, &export::cgns_file(&mesh, solids.as_deref())?)?;
            }
            if !["--su2", "--fluent", "--cgns"].iter().any(|x| args.has(x)) {
                return Err("Say what to write: --su2, --fluent or --cgns, each with a file name".into());
            }
            Ok(())
        }
        _ => Err(format!("There is no command {command}. See stokesmesh --help")),
    }
}

fn on_surface(command: &str, args: &Args) -> Result<()> {
    let s = surface::Surface::read(Path::new(args.plain(0, "The STL file")?))?;
    let write = |new: &surface::Surface| -> Result<()> {
        let to = args.need("-o")?;
        new.write(Path::new(to))?;
        println!("{} triangles, {} points written to {to}", new.triangles.len(), new.points.len());
        Ok(())
    };
    let size = |name: &str| number(name, args.need(name)?);
    let list = |p: V3| format!("[{}, {}, {}]", p[0], p[1], p[2]);
    let text = match command {
        "surface-check" => {
            let c = surface::check(&s);
            let q = skin::quality(&s);
            let places: Vec<String> =
                c.crossings.iter().take(20).map(|(t, _)| list(mean(s.corners(*t as usize)))).collect();
            format!(
                "{{\"triangles\": {}, \"points\": {}, \"pieces\": {}, \"closed\": {}, \"volume\": {}, \"open_edges\": {}, \
                 \"crowded_edges\": {}, \"turned_edges\": {}, \"doubled\": {}, \"crossings\": {}, \"crossings_at\": [{}], \"folds\": {}, \"smallest_angle\": {}, \"under_ten_degrees\": {}, \
                 \"shortest_edge\": {}, \"longest_edge\": {}, \"worst_at\": {}}}\n",
                s.triangles.len(),
                s.points.len(),
                c.pieces,
                c.open_edges == 0 && c.crowded_edges == 0,
                s.volume(),
                c.open_edges,
                c.crowded_edges,
                c.turned_edges,
                c.doubled,
                c.crossings.len(),
                places.join(", "),
                skin::folds(&s).len(),
                q.angle,
                q.under_ten,
                q.shortest,
                q.longest,
                list(q.at)
            )
        }
        "surface-details" => {
            let (low, high) = surface::bounds(s.points.iter().copied());
            let limits = tidy::Limits { size: args.number("--size", 0.01 * dist(low, high))?, angle: args.number("--angle", 20.0)? };
            let most = args.count("--most", 20)?;
            let rows: Vec<String> = tidy::details(&s, &limits)
                .iter()
                .map(|f| {
                    let some = tidy::apart(&f.list, most, limits.size);
                    let places: Vec<String> = some.iter().map(|d| format!("{{\"size\": {:.6e}, \"at\": {}}}", d.size, list(d.at))).collect();
                    let ends = |d: Option<&tidy::Detail>| d.map_or("null".into(), |d| format!("{:.6e}", d.size));
                    format!(
                        "{{\"kind\": \"{}\", \"count\": {}, \"smallest\": {}, \"largest\": {}, \"size_is\": \"{}\", \"try\": \"{}\", \"list\": [\n{}]}}",
                        f.kind,
                        f.list.len(),
                        ends(f.list.first()),
                        ends(f.list.last()),
                        f.means,
                        f.cure,
                        places.join(",\n")
                    )
                })
                .collect();
            format!(
                "{{\"size\": {}, \"angle\": {}, \"part_size\": {}, \"details\": [\n{}]}}\n",
                limits.size,
                limits.angle,
                dist(low, high),
                rows.join(",\n")
            )
        }
        "surface-clean" => {
            let wish = tidy::Wish {
                merge: args.number("--merge", 0.0)?,
                holes: args.number("--holes", 0.0)?,
                pieces: args.number("--pieces", 0.0)?,
                outer_only: args.has("--outer-only"),
            };
            let (mut new, said) = tidy::clean(&s, &wish);
            if new.triangles.is_empty() {
                return Err("Nothing would be left; nothing is written".into());
            }
            let turned = surface::orient(&mut new);
            println!(
                "{} points merged, {} doubled triangles, {} small pieces and {} inside others gone, {} seams stitched, {} holes closed, {} left open, {turned} triangles turned round",
                said.merged, said.doubled, said.pieces, said.inner, said.seams, said.closed, said.open
            );
            println!("The volume was {} and is {}", s.volume(), new.volume());
            return write(&new);
        }
        "surface-leak" => {
            let h = size("--size")?;
            let inside = args.point("--inside")?.ok_or("--inside is missing")?;
            let tree = surface::Tree::new(&s);
            let grid = wrap::Grid::new(&s, &tree, h, args.number("--gap", 20.0 * h)?)?;
            match wrap::leak(&grid, inside)? {
                None => format!("{{\"open\": false, \"none_wider_than\": {h}}}\n"),
                Some(l) => format!(
                    "{{\"open\": true, \"width\": {}, \"narrowest\": {}, \"way\": [\n{}]}}\n",
                    l.width,
                    list(l.narrowest),
                    l.way.iter().map(|p| list(*p)).collect::<Vec<_>>().join(",\n")
                ),
            }
        }
        "sweep-prepare" => {
            let w = sweep::find(&s, args.point("--direction")?, args.has("--thin"))?;
            let out = sweep::ribbon(&s, &w, size("--size")?)?;
            sweep::save(&Path::new(args.need("-o")?).with_extension("sweep"), &w)?;
            println!("Swept along {} over a length of {}", list(w.direction), w.to - w.from);
            return write(&out);
        }
        "surface-orient" => {
            let mut new = s;
            println!("{} triangles turned round", surface::orient(&mut new));
            return write(&new);
        }
        "surface-wrap" => {
            let only = match args.named.iter().find(|x| x.0 == "--box") {
                Some((_, v)) => Some((vector("--box", &v[0])?, vector("--box", &v[1])?)),
                None => None,
            };
            let (h, gap) = (size("--size")?, args.number("--gap", 0.0)?);
            let on = args.pairs("--on").into_iter().map(|(name, l)| {
                let which = s.names.iter().position(|n| n == name).ok_or(format!("There is no solid {name}"))?;
                Ok((which as u32, number("--on", l)?))
            });
            let finer = wrap::Finer { on: on.collect::<Result<_>>()?, growth: args.number("--growth", 0.3)? };
            let sheets = args.pairs("--sheet").into_iter().map(|(name, t)| {
                let which = s.names.iter().position(|n| n == name).ok_or(format!("There is no solid {name}"))?;
                Ok((which as u32, number("--sheet", t)?))
            });
            let sheets = sheets.collect::<Result<Vec<_>>>()?;
            let s = wrap::thickened(&s, &sheets);
            let new = wrap::wrap(&s, h, &finer, gap, args.point("--inside")?, only)?;
            let followed = wrap::followed(&s, &new, h, &finer);
            let open: std::collections::HashSet<u32> =
                s.sides().chunk_by(surface::same_edge).filter(|l| l.len() == 1).map(|l| s.solid[l[0].2 as usize]).collect();
            for (i, (name, share)) in s.names.iter().zip(followed).enumerate().filter(|x| x.1 .1 < 0.5) {
                let why = if open.contains(&(i as u32)) {
                    let own = finer.on.iter().find(|x| x.0 as usize == i).map_or(h, |x| x.1);
                    format!("Its triangles are open: if it is a sheet, --sheet {name} {} gives it a thickness", 2.5 * own)
                } else {
                    "It lies inside another part, or behind a covered gap (--gap)".into()
                };
                println!("Left out: the wrap follows {:.0} % of {name}. {why}", 100.0 * share);
            }
            return write(&new);
        }
        "surface-pinch" => {
            let (new, said) = pinch::pinch(&s, size("--size")?, args.number("--angle", 30.0)?);
            println!("{} short edges and {} narrow faces closed", said.edges, said.narrow);
            println!("Under the size still: {} edges, {} narrow faces", said.short, said.thin);
            if let Some(at) = said.crossings.first() {
                return Err(format!(
                    "The surface would pass through itself in {} places, first at {} {} {}. Try another --size, or surface-wrap",
                    said.crossings.len(),
                    at[0],
                    at[1],
                    at[2]
                )
                .into());
            }
            println!("The volume was {} and is {}", s.volume(), new.volume());
            return write(&new);
        }
        "surface-align" => {
            let (new, frame) = align::align(&s, args.need("--patch")?)?;
            align::save(&Path::new(args.need("-o")?).with_extension("turn"), &frame)?;
            println!("Turned by {:.3} degrees", align::angle(&frame));
            return write(&new);
        }
        "surface-remesh" => {
            let length = size("--length")?;
            if length <= 0.0 {
                return Err("--length has to be above zero".into());
            }
            // Which way a triangle faces tells the two sides of a thin part from each other
            let mut s = s;
            if s.sides().chunk_by(surface::same_edge).any(|l| l.len() == 2 && l[0].3 == l[1].3) {
                println!("{} triangles turned round, to face the same way as their neighbours", surface::orient(&mut s));
            }
            let s = s;
            let wish = remesh::Wish {
                length,
                angle: args.number("--angle", 30.0)?,
                turn: args.number("--bend", 0.0)?,
                shortest: args.number("--shortest", 0.1 * length)?,
                gap: args.number("--clearance", 0.25)?,
                across: args.number("--across", 0.0)?,
                across_on: None,
                passes: args.count("--passes", 6)?,
                on: args
                    .pairs("--on")
                    .into_iter()
                    .map(|(name, l)| {
                        let s = s.names.iter().position(|n| n == name).ok_or(format!("There is no solid {name}"))?;
                        Ok((s as u32, number("--on", l)?))
                    })
                    .collect::<Result<_>>()?,
                growth: args.number("--growth", 0.3)?,
                finer: finer(args, &s)?,
                same: same_sides(args, &s)?,
            };
            if args.has("--quads") && (!wish.on.is_empty() || wish.turn > 0.0 || wish.across > 0.0 || !wish.finer.is_empty() || wish.same.is_some()) {
                return Err("Squares have one --length everywhere: leave --on, --finer, --bend, --across and --same-sides out".into());
            }
            let even = if args.has("--quads") { quads::squares(&s, &wish) } else { remesh::remesh(&s, &wish)? };
            let (new, left) = skin::unfold(&even);
            if args.has("--quads") {
                println!("{}", quads::report(&new, wish.angle));
            }
            if left > 0 {
                println!("{left} pairs of triangles are folded onto each other");
            }
            let through = surface::crossing(&new);
            if let Some((t, _)) = through.first() {
                let at = vec3::mean(new.corners(*t as usize));
                println!(
                    "It passes through itself in {} places, first at {} {} {}, and cannot be filled like this. surface-pinch --size {:.1e} \
                     takes such places away, or a shorter --length there",
                    through.len(),
                    at[0],
                    at[1],
                    at[2],
                    0.1 * wish.on.iter().map(|x| x.1).fold(length, f64::min)
                );
            } else if let Some(say) = skin::narrow(&new) {
                println!("{say}");
            }
            return write(&new);
        }
        "surface-thicken" => return write(&surface::thicken(&s, size("--thickness")?)),
        _ => return Err(format!("There is no command {command}. See stokesmesh --help")),
    };
    match args.get("--json") {
        Some(path) => std::fs::write(path, text).map_err(|e| format!("Cannot write {path}: {e}")),
        None => {
            print!("{text}");
            Ok(())
        }
    }
}

fn main() {
    if let Err(e) = run() {
        eprintln!("Error: {e}");
        std::process::exit(1);
    }
}
