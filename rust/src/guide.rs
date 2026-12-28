//! For programs that steer the mesher: what there is to call and to change, and what is wrong with a mesh, where, and
//! what to try. As JSON, or as lines to read.

use crate::mesh::{Geometry, Mesh, Result};
use crate::quality;
use crate::vec3::*;
use std::fmt::Write as _;

/// An option: what it takes, what it is without it, and what more or less of it does to the mesh.
struct Knob {
    name: &'static str,
    takes: &'static str,
    otherwise: &'static str,
    does: &'static str,
}

struct Tool {
    name: &'static str,
    does: &'static str,
    knobs: &'static [Knob],
}

const fn knob(name: &'static str, takes: &'static str, otherwise: &'static str, does: &'static str) -> Knob {
    Knob { name, takes, otherwise, does }
}

const CORES: Knob = knob("--cores", "whole number", "all", "threads; the mesh is the same");
const ANGLE: Knob = knob("--angle", "degrees", "30", "edges that turn by more are kept sharp; larger keeps fewer");
const WORST_ANGLE: Knob = knob("--non-orthogonality", "degrees", "65", "faces over it are repaired; checkMesh warns at 70");
const FINER: Knob = knob(
    "--finer",
    "place size, repeated",
    "none",
    "cells no larger than size in a box, ball, cylinder or cone, or near a solid: a wake behind a body. Give surface-remesh the same",
);
const WORST_SKEW: Knob = knob("--skewness", "number", "3.5", "faces over it are repaired; checkMesh fails at 4");

/// The commands of the usual loop, in its order: a surface, a mesh from it, a look, a repair.
const TOOLS: &[Tool] = &[
    Tool {
        name: "surface-check",
        does: "whether a surface can be meshed: closed, no crossings, no folds, no slivers",
        knobs: &[knob("--json", "file", "printed", "where the result goes")],
    },
    Tool {
        name: "surface-details",
        does: "what is small, sharp or loose on a surface, how large and where, and what takes it away",
        knobs: &[
            knob("--size", "length", "a hundredth of the part", "edges, walls and gaps below it are listed"),
            knob("--angle", "degrees", "20", "edges sharper than this are listed"),
            knob("--most", "whole number", "20", "places of each kind"),
        ],
    },
    Tool {
        name: "surface-clean",
        does: "points merged, doubled triangles dropped, small holes closed and small pieces gone, each by size",
        knobs: &[
            knob("--merge", "length", "off", "points nearer than this become one: closes cracks between faces"),
            knob("--holes", "length", "off", "openings up to this wide are closed; inlets are wider"),
            knob("--pieces", "length", "off", "pieces up to this large go: bolts, burrs, leftovers"),
            knob("--outer-only", "", "off", "pieces inside others go, for flow round the outside"),
        ],
    },
    Tool {
        name: "surface-wrap",
        does: "a closed surface round a leaky or overlapping one",
        knobs: &[
            knob("--size", "length", "needed", "triangles of the new surface; smaller follows the part closer"),
            knob("--on", "solid length", "none", "a smaller size round one solid, as a vehicle in a wind tunnel; repeat for more"),
            knob("--growth", "number", "0.3", "how fast the size grows away from those solids"),
            knob("--gap", "length", "0", "openings up to this wide are covered"),
            knob("--inside", "x,y,z", "outside", "wrap from this place inside"),
        ],
    },
    Tool {
        name: "surface-pinch",
        does: "tiny steps, edges and slivers of the CAD model closed up",
        knobs: &[knob("--size", "length", "needed", "the largest detail that goes"), ANGLE],
    },
    Tool {
        name: "surface-remesh",
        does: "even triangles, the surface mesh that fill starts from",
        knobs: &[
            knob("--length", "length", "needed", "edges of the triangles: half of it makes 4 times the triangles, about 8 times the cells"),
            knob("--on", "solid length", "none", "another length on one solid; repeat for more"),
            FINER,
            knob("--growth", "number", "0.3", "how fast lengths grow away from a finer solid; smaller is smoother and makes more cells"),
            knob("--bend", "degrees", "off", "triangles get shorter where the surface turns by more than this along one"),
            knob("--shortest", "length", "a tenth of --length", "no edge is made shorter by --bend or --clearance"),
            knob("--clearance", "number", "0.25", "how much of the room between two close walls a flat triangle on a curved one may cut off: triangles there get shorter until it is so; 0 leaves them long"),
            knob("--same-sides", "a,b", "none", "the two sides of one passage of many, each the other turned or moved: the same triangles on both, for a periodic pair"),
            knob("--quads", "", "off", "triangles in pairs as squares, for fill --with hexahedra; one length everywhere"),
            ANGLE,
            knob("--passes", "whole number", "6", "rounds of evening out"),
        ],
    },
    Tool {
        name: "fill",
        does: "the volume from the surface mesh, which stays as it is",
        knobs: &[
            knob(
                "--with",
                "tetrahedra | hexcore | polyhedra | poly-hexcore | hexahedra",
                "tetrahedra",
                "the cells: polyhedra and poly-hexcore are the most accurate at walls and the fewest",
            ),
            knob("--walls", "a,b", "none", "solids that are walls; layers grow from these"),
            knob("--layers", "whole number", "0", "thin cells on the walls"),
            knob("--first", "length", "needed with --layers", "height of the first layer"),
            knob("--ratio", "number", "1.2", "each layer over the one before; above 1.3 costs accuracy"),
            knob("--thickness", "length", "from --ratio", "height of all layers together"),
            knob("--layers-on", "a,b n h1 ratio", "none", "other layers on these walls, repeated: how many, height of the first, ratio"),
            knob("--bare", "a,b", "none", "walls without layers"),
            knob("--largest", "length", "4 triangles", "the largest cube inside"),
            knob("--growth", "number", "0.3", "how fast cubes grow away from the walls; smaller makes more cells"),
            knob("--rows", "number", "2", "other cells between the walls and the cubes; more is smoother"),
            FINER,
            knob("--square", "a,b", "none", "solids that make a box square to the axes round everything; cubes fill up to its sides, but for the ground round a body that stands on one"),
            knob("--same-sides", "a,b", "none", "sides made alike by surface-remesh stay so, layers and all; then pair-sides --patches a,b"),
            knob("--as-made", "", "off", "leave the repairs out"),
            WORST_ANGLE,
            WORST_SKEW,
            CORES,
        ],
    },
    Tool {
        name: "insert",
        does: "a body meshed by itself put into another mesh, as often and wherever you like, without meshing it again",
        knobs: &[
            knob("--mesh", "case", "needed", "the body's own mesh, with a small volume round it"),
            knob("--outer", "a", "needed", "the patch that is the whole outside of that volume; it goes away"),
            knob("--by", "x,y,z", "not moved", "where it goes"),
            knob("--turn", "axis degrees", "not turned", "first turned, about --about"),
            knob("--zone", "name", "none", "a cell zone of the body's cells"),
            knob("--room", "number", "1", "the gap between the two, in cells"),
            knob("--region", "", "off", "--mesh is a region of this case"),
        ],
    },
    Tool {
        name: "multiply",
        does: "every cell split at its corners, a cube into eight: a very large mesh, or a finer one to compare with",
        knobs: &[
            knob("--levels", "whole number", "1", "how many times over; each makes about eight times the cells"),
            knob("--check", "", "off", "check every piece, and that the pieces of a decomposed mesh fit"),
            knob("--dry", "", "off", "make and check, and write nothing"),
            knob("--as-made", "", "off", "without the repairs where the first mesh's cells are not convex"),
            knob("--ascii", "", "off", "text instead of OpenFOAM's binary format, three times the size"),
            knob("--labels", "32 or 64", "32", "how long whole numbers are in the binary format: as OpenFOAM was built"),
        ],
    },
    Tool {
        name: "fill-bodies",
        does: "several bodies that touch, with the same faces on both sides of the walls between them",
        knobs: &[knob("--regions", "a,b,c", "needed", "the bodies; the rest as for surface-remesh and fill, a solid of one body as body/solid")],
    },
    Tool {
        name: "check",
        does: "what checkMesh checks, on all cores",
        knobs: &[
            knob("--regions-apart", "", "off", "faces between two regions are walls"),
            knob("--non-orthogonality", "degrees", "70", "faces over it are counted"),
            knob("--skewness", "number", "4", "faces over it fail"),
            CORES,
        ],
    },
    Tool {
        name: "advise",
        does: "what is wrong with a mesh, where, and what to try; read it after every mesh",
        knobs: &[knob("--json", "", "lines to read", "as JSON")],
    },
    Tool {
        name: "layers-seen",
        does: "how many layers each wall has, how high the first is, and on how much of the wall",
        knobs: &[knob("--json", "", "lines to read", "as JSON")],
    },
    Tool {
        name: "quality",
        does: "17 measures, their spread, and where each is worst",
        knobs: &[knob("--worst", "whole number", "5", "places for each"), knob("--json", "file", "printed", "where it goes")],
    },
    Tool {
        name: "improve",
        does: "points moved until no face is over the limits",
        knobs: &[
            WORST_ANGLE,
            WORST_SKEW,
            knob("--passes", "whole number", "20", "rounds; it stops by itself when nothing helps any more"),
            knob("--hold-boundary", "", "off", "points on the walls stay where they are"),
            knob("--join", "", "off", "cells that stay turned over or skewed go into a neighbour or are divided"),
            knob("--whole", "", "off", "not only the faults: angles, skewness, bent faces and jumps in size all get smaller"),
            knob("--weights", "four numbers", "1,1,1,1", "with --whole, what each of these counts for: angle, skewness, bent faces, jumps in size"),
            knob("--rounds", "whole number", "5", "with --whole, how often every point has its turn"),
            knob("--small", "share", "off", "first take out edges and cells smaller than this share of those next to them, 0.2 say"),
            knob("--walls-too", "", "off", "with --whole and --small, layers may change too, and with --whole points slide along the walls"),
        ],
    },
    Tool {
        name: "refill",
        does: "one bad pocket taken out and filled again",
        knobs: &[
            knob("--around", "x,y,z", "needed", "its middle: a place that advise names"),
            knob("--radius", "length", "needed", "three or four cells"),
        ],
    },
    Tool {
        name: "merge-cells",
        does: "one bad cell made part of its best neighbour",
        knobs: &[knob("--near", "x,y,z", "a list of numbers", "its place, as advise and quality give it")],
    },
    Tool {
        name: "merge-points",
        does: "a point brought together with the closest one it has an edge to: a short edge goes",
        knobs: &[knob("--near", "x,y,z", "two numbers", "the place of the point")],
    },
    Tool {
        name: "move-point",
        does: "one point moved; refused where a face would turn the wrong way",
        knobs: &[
            knob("--near", "x,y,z", "a number", "the place of the point"),
            knob("--by", "x,y,z", "none", "how far; or --to with the new place"),
        ],
    },
    Tool {
        name: "morph",
        does: "a whole patch moved, turned or scaled, and the cells around it with it: a new shape without a new mesh",
        knobs: &[
            knob("--patch", "name", "needed", "the patch that moves"),
            knob("--by", "x,y,z", "none", "how far; a few cells at a time keeps the quality"),
            knob("--scale", "number or x,y,z", "1", "larger or smaller, from --about"),
            knob("--turn", "axis degrees", "none", "turned, round --about"),
            knob("--hold", "a,b", "patches not touching it", "patches that stay where they are"),
        ],
    },
    Tool {
        name: "split-patch",
        does: "part of a patch given another name, or a patch divided at its edges",
        knobs: &[
            knob("--box", "low high", "none", "faces with their middle in it go to --name, a new patch or one that is there"),
            knob("--angle", "degrees", "none", "divided where faces turn by more than this"),
        ],
    },
];

fn text(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' | '\\' => out.extend(['\\', c]),
            '\n' => out += "\\n",
            c if (c as u32) < 32 => out.push(' '),
            c => out.push(c),
        }
    }
    out + "\""
}

/// Every command in the help text, with its line there: those outside the usual loop are in the list by name.
fn others(help: &str) -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = vec![];
    let mut in_commands = false;
    for line in help.lines() {
        in_commands |= line == "Looking";
        let Some(rest) = line.strip_prefix("  ").filter(|r| in_commands && !r.starts_with(' ')) else { continue };
        let name = rest.split_whitespace().next().unwrap_or("");
        if !TOOLS.iter().any(|t| t.name == name) && !out.iter().any(|o| o.0 == name) {
            out.push((name.into(), rest.split_whitespace().collect::<Vec<_>>().join(" ")));
        }
    }
    out
}

/// What there is to call. `about` is a command, or nothing for all.
pub fn commands(help: &str, about: Option<&str>, json: bool) -> Result<String> {
    let chosen: Vec<&Tool> = TOOLS.iter().filter(|t| about.map_or(true, |a| a == t.name)).collect();
    let rest: Vec<(String, String)> = others(help).into_iter().filter(|o| about.map_or(true, |a| a == o.0)).collect();
    if chosen.is_empty() && rest.is_empty() {
        return Err(format!("There is no command {}. See stokesmesh commands", about.unwrap_or("")));
    }
    let mut s = String::new();
    if !json {
        for t in chosen {
            let _ = writeln!(s, "{:<16}{}", t.name, t.does);
            for k in t.knobs {
                let _ = writeln!(s, "    {:<20}{:<16}{} [{}]", k.name, k.takes, k.does, k.otherwise);
            }
        }
        for (_, usage) in rest {
            let _ = writeln!(s, "{usage}");
        }
        return Ok(s);
    }
    let one = |t: &&Tool| {
        let knobs: Vec<String> = t
            .knobs
            .iter()
            .map(|k| {
                let parts = [("name", k.name), ("takes", k.takes), ("otherwise", k.otherwise), ("does", k.does)];
                format!("{{{}}}", parts.map(|(a, b)| format!("{}: {}", text(a), text(b))).join(", "))
            })
            .collect();
        format!("  {{\"name\": {}, \"does\": {}, \"options\": [{}]}}", text(t.name), text(t.does), knobs.join(", "))
    };
    let more = rest.iter().map(|(name, usage)| format!("  {{\"name\": {}, \"usage\": {}}}", text(name), text(usage)));
    let list: Vec<String> = chosen.iter().map(one).chain(more).collect();
    let _ = writeln!(s, "{{\"commands\": [\n{}\n]}}", list.join(",\n"));
    Ok(s)
}

/// One thing that is wrong: how many faces or cells, how bad the worst, and where.
struct Fault {
    what: &'static str,
    /// It fails checkMesh, or it only costs accuracy, iterations or time steps.
    fails: bool,
    count: usize,
    worst: f64,
    limit: f64,
    at: V3,
    near: String,
    tries: &'static [&'static str],
}

/// Measure, limit, whether over it is a failed check, what it is called, what to try.
type Rule = (&'static str, f64, bool, &'static str, &'static [&'static str]);
const RULES: &[Rule] = &[
    (
        "smallest pyramid",
        // More than nothing, so that a face without area counts: checkMesh fails that as well
        1e-12,
        true,
        "cells turned inside out",
        &[
            "improve <case>",
            "improve <case> --join",
            "refill <case> --around the place --radius four cells",
            "a shorter --length on the solid beside it, or fewer --layers",
        ],
    ),
    (
        "skewness",
        4.0,
        true,
        "skewed faces",
        &["improve <case>", "improve <case> --join", "surface-pinch before and after surface-remesh: a tiny edge of the CAD model is a usual cause", "a shorter --on length there"],
    ),
    (
        "non-orthogonality",
        70.0,
        false,
        "slanted faces",
        &["improve <case>", "a smaller --growth, or more --rows between the walls and the cubes", "fewer or thinner --layers in corners"],
    ),
    (
        "volume ratio",
        20.0,
        false,
        "cells beside much larger ones",
        &["a smaller --growth", "a larger --first or --ratio, so that the last layer is about as high as the cells above it"],
    ),
    ("interpolation weight", 0.05, false, "faces much closer to one cell than to the other", &["improve <case>", "a smaller --growth"]),
    ("aspect ratio", 1000.0, false, "very flat cells", &["a larger --first, or a shorter --length on that wall"]),
];

fn faults(mesh: &Mesh, g: &Geometry, cells: &quality::Cells) -> Vec<Fault> {
    let inner = mesh.n_internal();
    let near = |p: V3| {
        let far = |f: usize| dist(g.face_centre[f], p);
        (inner..mesh.faces.len()).min_by(|a, b| far(*a).total_cmp(&far(*b))).map_or(String::new(), |f| mesh.patches[mesh.patch_of(f)].name.clone())
    };
    let all = quality::measure_with(mesh, g, cells);
    let mut out = vec![];
    for (name, limit, fails, what, tries) in RULES {
        let m = all.iter().find(|m| m.name == *name).expect("a measure by that name");
        let over = |v: f64| if m.low_is_bad { v < *limit } else { v > *limit };
        let count = m.values.iter().filter(|v| over(**v)).count();
        if count == 0 {
            continue;
        }
        let (i, worst) = m.worst(1)[0];
        let at = if m.on_faces { g.face_centre[i] } else { g.cell_centre[i] };
        out.push(Fault { what, fails: *fails, count, worst, limit: *limit, at, near: near(at), tries });
    }
    // One tiny cell sets the time step of a transient run
    let size: Vec<f64> = g.cell_volume.iter().map(|v| v.abs().cbrt()).collect();
    let mut sorted = size.clone();
    sorted.sort_unstable_by(f64::total_cmp);
    let usual = sorted[sorted.len() / 100];
    let small = (0..size.len()).min_by(|a, b| size[*a].total_cmp(&size[*b])).unwrap_or(0);
    if size[small] < 0.2 * usual {
        out.push(Fault {
            what: "cells far smaller than the rest, which set the time step",
            fails: false,
            count: size.iter().filter(|s| **s < 0.2 * usual).count(),
            worst: size[small],
            limit: 0.2 * usual,
            at: g.cell_centre[small],
            near: near(g.cell_centre[small]),
            tries: &["merge-cells <case> --near the place", "surface-pinch before and after surface-remesh"],
        });
    }
    out
}

/// What is wrong with a mesh, the worst first, and what to try. Nothing wrong gives an empty list.
pub fn advise(mesh: &Mesh, json: bool) -> String {
    let (g, cells) = (mesh.geometry(), mesh.cells());
    let list = faults(mesh, &g, &cells);
    let sound = !list.iter().any(|f| f.fails);
    let mut s = String::new();
    if json {
        let one = |f: &Fault| {
            let tries: Vec<String> = f.tries.iter().map(|t| text(t)).collect();
            format!(
                "  {{\"what\": {}, \"fails_check\": {}, \"count\": {}, \"worst\": {:.6e}, \"limit\": {:.6e}, \"at\": [{:.6e}, {:.6e}, {:.6e}], \"near\": {}, \"try\": [{}]}}",
                text(f.what), f.fails, f.count, f.worst, f.limit, f.at[0], f.at[1], f.at[2], text(&f.near), tries.join(", ")
            )
        };
        let rows: Vec<String> = list.iter().map(one).collect();
        let _ = writeln!(s, "{{\"cells\": {}, \"sound\": {sound}, \"walls\": {}, \"problems\": [{}{}]}}", mesh.n_cells(), crate::layered::said(&crate::layered::walls(mesh, &g, &cells), true), if rows.is_empty() { "" } else { "\n" }, rows.join(",\n"));
        return s;
    }
    if list.is_empty() {
        return format!("{} cells, nothing to change\n", mesh.n_cells());
    }
    for f in &list {
        let kind = if f.fails { "fails" } else { "costs accuracy or time" };
        let _ = writeln!(
            s,
            "{} {} ({kind}); the worst {:.3e}, limit {:.3e}, at ({:.6} {:.6} {:.6}) near {}",
            f.count, f.what, f.worst, f.limit, f.at[0], f.at[1], f.at[2], f.near
        );
        for t in f.tries {
            let _ = writeln!(s, "    try: {t}");
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::block;

    #[test]
    fn every_option_in_the_table_is_one() {
        for t in TOOLS {
            assert!(crate::HELP.contains(&format!("\n  {} ", t.name)), "{} is not in the help", t.name);
            for k in t.knobs {
                let words = crate::words_after(k.name).unwrap_or_else(|| panic!("there is no {}", k.name));
                let bare = k.takes.is_empty();
                // `advise --json` prints, so it takes nothing there
                let right = if ["--on", "--box", "--turn", "--finer"].contains(&k.name) { words == 2 } else if k.name == "--layers-on" { words == 4 } else { words == !bare as usize || k.name == "--json" && ["advise", "layers-seen"].contains(&t.name) };
                assert!(right, "{} {}", t.name, k.name);
            }
        }
    }

    #[test]
    fn a_program_can_read_what_there_is() {
        let all = commands(crate::HELP, None, true).unwrap();
        for name in ["fill", "surface-remesh", "morph", "split-patch", "export"] {
            assert_eq!(all.matches(&format!("{{\"name\": \"{name}\"")).count(), 1, "{name}");
        }
        assert_eq!(all.matches('{').count(), all.matches('}').count());
        assert!(commands(crate::HELP, Some("fill"), false).unwrap().contains("--growth"));
        assert!(commands(crate::HELP, Some("nothing"), true).is_err());
    }

    #[test]
    fn a_bad_place_is_found_and_named() {
        let mut m = block(4);
        assert!(advise(&m, false).contains("nothing to change"));
        // A corner of the block pushed through its cell
        m.points[0] = [0.45; 3];
        let said = advise(&m, true);
        assert!(said.contains("\"sound\": false") && said.contains("cells turned inside out"), "{said}");
        let near = |p: &str| m.patches.iter().any(|q| q.name == p);
        let name = said.split("\"near\": \"").nth(1).unwrap().split('"').next().unwrap();
        assert!(near(name), "{name}");
    }
}
