//! For programs that steer the mesher: what there is to call and to change, and what is wrong with a mesh, where, and
//! what to try. As JSON, or as lines to read.

use crate::mesh::{Geometry, Mesh, Result};
use crate::quality;
use crate::tools::{Tool, TOOLS};
use crate::vec3::*;
use std::fmt::Write as _;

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

/// How `commands` answers.
#[derive(Clone, Copy, PartialEq)]
pub enum As {
    Lines,
    Json,
    Page,
}

/// The commands in the order of the help text, under its headings.
fn sorted(help: &str) -> Vec<(&str, Vec<&'static Tool>)> {
    let mut out: Vec<(&str, Vec<&Tool>)> = vec![];
    for line in help.lines().skip_while(|l| *l != "Looking") {
        if !line.is_empty() && !line.starts_with(' ') {
            out.push((line, vec![]));
        } else if let Some(rest) = line.strip_prefix("  ").filter(|r| !r.starts_with(' ')) {
            let name = rest.split_whitespace().next().unwrap_or("");
            if let (Some(t), Some(group)) = (TOOLS.iter().find(|t| t.name == name), out.last_mut()) {
                group.1.push(t);
            }
        }
    }
    out
}

/// A heading of the help text without what it says in brackets, and that as a sentence.
fn titled(group: &str) -> (&str, Option<String>) {
    let Some((title, rest)) = group.split_once(" (") else { return (group, None) };
    let mut note = rest.trim_end_matches(')').to_string();
    note[..1].make_ascii_uppercase();
    (title, Some(note))
}

/// What there is to call. `about` is a command, or nothing for all.
pub fn commands(help: &str, about: Option<&str>, how: As) -> Result<String> {
    let all = sorted(help);
    let chosen: Vec<(&str, &Tool)> =
        all.iter().flat_map(|(group, list)| list.iter().map(|t| (*group, *t))).filter(|x| about.map_or(true, |a| a == x.1.name)).collect();
    if chosen.is_empty() {
        return Err(format!("There is no command {}. See stokesmesh commands", about.unwrap_or("")));
    }
    let mut s = String::new();
    match how {
        As::Lines => {
            for (_, t) in chosen {
                let _ = writeln!(s, "{:<16} {}\n    for example: {}", t.name, t.does, t.example);
                for k in t.knobs {
                    let _ = writeln!(s, "    {:<20} {:<15} {} [{}]", k.name, k.takes, k.does, k.otherwise);
                }
            }
        }
        As::Json => {
            let one = |(group, t): &(&str, &Tool)| {
                let knobs: Vec<String> = t
                    .knobs
                    .iter()
                    .map(|k| {
                        let parts = [("name", k.name), ("takes", k.takes), ("otherwise", k.otherwise), ("does", k.does)];
                        format!("{{{}}}", parts.map(|(a, b)| format!("{}: {}", text(a), text(b))).join(", "))
                    })
                    .collect();
                let parts = [("name", t.name), ("group", *group), ("does", t.does), ("example", t.example)];
                format!("  {{{}, \"options\": [{}]}}", parts.map(|(a, b)| format!("{}: {}", text(a), text(b))).join(", "), knobs.join(", "))
            };
            let _ = writeln!(s, "{{\"commands\": [\n{}\n]}}", chosen.iter().map(one).collect::<Vec<_>>().join(",\n"));
        }
        As::Page => {
            s += PAGE;
            for (group, list) in &all {
                let names: Vec<String> = list.iter().map(|t| format!("[{0}](#{0})", t.name)).collect();
                let _ = writeln!(s, "- **{}:** {}", titled(group).0, names.join(", "));
            }
            let cell = |x: &str| x.replace('|', "\\|").replace('<', "&lt;");
            for (group, list) in &all {
                let (title, note) = titled(group);
                let _ = writeln!(s, "\n## {title}{}", note.map_or(String::new(), |n| format!("\n\n{n}.")));
                for t in list {
                    let mut does = t.does.to_string();
                    does[..1].make_ascii_uppercase();
                    let _ = writeln!(s, "\n### {}\n\n{}.\n\n```bash\n{}\n```", t.name, does.replace('<', "&lt;"), t.example);
                    if !t.knobs.is_empty() {
                        s += "\n| Option | Takes | Without it | What it does |\n|---|---|---|---|\n";
                    }
                    for k in t.knobs {
                        let _ = writeln!(s, "| `{}` | {} | {} | {} |", k.name, cell(k.takes), cell(k.otherwise), cell(k.does));
                    }
                }
            }
        }
    }
    Ok(s)
}

/// What stands before the commands in docs/COMMANDS.md.
const PAGE: &str = "\
# Every command of `stokesmesh`

<!-- Made by the program: stokesmesh commands --markdown > docs/COMMANDS.md -->

```bash
stokesmesh <command> <case> [options] [-o <other case>]
stokesmesh commands fill          # this page for one command, in the terminal
stokesmesh --help                 # all of them, briefly
```

- `<case>` is an OpenFOAM case; `.` is the folder you are in. Commands that start with `surface-` take an STL file instead,
  and write another with `-o`.
- Without `-o` the case's own mesh is replaced.
- A vector is `x,y,z` and a list `a,b,c`, both without spaces. One that starts with a minus sign needs nothing special: `--by -1,0,0`.
- Lengths are in the units of the mesh or the STL file.
- A command that fails says why and ends with an exit code other than 0. `check` counts faults and still ends with 0, as
  `checkMesh` does.
- A place for `--finer` is one of `box:x0,y0,z0,x1,y1,z1`, `ball:x,y,z,r`, `cylinder:x0,y0,z0,x1,y1,z1,r`,
  `cone:x0,y0,z0,x1,y1,z1,r0,r1` or `near:solid,distance`.

On Windows, type these in the FoamWin shell. For `cartesianMesh`, `tetMesh` and `pMesh`, which read `system/meshDict`, see
[the settings](MESHDICT.md).

";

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
    (
        "face flatness",
        crate::solver::BENT,
        false,
        "faces that wind up and down, which some solvers refuse",
        &["improve <case>", "refill <case> --around the place --radius four cells"],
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

    /// The lines of the help text about one command.
    fn help_of(name: &str) -> String {
        let at = crate::HELP.find(&format!("\n  {name} ")).unwrap_or_else(|| panic!("{name} is not in the help")) + 1;
        let own = |l: &&str| l.starts_with("   ");
        crate::HELP[at..].lines().enumerate().take_while(|(i, l)| *i == 0 || own(l)).map(|x| x.1).collect::<Vec<_>>().join("\n")
    }

    fn options_in(text: &str) -> std::collections::BTreeSet<&str> {
        let whole = |w: &str| w.len() > 2;
        text.split(|c: char| !(c.is_ascii_lowercase() || c.is_ascii_digit() || c == '-')).filter(|w| w.starts_with("--") && whole(w)).collect()
    }

    /// Where `--json` prints, it takes nothing.
    const PRINTS: [&str; 3] = ["advise", "layers-seen", "commands"];

    #[test]
    fn every_option_in_the_table_is_one() {
        for t in TOOLS {
            for k in t.knobs {
                let words = crate::words_after(k.name).unwrap_or_else(|| panic!("there is no {}", k.name));
                let bare = k.takes.is_empty();
                let printed = k.name == "--json" && PRINTS.contains(&t.name);
                let right = match words {
                    2 | 4 => k.takes.split(", ").next().unwrap().split(' ').count() == words,
                    _ => words == !bare as usize || printed,
                };
                assert!(right, "{} {}", t.name, k.name);
            }
        }
    }

    #[test]
    fn every_command_and_option_is_in_the_table() {
        let mut told = std::collections::BTreeSet::new();
        for line in crate::HELP.lines().skip_while(|l| *l != "Looking") {
            let Some(rest) = line.strip_prefix("  ").filter(|r| !r.starts_with(' ')) else { continue };
            let name = rest.split_whitespace().next().unwrap();
            let t = TOOLS.iter().find(|t| t.name == name).unwrap_or_else(|| panic!("{name} is not in the table"));
            let known: Vec<&str> = t.knobs.iter().map(|k| k.name).collect();
            for o in options_in(&help_of(name)) {
                // One names another command's option where it speaks of it
                let elsewhere = [("fill", "--with"), ("surface-remesh", "--with")].contains(&(name, o));
                assert!(known.contains(&o) || elsewhere, "{name} {o} has no description");
            }
            told.extend(known);
        }
        let source = include_str!("main.rs");
        let from = source.find("fn words_after").unwrap();
        for o in options_in(&source[from..from + source[from..].find("impl Args").unwrap()]) {
            assert!(told.contains(o), "{o} is described nowhere");
        }
    }

    #[test]
    fn every_example_can_be_typed() {
        for t in TOOLS {
            let printed = |w: &&str| *w == "--json" && PRINTS.contains(&t.name);
            let words: Vec<String> = t.example.split(' ').filter(|w| !printed(w)).map(String::from).collect();
            assert_eq!(words[..2], ["stokesmesh", t.name]);
            let args = crate::Args::parse(words[2..].to_vec()).unwrap_or_else(|e| panic!("{}: {e}", t.example));
            for (o, _) in &args.named {
                let taken = o == "-o" || t.knobs.iter().any(|k| k.name == o);
                assert!(taken || t.name == "fill-bodies", "{}: {o}", t.example);
            }
            for k in t.knobs.iter().filter(|k| k.otherwise == "needed") {
                assert!(args.has(k.name), "{} needs {}", t.example, k.name);
            }
        }
    }

    #[test]
    fn the_page_is_up_to_date() {
        let page = include_str!("../../docs/COMMANDS.md").replace("\r\n", "\n");
        let now = commands(crate::HELP, None, As::Page).unwrap();
        assert!(page == now, "write it again: stokesmesh commands --markdown > docs/COMMANDS.md");
    }

    #[test]
    fn a_program_can_read_what_there_is() {
        let all = commands(crate::HELP, None, As::Json).unwrap();
        for t in TOOLS {
            assert_eq!(all.matches(&format!("{{\"name\": \"{}\"", t.name)).count(), 1, "{}", t.name);
        }
        assert_eq!(all.matches('{').count(), all.matches('}').count());
        assert!(commands(crate::HELP, Some("fill"), As::Lines).unwrap().contains("--growth"));
        assert!(commands(crate::HELP, Some("nothing"), As::Json).is_err());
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
