//! Tetrahedra between closed surfaces of triangles, made by Gmsh's parallel mesher HXT (Marot, Pellerin and Remacle,
//! "One machine, one minute, three billion tetrahedra", 2019). Gmsh runs as a program of its own.

use super::par;
use crate::mesh::Result;
use crate::vec3::*;
use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

/// HXT's mesh depends on how many threads share the work, so that is the same on every computer. More than these gain
/// little.
const THREADS: usize = 2;

pub struct Shell {
    /// Pointing out of the volume to be filled.
    pub triangles: Vec<[u32; 3]>,
}

/// One volume: its outer shell and those cut out of it.
pub struct Volume {
    pub outer: usize,
    pub holes: Vec<usize>,
}

/// Gmsh on the PATH, else the one in a folder `gmsh` beside this program's own or further up, where FoamWin has it.
fn find(program: &str) -> PathBuf {
    let plain = PathBuf::from(program);
    let file = format!("{program}{}", std::env::consts::EXE_SUFFIX);
    let on_path = std::env::var_os("PATH")
        .is_some_and(|path| std::env::split_paths(&path).any(|folder| folder.join(&file).is_file()));
    if program != "gmsh" || on_path {
        return plain;
    }
    let own = std::env::current_exe().unwrap_or_default();
    own.ancestors().skip(1).take(8).map(|a| a.join("gmsh").join(&file)).find(|p| p.is_file()).unwrap_or(plain)
}

/// The tetrahedra, their new points added to `points`. The shells' triangles are kept as they are.
pub fn fill(
    folder: &Path,
    program: &str,
    points: &mut Vec<V3>,
    shells: &[Shell],
    volumes: &[Volume],
    nudge: &[(u32, V3)],
    sizes: Option<&str>,
) -> Result<Vec<[u32; 4]>> {
    std::fs::create_dir_all(folder).map_err(|e| format!("Cannot make {}: {e}", folder.display()))?;
    let fail = |e: std::io::Error| format!("Cannot write in {}: {e}", folder.display());
    let mut used: Vec<u32> = shells.iter().flat_map(|s| s.triangles.iter().flatten().copied()).collect();
    used.sort_unstable();
    used.dedup();
    // As Gmsh sees them
    let mut sent = points.clone();
    for (p, by) in nudge {
        sent[*p as usize] = add(sent[*p as usize], *by);
    }
    let count: usize = shells.iter().map(|s| s.triangles.len()).sum();
    let mut out: Vec<u8> = Vec::with_capacity(used.len() * 28 + count * 24 + 200);
    out.extend(b"$MeshFormat\n2.2 1 8\n");
    out.extend(1i32.to_le_bytes());
    out.extend(format!("\n$EndMeshFormat\n$Nodes\n{}\n", used.len()).bytes());
    for p in &used {
        out.extend((*p as i32 + 1).to_le_bytes());
        for x in sent[*p as usize] {
            out.extend(x.to_le_bytes());
        }
    }
    out.extend(format!("\n$EndNodes\n$Elements\n{count}\n").bytes());
    let mut id = 0i32;
    for (s, shell) in shells.iter().enumerate() {
        for x in [2, shell.triangles.len() as i32, 2] {
            out.extend(x.to_le_bytes());
        }
        for t in &shell.triangles {
            id += 1;
            for x in [id, 0, s as i32 + 1, t[0] as i32 + 1, t[1] as i32 + 1, t[2] as i32 + 1] {
                out.extend(x.to_le_bytes());
            }
        }
    }
    out.extend(b"\n$EndElements\n");
    std::fs::File::create(folder.join("shells.msh")).and_then(|mut f| f.write_all(&out)).map_err(fail)?;
    let mut script = String::from("Merge \"shells.msh\";\n");
    for s in 1..=shells.len() {
        script += &format!("Surface Loop({s}) = {{{s}}};\n");
    }
    for (i, v) in volumes.iter().enumerate() {
        let list: Vec<String> = std::iter::once(&v.outer).chain(&v.holes).map(|s| (s + 1).to_string()).collect();
        script += &format!("Volume({}) = {{{}}};\n", i + 1, list.join(", "));
    }
    // Gmsh takes a fifth of the time to write this version that it takes for 2.2
    script += "Mesh.MshFileVersion = 4.1;\nMesh.Binary = 1;\nMesh.SaveAll = 1;\nMesh.Algorithm3D = 10;\nMesh.Renumber = 0;\n";
    // Few triangles do not keep several threads busy
    script += &format!("Mesh.MaxNumThreads3D = {};\n", THREADS.min(1 + count / 20_000));
    script += sizes.unwrap_or("");
    // Last, as a Gmsh too old to know it goes no further in here
    script += "Mesh.Reproducible = 1;\n";
    let (bytes, text) = run(folder, program, "fill", "-3", &script)?;
    let tetrahedra = read(&bytes, points, &sent, &used, 4).ok_or("Gmsh's mesh cannot be read")?;
    if tetrahedra.is_empty() {
        return Err(format!("Gmsh did not fill the volume: {}", errors(&text)));
    }
    if std::env::var_os("STOKESMESH_KEEP").is_none() {
        let _ = std::fs::remove_file(folder.join("shells.msh"));
    }
    Ok(tetrahedra)
}

/// Triangles of the plane surfaces in `script`, their new points added to `points`, of which it has those `used`.
pub fn flat(folder: &Path, program: &str, script: &str, points: &mut Vec<V3>, used: &[u32]) -> Result<Vec<[u32; 3]>> {
    std::fs::create_dir_all(folder).map_err(|e| format!("Cannot make {}: {e}", folder.display()))?;
    let script = format!("{script}Mesh.MshFileVersion = 4.1;\nMesh.Binary = 1;\nMesh.SaveAll = 1;\n");
    let (bytes, text) = run(folder, program, "flat", "-2", &script)?;
    let sent = points.clone();
    let triangles = read(&bytes, points, &sent, used, 2).ok_or("Gmsh's mesh cannot be read")?;
    if triangles.is_empty() {
        return Err(format!("Gmsh did not fill the ground: {}", errors(&text)));
    }
    Ok(triangles)
}

fn errors(text: &str) -> String {
    // Without the colours meant for a terminal, and the lines that only frame the others
    let plain = |l: &str| {
        let parts = l.split('\u{1b}').enumerate();
        let text: String = parts.map(|(i, p)| if i == 0 { p } else { p.split_once('m').map_or("", |x| x.1) }).collect();
        text.trim().to_string()
    };
    let lines = text.lines().filter(|l| l.contains("Error") && !l.contains("Reproducible")).map(plain);
    let lines: Vec<String> = lines.filter(|l| !l.trim_start_matches("Error").trim_matches([' ', ':', '-']).is_empty()).take(3).collect();
    if lines.is_empty() { "see its log".to_string() } else { lines.join("; ") }
}

/// The mesh Gmsh makes from a script, and what it said.
fn run(folder: &Path, program: &str, name: &str, dimension: &str, script: &str) -> Result<(Vec<u8>, String)> {
    let fail = |e: std::io::Error| format!("Cannot write in {}: {e}", folder.display());
    let (geo, msh) = (format!("{name}.geo"), format!("{name}ed.msh"));
    std::fs::write(folder.join(&geo), script).map_err(fail)?;
    let program = find(program);
    let log = Command::new(&program)
        .args([&geo, dimension, "-nt", &par::threads().to_string(), "-o", &msh, "-v", "4"])
        .current_dir(folder)
        // Threads that wait would otherwise keep the cores from those that work
        .env("OMP_WAIT_POLICY", "passive")
        .output()
        .map_err(|e| format!("Cannot start {}: {e}. Filling a volume needs Gmsh 4.12 or later on the PATH", program.display()))?;
    let text = String::from_utf8_lossy(&log.stdout).into_owned() + &String::from_utf8_lossy(&log.stderr);
    std::fs::write(folder.join(if name == "fill" { "log.gmsh".into() } else { format!("log.{name}") }), &text).map_err(fail)?;
    let bytes = std::fs::read(folder.join(&msh)).map_err(|_| format!("Gmsh made no mesh: {}", errors(&text)))?;
    if std::env::var_os("STOKESMESH_KEEP").is_none() {
        let _ = std::fs::remove_file(folder.join(&msh));
    }
    Ok((bytes, text))
}

/// The cells with `N` corners in a binary file of version 4.1, where `wanted` is their kind: 4 for tetrahedra, 2 for
/// triangles.
pub fn read<const N: usize>(bytes: &[u8], points: &mut Vec<V3>, sent: &[V3], used: &[u32], wanted: i32) -> Option<Vec<[u32; N]>> {
    let find = |from: usize, what: &[u8]| -> Option<usize> {
        bytes[from..].windows(what.len()).position(|w| w == what).map(|i| from + i + what.len())
    };
    let int = |at: usize| Some(i32::from_le_bytes(bytes.get(at..at + 4)?.try_into().ok()?));
    let long = |at: usize| Some(u64::from_le_bytes(bytes.get(at..at + 8)?.try_into().ok()?) as usize);
    // A point is known again by its exact coordinates, whatever number it was given
    let bits = |p: V3| p.map(f64::to_bits);
    let known: HashMap<[u64; 3], u32> = used.iter().map(|p| (bits(sent[*p as usize]), *p)).collect();
    // Version 4.1 has blocks, one for each surface or volume, after four numbers of which the first counts them
    let mut at = find(0, b"$Nodes\n")?;
    let blocks = long(at)?;
    let mut number = vec![u32::MAX; long(at + 24)?.checked_add(1).filter(|n| *n <= bytes.len())?];
    at += 32;
    for _ in 0..blocks {
        let (parameters, count) = (int(at + 8)?, long(at + 12)?);
        at += 20;
        let size = count.checked_mul(32).filter(|_| parameters == 0)?;
        let (ids, places) = bytes.get(at..at.checked_add(size)?)?.split_at(8 * count);
        for (id, place) in ids.chunks_exact(8).zip(places.chunks_exact(24)) {
            let p = [0, 8, 16].map(|k| f64::from_le_bytes(place[k..k + 8].try_into().unwrap()));
            *number.get_mut(u64::from_le_bytes(id.try_into().unwrap()) as usize)? = known.get(&bits(p)).copied().unwrap_or_else(|| {
                points.push(p);
                points.len() as u32 - 1
            });
        }
        at += size;
    }
    at = find(at, b"$Elements\n")?;
    let blocks = long(at)?;
    at += 32;
    let mut cells = vec![];
    for _ in 0..blocks {
        let (kind, count) = (int(at + 8)?, long(at + 12)?);
        at += 20;
        let nodes = match kind {
            1 => 2,
            2 => 3,
            4 => 4,
            15 => 1,
            _ => return None,
        };
        let size = count.checked_mul(8 * (1 + nodes))?;
        let block = bytes.get(at..at.checked_add(size)?)?;
        at += size;
        if kind == wanted {
            let long = 8 * (1 + N);
            let made: Vec<[u32; N]> = par::map(count, |i| {
                std::array::from_fn(|k| {
                    let at = long * i + 8 * (k + 1);
                    let id = u64::from_le_bytes(block[at..at + 8].try_into().unwrap());
                    number.get(id as usize).copied().unwrap_or(u32::MAX)
                })
            });
            if made.iter().flatten().any(|p| *p == u32::MAX) {
                return None;
            }
            cells.extend(made);
        }
    }
    Some(cells)
}
