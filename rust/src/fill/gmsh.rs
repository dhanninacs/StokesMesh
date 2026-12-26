//! Tetrahedra between closed surfaces of triangles, made by Gmsh's parallel mesher HXT (Marot, Pellerin and Remacle,
//! "One machine, one minute, three billion tetrahedra", 2019). Gmsh runs as a program of its own.

use super::par;
use crate::mesh::Result;
use crate::vec3::*;
use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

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
    script += "Mesh.MshFileVersion = 2.2;\nMesh.Binary = 1;\nMesh.SaveAll = 1;\nMesh.Algorithm3D = 10;\nMesh.Renumber = 0;\n";
    script += sizes.unwrap_or("");
    std::fs::write(folder.join("fill.geo"), script).map_err(fail)?;
    // Few triangles do not keep several threads busy
    let threads = par::threads().min(1 + count / 20_000);
    let program = find(program);
    let log = Command::new(&program)
        .args(["fill.geo", "-3", "-nt", &threads.to_string(), "-o", "filled.msh", "-v", "4"])
        .current_dir(folder)
        // Threads that wait would otherwise keep the cores from those that work
        .env("OMP_WAIT_POLICY", "passive")
        .output()
        .map_err(|e| format!("Cannot start {}: {e}. Filling a volume needs Gmsh 4.12 or later on the PATH", program.display()))?;
    let text = String::from_utf8_lossy(&log.stdout).into_owned() + &String::from_utf8_lossy(&log.stderr);
    std::fs::write(folder.join("log.gmsh"), &text).map_err(fail)?;
    let said = || {
        let lines: Vec<&str> = text.lines().filter(|l| l.contains("Error")).take(3).collect();
        if lines.is_empty() { "see its log".to_string() } else { lines.join("; ") }
    };
    let bytes = std::fs::read(folder.join("filled.msh")).map_err(|_| format!("Gmsh made no mesh: {}", said()))?;
    let tetrahedra = read(&bytes, points, &sent, &used).ok_or("Gmsh's mesh cannot be read")?;
    if tetrahedra.is_empty() {
        return Err(format!("Gmsh did not fill the volume: {}", said()));
    }
    if std::env::var_os("STOKESMESH_KEEP").is_none() {
        let _ = std::fs::remove_file(folder.join("shells.msh"));
        let _ = std::fs::remove_file(folder.join("filled.msh"));
    }
    Ok(tetrahedra)
}

fn read(bytes: &[u8], points: &mut Vec<V3>, sent: &[V3], used: &[u32]) -> Option<Vec<[u32; 4]>> {
    let find = |from: usize, what: &[u8]| -> Option<usize> {
        bytes[from..].windows(what.len()).position(|w| w == what).map(|i| from + i + what.len())
    };
    let line = |from: usize| -> Option<(usize, usize)> {
        let end = from + bytes[from..].iter().position(|b| *b == b'\n')?;
        Some((std::str::from_utf8(&bytes[from..end]).ok()?.trim().parse().ok()?, end + 1))
    };
    let int = |at: usize| Some(i32::from_le_bytes(bytes.get(at..at + 4)?.try_into().ok()?));
    // A point is known again by its exact coordinates, whatever number it was given
    let bits = |p: V3| p.map(f64::to_bits);
    let known: HashMap<[u64; 3], u32> = used.iter().map(|p| (bits(sent[*p as usize]), *p)).collect();
    let (count, mut at) = line(find(0, b"$Nodes\n")?)?;
    let mut number = vec![];
    for _ in 0..count {
        let id = int(at)? as usize;
        let mut p = [0.0; 3];
        for (k, x) in p.iter_mut().enumerate() {
            *x = f64::from_le_bytes(bytes.get(at + 4 + 8 * k..at + 12 + 8 * k)?.try_into().ok()?);
        }
        at += 28;
        if number.len() <= id {
            number.resize(id + 1, u32::MAX);
        }
        number[id] = known.get(&bits(p)).copied().unwrap_or_else(|| {
            points.push(p);
            points.len() as u32 - 1
        });
    }
    let (count, mut at) = line(find(at, b"$Elements\n")?)?;
    let mut tetrahedra = vec![];
    let mut seen = 0;
    while seen < count {
        let (kind, many, tags) = (int(at)?, int(at + 4)? as usize, int(at + 8)? as usize);
        at += 12;
        let nodes = match kind {
            1 => 2,
            2 => 3,
            4 => 4,
            15 => 1,
            _ => return None,
        };
        for _ in 0..many {
            if kind == 4 {
                let mut t = [0u32; 4];
                for (k, p) in t.iter_mut().enumerate() {
                    *p = *number.get(int(at + 4 * (1 + tags + k))? as usize)?;
                }
                tetrahedra.push(t);
            }
            at += 4 * (1 + tags + nodes);
        }
        seen += many;
    }
    Some(tetrahedra)
}
