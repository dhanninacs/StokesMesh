//! Several bodies meshed at the same time, each in a folder of its own, for `couple` to join.
//!
//! cfMesh gains little from more threads (a quarter less time on four), while bodies have nothing to do with each other
//! until their walls are coupled. So the cores go to as many bodies as there are first, and to threads after that.

use crate::couple::region;
use crate::mesh::Result;
use std::fs::{self, File};
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

/// The programs a body may be meshed by.
const MESHERS: [&str; 4] = ["cartesianMesh", "tetMesh", "pMesh", "cartesian2DMesh"];

pub struct Plan<'a> {
    /// Each region and its mesher.
    pub bodies: Vec<(&'a str, &'a str)>,
    pub cores: usize,
    /// Mark edges sharper than this many degrees before meshing.
    pub mark: Option<&'a str>,
    /// Non-orthogonality and skewness every body is improved to afterwards.
    pub improve: Option<(&'a str, &'a str)>,
}

pub fn mesh(case: &Path, plan: &Plan) -> Result<String> {
    for (name, mesher) in &plan.bodies {
        region(case, name)?;
        if !MESHERS.contains(mesher) {
            return Err(format!("{mesher} is not a mesher for a body: use {}", MESHERS.join(", ")));
        }
    }
    if plan.bodies.is_empty() {
        return Err("--body is missing".into());
    }
    let at_once = plan.cores.clamp(1, plan.bodies.len());
    let threads = (plan.cores / at_once).max(1);
    let next = AtomicUsize::new(0);
    let said: Mutex<Vec<(usize, Result<String>)>> = Mutex::new(vec![]);
    std::thread::scope(|s| {
        for _ in 0..at_once {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                let Some((name, mesher)) = plan.bodies.get(i) else { return };
                let start = Instant::now();
                let done = body(case, name, mesher, threads, plan);
                let done = done.map(|_| format!("{name}: {mesher}, {:.1} s", start.elapsed().as_secs_f64()));
                if let Ok(line) = &done {
                    println!("{line}");
                    let _ = std::io::stdout().flush();
                }
                said.lock().unwrap().push((i, done));
            });
        }
    });
    let mut said = said.into_inner().unwrap();
    said.sort_by_key(|x| x.0);
    let bad: Vec<String> = said.iter().filter_map(|(_, r)| r.as_ref().err().cloned()).collect();
    if !bad.is_empty() {
        return Err(bad.join("\n"));
    }
    let _ = fs::remove_dir_all(case.join("bodies"));
    Ok(format!("{} bodies meshed, {at_once} at a time on {threads} thread{} each", said.len(), if threads > 1 { "s" } else { "" }))
}

fn body(case: &Path, name: &str, mesher: &str, threads: usize, plan: &Plan) -> Result<()> {
    let own = case.join("bodies").join(name);
    let _ = fs::remove_dir_all(&own);
    for folder in ["system", "constant/geometry"] {
        fs::create_dir_all(own.join(folder)).map_err(|e| format!("Cannot make {}: {e}", own.display()))?;
    }
    let copy = |from: &Path, to: &str| {
        fs::copy(from, own.join(to)).map(|_| ()).map_err(|e| format!("{name}: cannot copy {}: {e}", from.display()))
    };
    copy(&case.join("system/controlDict"), "system/controlDict")?;
    copy(&case.join("system").join(name).join("meshDict"), "system/meshDict")?;
    copy(&case.join(format!("constant/geometry/body_{name}.stl")), "constant/geometry/domain.stl")?;
    let run = |program: &Path, words: &[&str]| -> Result<()> {
        let title = program.file_stem().map_or("step".into(), |s| s.to_string_lossy().into_owned());
        let log = case.join(format!("log.{name}_{title}"));
        let out = File::create(&log).map_err(|e| format!("Cannot write {}: {e}", log.display()))?;
        let errors = out.try_clone().map_err(|e| e.to_string())?;
        let done = Command::new(program)
            .args(words)
            .current_dir(&own)
            .env("OMP_NUM_THREADS", threads.to_string())
            .stdin(Stdio::null())
            .stdout(out)
            .stderr(errors)
            .status()
            .map_err(|e| format!("{name}: {title} cannot be started: {e}"))?;
        if done.success() {
            return Ok(());
        }
        let text = fs::read(&log).map(|b| String::from_utf8_lossy(&b).into_owned()).unwrap_or_default();
        let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
        let last = lines[lines.len().saturating_sub(12)..].join("\n");
        Err(format!("{name}: {title} failed. The end of its log:\n{last}"))
    };
    if let Some(angle) = plan.mark {
        run(Path::new("surfaceFeatureEdges"), &["constant/geometry/domain.stl", "constant/geometry/domain.fms", "-angle", angle])?;
    }
    run(Path::new(mesher), &[])?;
    if let Some((angle, skewness)) = plan.improve {
        let me = std::env::current_exe().map_err(|e| e.to_string())?;
        run(&me, &["improve", ".", "--non-orthogonality", angle, "--skewness", skewness])?;
    }
    let to = region(case, name)?.join("polyMesh");
    let _ = fs::remove_dir_all(&to);
    fs::create_dir_all(to.parent().unwrap()).map_err(|e| e.to_string())?;
    fs::rename(own.join("constant/polyMesh"), &to).map_err(|e| format!("{name}: {mesher} left no mesh: {e}"))
}
