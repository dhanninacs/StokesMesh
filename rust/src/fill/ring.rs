//! The ground round a body that stands on a side of the box: what is left of that side between the cubes and the body,
//! in triangles that keep both outlines.

use super::core::Square;
use super::gmsh;
use crate::mesh::Result;
use crate::vec3::*;
use std::collections::{HashMap, HashSet};
use std::path::Path;

/// One outline on a side of the box, with what is to be filled on its left as seen from outside.
pub struct Outline {
    pub side: usize,
    pub points: Vec<u32>,
}

/// The two directions in a side, so that first x second points out of the box.
fn across(side: usize) -> (usize, usize) {
    let k = side / 2;
    if side % 2 == 1 { ((k + 1) % 3, (k + 2) % 3) } else { ((k + 2) % 3, (k + 1) % 3) }
}

/// Twice the area inside, below zero for one that goes round with the clock.
fn area(points: &[V3], o: &Outline) -> f64 {
    let (u, v) = across(o.side);
    let n = o.points.len();
    let at = |i: usize| points[o.points[i % n] as usize];
    (0..n).map(|i| at(i)[u] * at(i + 1)[v] - at(i + 1)[u] * at(i)[v]).sum()
}

fn inside(points: &[V3], o: &Outline, p: V3) -> bool {
    let (u, v) = across(o.side);
    let n = o.points.len();
    let crossed = (0..n).filter(|i| {
        let (a, b) = (points[o.points[*i] as usize], points[o.points[(i + 1) % n] as usize]);
        (a[v] > p[v]) != (b[v] > p[v]) && p[u] < a[u] + (p[v] - a[v]) / (b[v] - a[v]) * (b[u] - a[u])
    });
    crossed.count() % 2 == 1
}

/// Where these triangles are open, which has to be on the sides of the box.
pub fn outlines(points: &[V3], triangles: &[[u32; 3]], low: V3, high: V3) -> Result<Vec<Outline>> {
    let edges = || triangles.iter().flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]);
    let all: HashSet<(u32, u32)> = edges().collect();
    let mut next: HashMap<(usize, u32), u32> = HashMap::new();
    let mut first: Vec<(usize, u32)> = vec![];
    let near = 1e-6 * dist(low, high);
    for (a, b) in edges().filter(|(a, b)| !all.contains(&(*b, *a))) {
        let ends = [a, b].map(|p| points[p as usize]);
        let on = |s: &usize| {
            let at = if s % 2 == 1 { high } else { low }[s / 2];
            ends.iter().all(|p| (p[s / 2] - at).abs() < near)
        };
        let say = |what: &str| format!("--square: the body {what} at ({:.6} {:.6} {:.6})", ends[0][0], ends[0][1], ends[0][2]);
        let mut sides = (0..6).filter(on);
        let side = sides.next().ok_or_else(|| say("is open"))?;
        if sides.next().is_some() {
            return Err(say("touches an edge of the box"));
        }
        if next.insert((side, b), a).is_some() {
            return Err(say("touches itself"));
        }
        first.push((side, b));
    }
    let mut out = vec![];
    for (side, start) in first {
        let mut list = vec![];
        let mut p = start;
        while let Some(q) = next.remove(&(side, p)) {
            list.push(p);
            p = q;
        }
        if !list.is_empty() {
            if p != start {
                return Err("--square: an outline on the box does not close".into());
            }
            out.push(Outline { side, points: list });
        }
    }
    Ok(out)
}

/// Triangles that close the body where it stands, for telling its inside from its outside. They may lie over each other.
pub fn caps(points: &mut Vec<V3>, outlines: &[Outline]) -> Vec<[u32; 3]> {
    let mut out = vec![];
    for o in outlines {
        let middle = points.len() as u32;
        points.push(mean(o.points.iter().map(|p| points[*p as usize])));
        let n = o.points.len();
        out.extend((0..n).map(|i| [o.points[i], o.points[(i + 1) % n], middle]));
    }
    out
}

/// Triangles between the outlines, pointing out of the box, each with the side it is on. New points go to `points`.
pub fn fill(
    folder: &Path,
    program: &str,
    points: &mut Vec<V3>,
    outlines: &[Outline],
    square: &Square,
    sizes: Option<&str>,
) -> Result<Vec<([u32; 3], usize)>> {
    let mut numbers: HashMap<u32, usize> = HashMap::new();
    let mut script = String::new();
    let size: Vec<f64> = outlines.iter().map(|o| area(points, o)).collect();
    let (mut line, mut areas) = (0, vec![]);
    for (i, o) in outlines.iter().enumerate() {
        for p in &o.points {
            let n = numbers.len() + 1;
            if let std::collections::hash_map::Entry::Vacant(e) = numbers.entry(*p) {
                e.insert(n);
                let [x, y, z] = points[*p as usize];
                script += &format!("Point({n}) = {{{x:e}, {y:e}, {z:e}}};\n");
            }
        }
        let n = o.points.len();
        for k in 0..n {
            script += &format!("Line({}) = {{{}, {}}};\n", line + k + 1, numbers[&o.points[k]], numbers[&o.points[(k + 1) % n]]);
        }
        let list: Vec<String> = (line + 1..=line + n).map(|k| k.to_string()).collect();
        script += &format!("Curve Loop({}) = {{{}}};\n", i + 1, list.join(", "));
        line += n;
    }
    script += &format!("Transfinite Curve {{1:{line}}} = 2;\n");
    for i in (0..outlines.len()).filter(|i| size[*i] > 0.0) {
        let mut own = vec![(i + 1).to_string()];
        for j in (0..outlines.len()).filter(|j| size[*j] <= 0.0 && outlines[*j].side == outlines[i].side) {
            let p = points[outlines[j].points[0] as usize];
            // The smallest that goes round it
            let round = (0..outlines.len())
                .filter(|k| size[*k] > 0.0 && outlines[*k].side == outlines[j].side && inside(points, &outlines[*k], p))
                .min_by(|a, b| size[*a].total_cmp(&size[*b]));
            if round == Some(i) {
                own.push((j + 1).to_string());
            }
        }
        areas.push(outlines[i].side);
        script += &format!("Plane Surface({}) = {{{}}};\n", areas.len(), own.join(", "));
    }
    script += "Mesh.Algorithm = 6;\nMesh.MeshSizeExtendFromBoundary = 1;\nMesh.MeshSizeFromPoints = 0;\n";
    script += sizes.unwrap_or("");
    let old = points.len();
    let used: Vec<u32> = numbers.into_keys().collect();
    let triangles = gmsh::flat(folder, program, &script, points, &used)?;
    let near = 1e-6 * dist(square.low, square.high);
    let mut out = vec![];
    for t in triangles {
        let at = t.map(|p| points[p as usize]);
        let plane = |s: usize| if s % 2 == 1 { square.high } else { square.low }[s / 2];
        let side = areas.iter().copied().find(|s| at.iter().all(|p| (p[s / 2] - plane(*s)).abs() < near));
        let side = side.ok_or("Gmsh's triangles are not on the box")?;
        for p in t.iter().filter(|p| **p as usize >= old) {
            points[*p as usize][side / 2] = plane(side);
        }
        let up = cross(sub(at[1], at[0]), sub(at[2], at[0]))[side / 2];
        out.push((if (up > 0.0) == (side % 2 == 1) { t } else { [t[0], t[2], t[1]] }, side));
    }
    // Both outlines have to be there as they were, each edge once
    let edges: HashSet<(u32, u32)> = out.iter().flat_map(|(t, _)| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]).collect();
    let kept = |o: &Outline| (0..o.points.len()).all(|k| edges.contains(&(o.points[k], o.points[(k + 1) % o.points.len()])));
    if edges.len() != 3 * out.len() || !outlines.iter().all(kept) {
        return Err("Gmsh changed the outlines on the box".into());
    }
    Ok(out)
}
