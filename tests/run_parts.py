#!/usr/bin/env python3
"""Mesh the test parts and report time, cells, checkMesh's verdict, volume and missed corners.

    python3 run_parts.py <parts folder> <work folder> [--only NAME ...] [--json FILE] [--threads N]

The meshers and checkMesh must be on PATH (source OpenFOAM's bashrc first). Nothing is judged
here except by --against FILE, which fails when a case got worse than the one recorded there.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np

HEAD = "FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n"
LAYERS = 'boundaryLayers { patchBoundaryLayers { "%s" { nLayers 3; thicknessRatio 1.2; } } optimiseLayer 1; }\n'

#: case: (mesher, part, mark sharp edges, meshDict body)
CASES = {
    "ell_hex": ("cartesianMesh", "ell", False, "maxCellSize 0.1;"),
    "ell_hex_fine": ("cartesianMesh", "ell", False, "maxCellSize 0.04;"),
    "ell_marked": ("cartesianMesh", "ell_one_wall", True, "maxCellSize 0.1;"),
    "ell_layers": ("cartesianMesh", "ell_one_wall", True, "maxCellSize 0.1;\n" + LAYERS % "walls.*"),
    "wedge_hex": ("cartesianMesh", "wedge", False, "maxCellSize 0.06;"),
    "pipe_hex": ("cartesianMesh", "pipe", False, "maxCellSize 0.08;"),
    "pipe_layers": ("cartesianMesh", "pipe", False, "maxCellSize 0.08;\n" + LAYERS % "wall"),
    "gyroid_hex": ("cartesianMesh", "gyroid", True, "maxCellSize 0.03;"),
    "ell_tet": ("tetMesh", "ell", False, "maxCellSize 0.12;"),
    "pipe_tet": ("tetMesh", "pipe", False, "maxCellSize 0.1;"),
    "pipe_tet_layers": ("tetMesh", "pipe", False, "maxCellSize 0.1;\n" + LAYERS % "wall"),
    "gyroid_tet": ("tetMesh", "gyroid", True, "maxCellSize 0.04;"),
    "ell_poly": ("pMesh", "ell", False, "maxCellSize 0.12;"),
    "pipe_poly": ("pMesh", "pipe", False, "maxCellSize 0.1;"),
    "pipe_poly_layers": ("pMesh", "pipe", False, "maxCellSize 0.1;\n" + LAYERS % "wall"),
    "gyroid_poly": ("pMesh", "gyroid", True, "maxCellSize 0.04;"),
}


def points_of(case):
    files = sorted(case.glob("*/polyMesh/points"))
    text = files[-1].read_text(errors="replace")
    found = re.findall(r"\(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)", text)
    return np.array(found, float)


def prepare(case):
    """An empty case with what checkMesh and the meshers read."""
    (case / "system").mkdir(parents=True, exist_ok=True)
    (case / "constant").mkdir(exist_ok=True)
    (case / "system/controlDict").write_text(
        HEAD % "controlDict" + "application x; startFrom latestTime; startTime 0; stopAt endTime; "
        "endTime 1; deltaT 1; writeControl timeStep; writeInterval 1; writeFormat ascii; "
        "writePrecision 12; timeFormat general; runTimeModifiable no;\n"
    )
    (case / "system/fvSchemes").write_text(
        HEAD % "fvSchemes" + "ddtSchemes{} gradSchemes{} divSchemes{} laplacianSchemes{} "
        "interpolationSchemes{} snGradSchemes{}\n"
    )
    (case / "system/fvSolution").write_text(HEAD % "fvSolution")


def check(case):
    """What checkMesh says about a mesh."""
    with open(case / "log.check", "w") as out:
        subprocess.run(["checkMesh"], cwd=case, stdout=out, stderr=subprocess.STDOUT)
    log = (case / "log.check").read_text(errors="replace")

    def number(pattern):
        hit = re.search(pattern, log)
        return float(hit.group(1)) if hit else None

    return {
        "cells": int(number(r"\n\s+cells:\s+(\d+)") or 0),
        "ok": "Mesh OK" in log,
        "failed": int(number(r"Failed (\d+) mesh checks") or 0),
        "faults": [s.strip()[:110] for s in re.findall(r"\*\*\*(.*)", log)][:4],
        "non_ortho": number(r"non-orthogonality Max: ([\d.]+)"),
        "skew": number(r"Max skewness = ([\d.]+)"),
        "volume": number(r"Total volume = ([\d.eE+-]+\d)"),
    }


def solids(path):
    """The names in an STL file."""
    return list(dict.fromkeys(re.findall(r"^solid (\S+)", path.read_text(), re.M)))


def run(name, parts, work, facts, threads, timeout):
    mesher, part, marked, body = CASES[name]
    case = work / name
    shutil.rmtree(case, ignore_errors=True)
    prepare(case)
    shutil.copy(parts / f"{part}.stl", case / "part.stl")
    surface = "part.stl"
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))

    def call(args, log):
        with open(case / log, "w") as out:
            return subprocess.run(
                args, cwd=case, env=env, stdout=out, stderr=subprocess.STDOUT, timeout=timeout
            ).returncode

    if marked:
        more = marked if isinstance(marked, list) else []
        call(["surfaceFeatureEdges", "part.stl", "part.fms", "-angle", "30", *more], "log.edges")
        surface = "part.fms"
    (case / "system/meshDict").write_text(HEAD % "meshDict" + f'surfaceFile "{surface}";\n{body}\n')
    before = {p.name for p in case.iterdir()} | {"constant", "system", "0"}
    result = {"mesher": mesher}
    start = time.perf_counter()
    try:
        result["exit"] = call([mesher], "log.mesh")
    except subprocess.TimeoutExpired:
        result["exit"] = "timeout"
    result["seconds"] = round(time.perf_counter() - start, 1)
    result["stray"] = len([p for p in case.iterdir() if p.name not in before and p.name != "log.mesh"])
    if result["exit"] != 0:
        tail = (case / "log.mesh").read_text(errors="replace")
        fatal = re.search(r"FOAM FATAL.*?\n(.*?\n.*?)\n", tail, re.S)
        result["error"] = " ".join((fatal.group(1) if fatal else tail[-200:]).split())[:200]
        return result
    found = check(case)
    volume = found.pop("volume")
    result.update(found)
    exact = facts[part]["volume"]
    result["volume_error_pct"] = round(100 * (volume / exact - 1), 3) if volume else None
    corners = np.array(facts[part]["corners"])
    if len(corners):
        cloud = points_of(case)
        size = float(re.search(r"maxCellSize ([\d.]+)", body).group(1))
        gaps = [float(np.min(np.linalg.norm(cloud - c, axis=1))) / size for c in corners]
        result["corners_missed"] = sum(g > 1e-3 for g in gaps)
        result["corner_gap_cells"] = round(max(gaps), 2)
    result["coverage"] = re.findall(r"^  (\S+: \S+ \(\S+%\))", (case / "log.mesh").read_text(errors="replace"), re.M)
    return result


def worse(new, old):
    """What got worse, in words; an empty list when nothing did."""
    if old.get("exit") == 0 and new.get("exit") != 0:
        return ["no longer finishes"]
    if new.get("exit") != 0:
        return []
    out = []
    if old.get("ok") and not new.get("ok"):
        out.append("checkMesh now fails")
    if new.get("corners_missed", 0) > old.get("corners_missed", 0):
        out.append("misses more corners")
    if abs(new.get("volume_error_pct") or 0) > abs(old.get("volume_error_pct") or 0) + 0.05:
        out.append("volume is further out")
    return out


def main():
    ask = argparse.ArgumentParser()
    ask.add_argument("parts", type=Path)
    ask.add_argument("work", type=Path)
    ask.add_argument("--only", nargs="*", default=list(CASES))
    ask.add_argument("--json", type=Path)
    ask.add_argument("--against", type=Path)
    ask.add_argument("--threads", type=int, default=os.cpu_count())
    ask.add_argument("--timeout", type=float, default=900)
    args = ask.parse_args()
    facts = json.loads((args.parts / "parts.json").read_text())
    old = json.loads(args.against.read_text()) if args.against else {}
    results, bad = {}, 0
    for name in args.only:
        r = results[name] = run(name, args.parts, args.work, facts, args.threads, args.timeout)
        keep = {k: v for k, v in r.items() if k not in ("mesher", "coverage") and v not in (None, [], "")}
        print(f"{name:17}", " ".join(f"{k}={v}" for k, v in keep.items()), flush=True)
        for word in worse(r, old.get(name, {})) if old else []:
            bad += 1
            print("   WORSE:", word)
    if args.json:
        args.json.write_text(json.dumps(results, indent=1))
    raise SystemExit(1 if bad else 0)


if __name__ == "__main__":
    main()
