#!/usr/bin/env python3
"""Mesh over MPI on several process counts and hold each mesh to the one that a single process makes.

    python3 run_parallel.py <parts folder> <work folder> [--only NAME ...] [--timeout SECONDS]

A case fails when a run does not end in time, when its cells differ from the single process's by more than 1%, or
when checkMesh names a kind of fault which that mesh has not. It starts more processes than there are cores on
purpose: a body that only some of them touch is what makes them take different decisions.
"""

import argparse
import os
import re
import shutil
import signal
import subprocess
import time
from pathlib import Path

import scale
from run_parts import HEAD

LAYERS = "boundaryLayers { patchBoundaryLayers { body { nLayers 3; thicknessRatio 1.2; } } optimiseLayer 1; }\n"

#: case: (part, cell size, more for meshDict, process counts)
CASES = {
    "body": ("flow", 0.16, "", (5, 8)),
    "body_layers": ("flow", 0.32, LAYERS, (4, 8)),
    "gyroid": ("gyroid", 0.03, "", (3, 6)),
}


def call(command, case, log, timeout):
    """The exit code, or None when it had to be stopped; and the seconds."""
    start = time.perf_counter()
    with open(case / log, "w") as out:
        job = subprocess.Popen(
            command.split(),
            cwd=case,
            env=dict(os.environ, OMP_NUM_THREADS="1"),
            stdout=out,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        try:
            code = job.wait(timeout)
        except subprocess.TimeoutExpired:
            os.killpg(job.pid, signal.SIGKILL)
            job.wait()
            code = None
    return code, time.perf_counter() - start


def mesh(name, parts, work, processes, timeout):
    """Mesh one case: its cells, the kinds of fault checkMesh names, and the seconds; or what went wrong."""
    part, size, more, _ = CASES[name]
    case = work / f"{name}_{processes}"
    shutil.rmtree(case, ignore_errors=True)
    case.mkdir(parents=True)
    scale.set_up(case, part, parts, size)
    settings = case / "system/meshDict"
    settings.write_text(settings.read_text() + "\n" + more)
    (case / "system/decomposeParDict").write_text(
        HEAD % "decomposeParDict" + f"numberOfSubdomains {processes};\nmethod scotch;\n"
    )
    call("surfaceFeatureEdges part.stl part.fms -angle 30", case, "log.edges", timeout)
    before, after = "", ""
    if processes > 1:
        call("preparePar", case, "log.prepare", timeout)
        before, after = f"mpirun --allow-run-as-root --oversubscribe -np {processes} ", " -parallel"
    code, seconds = call(f"{before}cartesianMesh{after}", case, "log.mesh", timeout)
    if code is None:
        return f"did not end in {timeout:.0f} s"
    if code != 0:
        return f"ended with exit code {code}: " + (case / "log.mesh").read_text(errors="replace")[-300:]
    code, _ = call(f"{before}checkMesh{after}", case, "log.check", timeout)
    log = (case / "log.check").read_text(errors="replace")
    cells = re.search(r"\n\s+cells:\s+(\d+)", log)
    if code != 0 or not cells:
        return "checkMesh did not finish"
    faults = {" ".join(re.sub(r"[-+]?\d[\d.]*(e[-+]?\d+)?", "", s).split())[:60] for s in re.findall(r"\*\*\*(.*)", log)}
    return int(cells.group(1)), faults, seconds


def main():
    ask = argparse.ArgumentParser()
    ask.add_argument("parts", type=Path)
    ask.add_argument("work", type=Path)
    ask.add_argument("--only", nargs="*", default=list(CASES))
    ask.add_argument("--timeout", type=float, default=300)
    args = ask.parse_args()
    parts = args.work / "parts"
    parts.mkdir(parents=True, exist_ok=True)
    scale.parts(parts)
    shutil.copy(args.parts / "gyroid.stl", parts / "gyroid.stl")
    bad = 0
    for name in args.only:
        one = None
        for processes in (1, *CASES[name][3]):
            found = mesh(name, parts, args.work, processes, args.timeout)
            wrong = []
            if isinstance(found, str):
                wrong.append(found)
            else:
                cells, faults, seconds = found
                print(f"{name:12} {processes} processes: {cells} cells in {seconds:.0f} s, faults: {sorted(faults) or 'none'}")
                if processes == 1:
                    one = found
                elif one:
                    if abs(cells - one[0]) > 0.01 * one[0]:
                        wrong.append(f"{cells} cells, but {one[0]} on one process")
                    if faults - one[1]:
                        wrong.append(f"faults that one process does not make: {sorted(faults - one[1])}")
            for word in wrong:
                bad += 1
                print(f"   WRONG: {name} on {processes}: {word}", flush=True)
    raise SystemExit(1 if bad else 0)


if __name__ == "__main__":
    main()
