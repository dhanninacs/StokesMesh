#!/usr/bin/env python3
"""How long the meshers take, and how much memory, as the mesh grows (Windows or Linux, with OpenFOAM's environment set).

    python3 scale.py work                                  # 0.25, 1, 5, 10, 25 and 50 million cells, all cores
    python3 scale.py work --millions 1 5 --meshers cartesianMesh --threads 1 4 8
    python3 scale.py work --millions 1 2 4 --meshers cartesianMesh poly-hexcore hexcore    # one open flow, three ways

A size is left out when it would need more than --memory of what the computer has, judged by the sizes before it, and a
mesher stops at its first failure. Results go to work/scale.csv after every mesh, so nothing is lost by stopping.
Needs Python 3.10 and numpy.
"""

import argparse
import csv
import ctypes
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from make_parts import ball, box, inside_out, pipe, write
from run_parts import HEAD

WINDOWS = os.name == "nt"
#: Each mesher's part, and its cells for one cube of the size asked for: only the first mesh is guessed with it.
MESHERS = {"cartesianMesh": ("flow", 1.4), "tetMesh": ("pipe", 12.4), "pMesh": ("pipe", 3.0), "blocks": ("duct", 1.1),
           "poly-hexcore": ("flow", 1.2), "hexcore": ("flow", 1.4)}
#: The ones that fill the space from a surface mesh, made first (its time is counted; Gmsh's memory is not).
FILLS = ("poly-hexcore", "hexcore")


def parts(folder):
    """An open flow round a small ball in cells 8 times finer, a pipe, and a square duct."""
    folder.mkdir(parents=True, exist_ok=True)
    outside, _ = box((-4, -4, -4), (12, 4, 4))
    outside = {"far": [t for face in outside.values() for t in face]}
    outside["body"] = inside_out(ball(np.array([0.0, 0.0, 0.0]), 0.5, 40))
    write(folder / "flow.stl", outside)
    write(folder / "pipe.stl", pipe(0.5, 6.0, around=720, along=40))
    write(folder / "duct.stl", box((0, 0, 0), (1, 1, 8))[0])
    return {"flow": 1024.0, "pipe": np.pi * 0.25 * 6, "duct": 8.0}


def memory():
    """The computer's memory in bytes."""
    if not WINDOWS:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")

    class Status(ctypes.Structure):
        _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [
            (n, ctypes.c_ulonglong) for n in ("total", "free", "page", "pagefree", "virtual", "virtualfree", "extended")
        ]

    status = Status(length=ctypes.sizeof(Status))
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status))
    return status.total


def peak(process):
    """The most memory a finished process held, in bytes."""
    names = ("faults", "peak", "size", "a", "b", "c", "d", "pagefile", "peakpagefile")
    types = (ctypes.c_ulong, ctypes.c_ulong) + (ctypes.c_size_t,) * 8

    class Counters(ctypes.Structure):
        _fields_ = list(zip(("length", *names), types))

    found = Counters(length=ctypes.sizeof(Counters))
    call = ctypes.windll.psapi.GetProcessMemoryInfo
    call.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_ulong]
    call(int(process._handle), ctypes.byref(found), found.length)
    return found.peak


def run(words, case, log, threads, limit):
    """Exit code (or "timeout"), seconds and peak memory of one program."""
    program = shutil.which(words[0])
    if program is None:
        sys.exit(f"{words[0]} is not on the PATH: set OpenFOAM's environment first")
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    start = time.perf_counter()
    with open(case / log, "w") as out:
        p = subprocess.Popen([program, *map(str, words[1:])], cwd=case, env=env, stdout=out, stderr=subprocess.STDOUT)
        if WINDOWS:
            try:
                code = p.wait(limit)
            except subprocess.TimeoutExpired:
                p.kill()
                p.wait()
                code = "timeout"
            return code, time.perf_counter() - start, peak(p)
        while True:
            pid, status, used = os.wait4(p.pid, os.WNOHANG)
            if pid:
                p.returncode = os.waitstatus_to_exitcode(status)
                return p.returncode, time.perf_counter() - start, used.ru_maxrss * 1024
            if time.perf_counter() - start > limit:
                p.kill()
                _, _, used = os.wait4(p.pid, 0)
                p.returncode = -9
                return "timeout", time.perf_counter() - start, used.ru_maxrss * 1024
            time.sleep(0.05)


def set_up(case, part, folder, size):
    shutil.rmtree(case, ignore_errors=True)
    (case / "system").mkdir(parents=True)
    (case / "constant").mkdir()
    shutil.copy(folder / f"{part}.stl", case / "part.stl")
    (case / "system/controlDict").write_text(
        HEAD % "controlDict" + "application x; startFrom latestTime; startTime 0; stopAt endTime; endTime 1; deltaT 1; "
        "writeControl timeStep; writeInterval 1; writeFormat binary; writePrecision 12; timeFormat general; "
        "runTimeModifiable no;\n"
    )
    (case / "system/fvSchemes").write_text(
        HEAD % "fvSchemes" + "ddtSchemes{} gradSchemes{} divSchemes{} laplacianSchemes{} interpolationSchemes{} snGradSchemes{}\n"
    )
    (case / "system/fvSolution").write_text(HEAD % "fvSolution")
    finer = f"localRefinement {{ body {{ cellSize {size / 8:.9g}; }} }}\n" if part == "flow" else ""
    (case / "system/meshDict").write_text(HEAD % "meshDict" + f'surfaceFile "part.fms";\nmaxCellSize {size:.9g};\n{finer}')


def mesh(mesher, part, folder, case, size, threads, limit):
    """One mesh: what there is to write down of it."""
    set_up(case, part, folder, size)
    before = 0.0
    if mesher == "blocks":
        words = ["stokesmesh", "blocks", ".", "--surface", "part.stl", "--size", f"{size:.9g}", "--most", 10**9]
    elif mesher in FILLS:
        # An eighth of the size on the body, as cartesianMesh is given it. The box's own triangles are not used
        words = ["stokesmesh", "surface-remesh", "part.stl", "-o", "even.stl", "--length", f"{size / 8:.9g}"]
        _, before, _ = run([*words, "--on", "far", 4], case, "log.edges", threads, limit)
        words = ["stokesmesh", "fill", ".", "--surface", "even.stl", "--with", mesher, "--walls", "body"]
        words += ["--square", "far", "--largest", f"{size:.9g}", "--cores", threads]
    else:
        run(["surfaceFeatureEdges", "part.stl", "part.fms", "-angle", 30], case, "log.edges", 1, limit)
        words = [mesher]
    code, seconds, held = run(words, case, "log.mesh", threads, limit)
    seconds += before
    row = {"size": f"{size:.6g}", "exit": code, "seconds": round(seconds, 1), "memory_GB": round(held / 1e9, 2)}
    if code == 0:
        checked, took, _ = run(["stokesmesh", "check", "."], case, "log.check", threads, limit)
        log = (case / "log.check").read_text(errors="replace")
        cells = re.search(r"\n\s+cells:\s+(\d+)", log)
        worst = re.search(r"non-orthogonality Max: ([\d.]+) average: ([\d.]+)", log)
        skew = re.search(r"[Ss]kewness = ([\d.]+)", log)
        row["cells"] = int(cells.group(1)) if cells else 0
        row["check"] = "OK" if "Mesh OK" in log else checked or "; ".join(re.findall(r"\*\*\*(.*)", log))[:160]
        row["non_ortho"], row["average"] = worst.groups() if worst else ("", "")
        row["skewness"] = skew.group(1) if skew else ""
        row["check_seconds"] = round(took, 1)
    else:
        row["check"] = " ".join((case / "log.mesh").read_text(errors="replace")[-300:].split())
    return row


def main():
    ask = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ask.add_argument("work", type=Path)
    ask.add_argument("--millions", type=float, nargs="+", default=[0.25, 1, 5, 10, 25, 50])
    ask.add_argument("--meshers", nargs="+", choices=MESHERS, default=["cartesianMesh", "tetMesh", "blocks"])
    ask.add_argument("--threads", type=int, nargs="+", default=[os.cpu_count() or 1])
    ask.add_argument("--memory", type=float, default=0.8, help="share of the computer's memory to use at most")
    ask.add_argument("--hours", type=float, default=6, help="the longest one mesh may take")
    ask.add_argument("--keep", action="store_true", help="keep the meshes; else only their logs stay")
    a = ask.parse_args()
    a.work.mkdir(parents=True, exist_ok=True)
    volumes = parts(a.work / "parts")
    has = memory()
    host = f"{platform.system()} {platform.machine()}, {os.cpu_count()} threads, {has / 1e9:.0f} GB"
    print(host, flush=True)
    names = "mesher threads wanted cells seconds memory_GB cells_per_second check non_ortho average skewness check_seconds size exit host".split()
    results = a.work / "scale.csv"
    new = not results.exists()
    with open(results, "a", newline="") as out:
        table = csv.DictWriter(out, names, restval="")
        if new:
            table.writeheader()
        for mesher in a.meshers:
            part, each = MESHERS[mesher]
            for threads in a.threads:
                size = (volumes[part] * each / (min(a.millions) * 1e6)) ** (1 / 3)
                before = None
                for wanted in sorted(a.millions):
                    if before:
                        size = float(before["size"]) * (before["cells"] / (wanted * 1e6)) ** (1 / 3)
                        needs = before["memory_GB"] * 1e9 * wanted * 1e6 / before["cells"]
                        if needs > a.memory * has:
                            print(f"{mesher}: {wanted:g} million cells would need about {needs / 1e9:.0f} GB: left out")
                            break
                    case = a.work / f"{mesher}_{threads}_{wanted:g}M"
                    row = mesh(mesher, part, a.work / "parts", case, size, threads, 3600 * a.hours)
                    row |= {"mesher": mesher, "threads": threads, "wanted": f"{wanted:g}M", "host": host}
                    if row.get("cells"):
                        row["cells_per_second"] = round(row["cells"] / max(row["seconds"], 0.1))
                    table.writerow(row)
                    out.flush()
                    print(
                        f"{mesher}, {threads} threads: {row.get('cells', 0):,} cells in {row['seconds']} s, "
                        f"{row['memory_GB']} GB, {row['check']}, {row.get('non_ortho', '')} degrees at most",
                        flush=True,
                    )
                    if not a.keep:
                        shutil.rmtree(case / "constant", ignore_errors=True)
                    if row["exit"] != 0 or not row.get("cells"):
                        break
                    before = row
    print(f"Written to {results}")


if __name__ == "__main__":
    main()
