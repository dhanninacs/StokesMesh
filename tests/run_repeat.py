#!/usr/bin/env python3
"""Mesh the same part again and again with the threads held back at random: is it the same mesh every time?

    python3 run_repeat.py <parts folder> <work folder> [names ...] [--runs N] [--threads N]

The names are the cases of run_parts.py; without any, one of each mesher, and the one that used to differ. Also checks that
the meshers' waiting threads sleep, unless the person running them has set how they wait. Linux and GNU's OpenMP only.
"""

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

from run_parts import CASES, HEAD, prepare

HERE = Path(__file__).resolve().parent
USUAL = ["ell_poly", "ell_hex", "pipe_tet"]
FILES = ["points", "faces", "owner", "neighbour", "boundary"]


def make_case(name, parts, case):
    """The same case as run_parts.py makes."""
    mesher, part, marked, body = CASES[name]
    shutil.rmtree(case, ignore_errors=True)
    prepare(case)
    surface = f"{part}.stl"
    shutil.copy(parts / surface, case / "part.stl")
    if marked:
        more = marked if isinstance(marked, list) else []
        subprocess.run(["surfaceFeatureEdges", "part.stl", "part.fms", "-angle", "30", *more], cwd=case, check=True,
                       stdout=subprocess.DEVNULL)
    (case / "system/meshDict").write_text(
        HEAD % "meshDict" + f'surfaceFile "{"part.fms" if marked else "part.stl"}";\n{body}\n'
    )
    return mesher


def mesh(mesher, case, env):
    shutil.rmtree(case / "constant/polyMesh", ignore_errors=True)
    done = subprocess.run([mesher], cwd=case, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if done.returncode:
        sys.exit(f"{mesher} failed in {case}:\n{done.stdout[-1500:]}\n{done.stderr[-500:]}")
    written = sorted(case.glob("*/polyMesh"))[-1]
    digest = hashlib.sha256()
    for file in FILES:
        digest.update((written / file).read_bytes())
    return digest.hexdigest()[:10]


def how_it_waits(mesher, case, env):
    """OMP_WAIT_POLICY as the runtime of the program that meshes has read it, the last time it was loaded."""
    done = subprocess.run([mesher, "-help"], cwd=case, env=dict(env, OMP_DISPLAY_ENV="true"), stdout=subprocess.DEVNULL,
                          stderr=subprocess.PIPE, text=True)
    return re.findall(r"OMP_WAIT_POLICY = '(\w+)'", done.stderr)[-1]


def main():
    ask = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ask.add_argument("parts", type=Path)
    ask.add_argument("work", type=Path)
    ask.add_argument("names", nargs="*", default=USUAL)
    ask.add_argument("--runs", type=int, default=10)
    ask.add_argument("--threads", type=int, default=4)
    args = ask.parse_args()

    args.work.mkdir(parents=True, exist_ok=True)
    delays = args.work.resolve() / "delays.so"
    subprocess.run(["gcc", "-O2", "-shared", "-fPIC", "-o", str(delays), str(HERE / "delays.c"), "-ldl"], check=True)

    plain = {k: v for k, v in os.environ.items() if k not in ("OMP_WAIT_POLICY", "GOMP_SPINCOUNT")}
    plain["OMP_NUM_THREADS"] = str(args.threads)
    failed = []
    for name in args.names or USUAL:
        case = args.work.resolve() / name
        mesher = make_case(name, args.parts, case)
        meshes = [mesh(mesher, case, dict(plain, LD_PRELOAD=str(delays), DELAYS=str(run + 1))) for run in range(args.runs)]
        same = len(set(meshes)) == 1
        print(f"{'ok  ' if same else 'FAIL'} {name}: {len(set(meshes))} mesh(es) in {args.runs} runs  {' '.join(meshes)}",
              flush=True)
        if not same:
            failed.append(name)

        quiet, asked = how_it_waits(mesher, case, plain), how_it_waits(mesher, case, dict(plain, OMP_WAIT_POLICY="active"))
        if (quiet, asked) != ("PASSIVE", "ACTIVE"):
            print(f"FAIL {mesher}: its threads wait {quiet}, and {asked} when asked for ACTIVE")
            failed.append(mesher)
    sys.exit(f"failed: {', '.join(failed)}" if failed else 0)


if __name__ == "__main__":
    main()
