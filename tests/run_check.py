"""Compare `stokesmesh check` with OpenFOAM's `checkMesh`, line by line, on sound and on broken meshes.

    python3 tests/run_check.py work [--stokesmesh path] [--also case ...]

Needs OpenFOAM 14 in the environment. Small meshes are made with blockMesh, some of them are then broken on purpose,
and both programs have to say the same: the same checks passed and failed, the same counts, and the same numbers to one
part in ten thousand. Numbers that are nothing but rounding (below 1e-12 of the mesh) are not compared.
"""

import argparse
import math
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HEAD = "FoamFile\n{{\n    format      ascii;\n    class       dictionary;\n    object      {};\n}}\n"
CONTROL = (
    "application blockMesh;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n"
    "writeControl timeStep;\nwriteInterval 1;\nwriteFormat {};\nwritePrecision {};\ntimeFormat general;\n"
)
FACES = {  # of a block, seen from outside
    "x0": (0, 4, 7, 3), "x1": (1, 2, 6, 5), "y0": (0, 1, 5, 4), "y1": (3, 7, 6, 2), "z0": (0, 3, 2, 1), "z1": (4, 5, 6, 7),
}


def box(x=(0, 1), y=(0, 1), z=(0, 1)):
    return [(x[i], y[j], z[k]) for k in (0, 1) for i, j in ((0, 0), (1, 0), (1, 1), (0, 1))]


def sector(start, end, inner=1.0, outer=2.0):
    a, b = math.radians(start), math.radians(end)
    ring = [(inner, a), (outer, a), (outer, b), (inner, b)]
    return [(r * math.cos(t), r * math.sin(t), z) for z in (0, 1) for r, t in ring]


def dictionary(blocks, cells, patches, grading="1 1 1"):
    corners = [tuple(round(x, 12) for x in p) for b in blocks for p in b]
    points = list(dict.fromkeys(corners))
    at = [points.index(p) for p in corners]
    text = HEAD.format("blockMeshDict") + "vertices\n(\n" + "".join("    ({} {} {})\n".format(*p) for p in points) + ");\n"
    text += "blocks\n(\n"
    for i in range(len(blocks)):
        text += f"    hex ({' '.join(str(at[8 * i + k]) for k in range(8))}) ({cells}) simpleGrading ({grading})\n"
    text += ");\nboundary\n(\n"
    for name, (entries, sides) in patches.items():
        text += f"    {name}\n    {{\n        {entries}\n        faces\n        (\n"
        for block, side in sides:
            text += "            ({})\n".format(" ".join(str(at[8 * block + k]) for k in FACES[side]))
        text += "        );\n    }\n"
    return text + ");\n"


def cyclic(other, extra=""):
    return f"type cyclic; neighbourPatch {other}; {extra}"


def sides(*names, block=0):
    return [(block, n) for n in names]


ALL = tuple(FACES)
TURN = "transformType rotational; rotationAxis (0 0 1); rotationCentre (0 0 0);"


def meshes():
    """Name: the blockMeshDict, and what is done to the mesh after."""
    wall = {"walls": ("type wall;", sides(*ALL))}
    cube = dictionary([box()], "9 8 7", wall)
    yield "cube", cube, None
    yield "cube_binary", cube, "binary"
    yield "long_cells", dictionary([box(y=(0, 1e-4))], "3 3 3", wall), None
    yield "graded", dictionary([box()], "12 12 12", wall, "20 5 0.1"), None
    yield "two_boxes", dictionary(
        [box(), box(x=(2, 3))], "5 5 5", {"a": ("type patch;", sides(*ALL)), "b": ("type patch;", sides(*ALL, block=1))}
    ), None
    flat = {"plane": ("type empty;", sides("z0", "z1")), "round": ("type patch;", sides("x0", "x1", "y0", "y1"))}
    yield "flat", dictionary([box()], "9 8 1", flat), None
    yield "flat_tilted", dictionary([box()], "9 8 1", flat), tilt
    yield "flat_two_layers", dictionary([box()], "5 5 2", flat), None
    other = {"round": ("type patch;", sides("x0", "x1", "z0", "z1"))}
    yield "wedge", dictionary(
        [sector(-2.5, 2.5)], "8 1 6", {"front": ("type wedge;", sides("y0")), "back": ("type wedge;", sides("y1")), **other}
    ), None
    yield "periodic", dictionary([box()], "6 5 4", {
        "left": (cyclic("right"), sides("x0")), "right": (cyclic("left"), sides("x1")),
        "round": ("type patch;", sides("y0", "y1", "z0", "z1")),
    }), None
    for name, turns in (("periodic_turn", [(-30, 30)]), ("periodic_half_turn", [(0, 90), (90, 180)])):
        last = len(turns) - 1
        yield name, dictionary([sector(*t) for t in turns], "6 5 4", {
            "left": (cyclic("right", TURN), sides("y0")), "right": (cyclic("left", TURN), sides("y1", block=last)),
            "round": ("type patch;", [x for i in range(last + 1) for x in sides("x0", "x1", "z0", "z1", block=i)]),
        }), None
    yield "shaken", cube, lambda c: shake(c, 0.04)
    yield "shaken_hard", cube, lambda c: shake(c, 0.12)
    yield "torn", cube, lambda c: shake(c, 0.6)
    yield "spare_point", cube, spare
    yield "face_reversed", cube, reverse
    yield "faces_swapped", cube, swap
    yield "face_repeats_point", cube, repeat


# What goes wrong with a mesh --------------------------------------------------------------------------------------------


def edit(case, name, change):
    path = case / "constant/polyMesh" / name
    head, count, body, tail = re.fullmatch(r"(.*?\n)(\d+)\n\(\n(.*)\n\)(.*)", path.read_text(), re.S).groups()
    lines = change(body.split("\n"))
    path.write_text(f"{head}{len(lines)}\n(\n" + "\n".join(lines) + "\n)" + tail)


def shake(case, by):
    def move(lines):
        out = []
        for i, line in enumerate(lines):
            p = [float(x) for x in line.strip("()").split()]
            out.append("({} {} {})".format(*(x + by * math.sin(12.9898 * i + 78.233 * k) for k, x in enumerate(p))))
        return out

    edit(case, "points", move)


def tilt(case):
    edit(case, "points", lambda lines: ["(0.01 0 0.03)", *lines[1:]])


def spare(case):
    edit(case, "points", lambda lines: [*lines, "(0.5 0.5 0.5)"])


def reverse(case):
    def turn(lines):
        points = lines[4][2:-1].split()
        lines[4] = "4({})".format(" ".join(points[::-1]))
        return lines

    edit(case, "faces", turn)


def swap(case):
    for name in ("faces", "owner", "neighbour"):
        edit(case, name, lambda lines: [lines[1], lines[0], *lines[2:]])


def repeat(case):
    def twice(lines):
        points = lines[-1][2:-1].split()
        lines[-1] = "4({})".format(" ".join([points[0], points[0], *points[2:]]))
        return lines

    edit(case, "faces", twice)


# The comparison ---------------------------------------------------------------------------------------------------------

NUMBER = re.compile(r"-?\d+(?:\.\d+)?(?:e[+-]?\d+)?", re.I)


def said(log):
    """The report's lines, with spaces evened out."""
    text = log[log.index("Mesh stats"):] if "Mesh stats" in log else log
    out = []
    for line in text.splitlines():
        line = " ".join(line.split())
        # Zones of points are not read and sets are not written; checkMesh 14 never gets to the boundary's openness
        if line and line != "End" and not line.startswith(("point zones:", "<<Writing", "Boundary openness", "*Boundary openness")):
            out.append(line)
    return out


def alike(a, b):
    # checkMesh runs a long name of a patch and its number of faces together
    if a.replace(" ", "") == b.replace(" ", ""):
        return True
    if NUMBER.sub("#", a) != NUMBER.sub("#", b):
        return False
    pairs = zip(map(float, NUMBER.findall(a)), map(float, NUMBER.findall(b)))
    # An angle this small is the square root of rounding
    least = 1e-4 if "non-orthogonality" in a else 1e-12
    return all(abs(x - y) <= max(least, 1e-4 * max(abs(x), abs(y))) for x, y in pairs)


def run(*command, cwd=None):
    start = time.perf_counter()
    done = subprocess.run([str(c) for c in command], capture_output=True, text=True, cwd=cwd)
    return done.returncode, done.stdout + done.stderr, time.perf_counter() - start


def verdict(report):
    return next((x.strip() for x in report.splitlines() if x.strip().startswith(("Mesh OK", "Failed"))), "no verdict")


def compare_reports(theirs, ours, but=None):
    """The lines that differ, as pairs."""
    a, b = ([x for x in said(log) if not but or not x.startswith(but)] for log in (theirs, ours))
    if len(a) != len(b):
        return [(x, "") for x in a if not any(alike(x, y) for y in b)] + [("", y) for y in b if not any(alike(x, y) for x in a)]
    return [(x, y) for x, y in zip(a, b) if not alike(x, y)]


def compare(name, case, tool, but=None):
    code, theirs, slow = run("checkMesh", "-case", case, "-constant")
    ours_code, ours, fast = run(tool, "check", case, "--checkmesh-only")
    if code != 0 or "Checking geometry" not in theirs:
        # A mesh checkMesh stops at has to be refused or failed here too
        fine = ours_code != 0 or "Failed" in ours
        print(f"{'ok  ' if fine else 'FAIL'} {name:22} checkMesh stops; ours: {ours.strip().splitlines()[-1]}")
        return fine
    wrong = compare_reports(theirs, ours, but)
    print(f"{'FAIL' if wrong else 'ok  '} {name:22} {verdict(ours):24} {slow:8.2f} s {fast:8.2f} s")
    for x, y in wrong:
        print(f"       checkMesh:  {x}\n       stokesmesh: {y}")
    return not wrong


def main():
    ask = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ask.add_argument("work", type=Path)
    ask.add_argument("--stokesmesh", default="stokesmesh")
    ask.add_argument("--also", nargs="*", type=Path, default=[], help="cases with a mesh to compare as well")
    asked = ask.parse_args()
    good = True
    for name, text, change in meshes():
        case = asked.work / name
        shutil.rmtree(case, ignore_errors=True)
        (case / "system").mkdir(parents=True)
        style = ("binary", 6) if change == "binary" else ("ascii", 12)
        (case / "system/controlDict").write_text(HEAD.format("controlDict") + CONTROL.format(*style))
        (case / "system/blockMeshDict").write_text(text)
        code, log, _ = run("blockMesh", "-case", case)
        if code != 0:
            print(f"FAIL {name}: blockMesh stopped\n{log[-800:]}")
            good = False
            continue
        if callable(change):
            change(case)
        # Six digits, as ours
        control = case / "system/controlDict"
        control.write_text(control.read_text().replace("writePrecision 12", "writePrecision 6"))
        # A face that has one point twice counts as its own neighbour in checkMesh's table of patches
        good &= compare(name, case, asked.stokesmesh, "walls " if name == "face_repeats_point" else None)
    for case in asked.also:
        good &= compare(case.name, case, asked.stokesmesh)
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
