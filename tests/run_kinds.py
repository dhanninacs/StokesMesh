"""Give `stokesmesh check` and OpenFOAM's `checkMesh` many kinds of mesh, and compare their reports and their times.

    python3 tests/run_kinds.py work [--cells 20000 300000] [--only name ...] [--stokesmesh path] [--markdown file]

Needs OpenFOAM 14, cfMesh's programs and blockMesh, snappyHexMesh, polyDualMesh, extrudeMesh, refineMesh, createBaffles
and createNonConformalCouples in the environment. The number of cells asked for is a target: each mesher makes of it what it
can. `checkMesh` runs on one core, so a few are timed side by side; `stokesmesh check` is timed alone, on one core and on
all of them, best of three.
"""

import argparse
import gzip
import math
import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from run_check import CONTROL, HEAD, TURN, box, compare_reports, cyclic, dictionary, run, sector, shake, sides, verdict

QUIET = "ddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} snGradSchemes {}\n"
QUALITY = """maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol -1e30; minTetQuality 1e-15;
minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05; minVolRatio 0.01; nSmoothScale 4; errorReduction 0.75;
"""


def ball(path, radius=1.0, around=48):
    """A closed sphere in triangles."""
    def at(i, j):
        t, f = math.pi * i / (around // 2), 2 * math.pi * (j % around) / around
        s = 0.0 if i in (0, around // 2) else math.sin(t)
        return (radius * s * math.cos(f), radius * s * math.sin(f), radius * math.cos(t))

    out = []
    for i in range(around // 2):
        for j in range(around):
            a, b, c, d = at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)
            out += [t for t in ((a, b, c), (a, c, d)) if len(set(t)) == 3]
    write_stl(path, out)


def plate(path, n, wave=0.05):
    """A square sheet with a wave in it, in 2 n^2 triangles."""
    def at(i, j):
        x, y = i / n, j / n
        return (x, y, wave * math.sin(6 * x) * math.cos(5 * y))

    write_stl(path, [t for i in range(n) for j in range(n)
                     for t in ((at(i, j), at(i + 1, j), at(i + 1, j + 1)), (at(i, j), at(i + 1, j + 1), at(i, j + 1)))])


def write_stl(path, triangles):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as out:
        out.write("solid part\n")
        for t in triangles:
            out.write("facet normal 0 0 0\nouter loop\n")
            out.writelines("vertex {:.9g} {:.9g} {:.9g}\n".format(*p) for p in t)
            out.write("endloop\nendfacet\n")
        out.write("endsolid part\n")


class Case:
    def __init__(self, folder, style="binary", compressed=False):
        self.folder = folder
        # What checkMesh is told besides the case, and which folder is ours to check
        self.checks = ("-constant",), folder
        shutil.rmtree(folder, ignore_errors=True)
        (folder / "system").mkdir(parents=True)
        control = CONTROL.format(style, 6 if style == "binary" else 12) + f"writeCompression {'on' if compressed else 'off'};\n"
        self.write("system/controlDict", control)
        self.write("system/fvSchemes", QUIET)
        self.write("system/fvSolution", "")

    def write(self, name, text):
        path = self.folder / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(HEAD.format(path.name) + text)

    def do(self, program, *words):
        # polyDualMesh leaves files where it is started
        code, log, _ = run(program, *words, "-case", self.folder.absolute(), cwd=self.folder)
        if code != 0:
            raise RuntimeError(f"{program} stopped\n{log[-900:]}")

    def blocks(self, text):
        (self.folder / "system/blockMeshDict").write_text(text)
        self.do("blockMesh")

    def cfmesh(self, mesher, size, more=""):
        ball(self.folder / "ball.stl")
        self.write("system/meshDict", f'surfaceFile "ball.stl";\nmaxCellSize {size:.9g};\n{more}')
        self.do(mesher)


WALLS = {"walls": ("type wall;", sides("x0", "x1", "y0", "y1", "z0", "z1"))}
BALL = 4 / 3 * math.pi


def cube_of(n, shape=(1, 1, 1)):
    """Cells along each side, `shape` times longer in each direction, for about n cells."""
    k = (n / math.prod(shape)) ** (1 / 3)
    return tuple(max(1, round(k * s)) for s in shape)


def words(cells):
    return " ".join(map(str, cells))


def structured(case, n):
    case.blocks(dictionary([box()], words(cube_of(n)), WALLS))


def duct(case, n):
    case.blocks(dictionary([box(x=(0, 100))], words(cube_of(n, (100, 1, 1))), WALLS))


def layers(case, n):
    case.blocks(dictionary([box()], words(cube_of(n)), WALLS, "1 300 1"))


def flat(case, n):
    k = round(n**0.5)
    case.blocks(dictionary([box(z=(0, 0.01))], f"{k} {k} 1", {
        "plane": ("type empty;", sides("z0", "z1")), "round": ("type patch;", sides("x0", "x1", "y0", "y1"))}))


def wedge(case, n):
    k = round(n**0.5)
    case.blocks(dictionary([sector(-2.5, 2.5)], f"{k} 1 {k}", {
        "front": ("type wedge;", sides("y0")), "back": ("type wedge;", sides("y1")),
        "round": ("type patch;", sides("x0", "x1", "z0", "z1"))}))


def periodic(case, n):
    case.blocks(dictionary([sector(-30, 30)], words(cube_of(n)), {
        "left": (cyclic("right", TURN), sides("y0")), "right": (cyclic("left", TURN), sides("y1")),
        "round": ("type patch;", sides("x0", "x1", "z0", "z1"))}))


def pieces(case, n, count=60):
    """Boxes that do not touch."""
    case.blocks(dictionary([box(x=(2 * i, 2 * i + 1)) for i in range(count)], words(cube_of(n / count)), {
        "walls": ("type wall;", [s for i in range(count) for s in sides("x0", "x1", "y0", "y1", "z0", "z1", block=i)])}))


def patches(case, n, count=200):
    """A row of boxes that do touch, with a patch for each."""
    entry = {"ends": ("type patch;", [(0, "x0"), (count - 1, "x1")])}
    for i in range(count):
        entry[f"wall{i}"] = ("type wall;", sides("y0", "y1", "z0", "z1", block=i))
    case.blocks(dictionary([box(x=(i, i + 1)) for i in range(count)], words(cube_of(n / count)), entry))


def zones(case, n):
    structured(case, n)
    case.write("system/topoSetDict", """actions
(
    { name half; type cellSet; action new; source boxToCell; box (-1 -1 -1) (0.4999 2 2); }
    { name half; type cellZoneSet; action new; source setToCellZone; set half; }
    { name rest; type cellSet; action new; source boxToCell; box (0.4999 -1 -1) (2 2 2); }
    { name rest; type cellZoneSet; action new; source setToCellZone; set rest; }
    { name between; type faceSet; action new; source cellToFace; set half; option all; }
    { name between; type faceSet; action subset; source cellToFace; set rest; option all; }
    { name between; type faceZoneSet; action new; source setsToFaceZone; faceSet between; cellSet half; }
);
""")
    case.do("topoSet")


def baffles(case, n):
    """A wall without thickness, right through the middle."""
    zones(case, n)
    case.write("system/createBafflesDict", """internalFacesOnly true;
baffles { plate { type faceZone; zoneName between; owner { name plate; type wall; } neighbour { $owner; } } }
""")
    case.do("createBaffles", "-overwrite")


def sliding(case, n):
    """Two blocks of different cells, joined by a non-conformal pair."""
    a, b = cube_of(n / 2), cube_of(n / 2, (1, 1.3, 1.3))
    text = dictionary([box(), box(x=(1, 2), y=(0, 1), z=(0, 1))], "@", {
        "one": ("type patch;", sides("x1")), "two": ("type patch;", sides("x0", block=1)),
        "walls": ("type wall;", sides("x0", "y0", "y1", "z0", "z1") + sides("x1", "y0", "y1", "z0", "z1", block=1))})
    # The second block has points of its own, or blockMesh would join the two
    text = text.replace("(@)", f"({words(a)})", 1).replace("(@)", f"({words(b)})", 1)
    points, rest = text.split(");\nblocks\n", 1)
    lines = points.split("\n")
    first = next(i for i, x in enumerate(lines) if x == "(") + 1
    own = [x for x in lines[first:] if x.strip()]
    shared = {i: len(own) + k for k, i in enumerate(i for i, x in enumerate(own) if x.split("(")[1].split()[0] == "1")}
    own += [own[i] for i in shared]
    blocks, end = rest.split(");\nboundary\n", 1)
    one, two = [x for x in blocks.split("\n") if "hex" in x]

    def renumber(x):
        head, inside, tail = x.partition("(")[0], x.partition("(")[2].partition(")")[0], x.partition(")")[2]
        return f"{head}({' '.join(str(shared.get(int(i), int(i))) for i in inside.split())}){tail}"

    out, seen, patch = [], 0, ""
    for x in end.split("\n"):
        if x.strip() in ("one", "two", "walls"):
            patch, seen = x.strip(), 0
        if x.startswith("            ("):
            if patch == "two" or (patch == "walls" and seen >= 5):
                x = renumber(x)
            seen += 1
        out.append(x)
    text = "\n".join(lines[:first] + own) + f"\n);\nblocks\n(\n{one}\n{renumber(two)}\n);\nboundary\n" + "\n".join(out)
    case.blocks(text)
    case.do("createNonConformalCouples", "-overwrite", "one", "two")


def refined(case, n):
    """Cells cut in eight in one corner, so their neighbours have faces with a point in the middle."""
    case.blocks(dictionary([box()], words(cube_of(n / 1.875)), WALLS))
    case.write("system/refineMeshDict", """hexRef8 false; useHexTopology true; geometricCut false; writeMesh false;
coordinates { type global; e1 (1 0 0); e2 (0 1 0); directions (e1 e2 e3); }
zone { type box; box (-1 -1 -1) (0.5 0.5 0.5); }
""")
    case.do("refineMesh", "-dict", "system/refineMeshDict")


def tetrahedra(case, n):
    case.cfmesh("tetMesh", (BALL * 6 / n) ** (1 / 3))


def polyhedra(case, n):
    """The dual of a mesh of tetrahedra: a cell for each point."""
    case.cfmesh("tetMesh", (BALL * 6 / (5.2 * n)) ** (1 / 3))
    case.do("polyDualMesh", "75", "-overwrite", "-concaveMultiCells")


def cartesian(case, n):
    case.cfmesh("cartesianMesh", (BALL / n) ** (1 / 3))


def cartesian_layers(case, n):
    case.cfmesh("cartesianMesh", (BALL / (0.7 * n)) ** (1 / 3), "boundaryLayers { nLayers 5; thicknessRatio 1.2; }\n")


def snappy(case, n):
    """Around a sphere, with its cells refined, moved onto it and in layers."""
    ball(case.folder / "constant/geometry/ball.stl", 0.4)
    case.blocks(dictionary([box((-1, 1), (-1, 1), (-1, 1))], words(cube_of(n / 4)), WALLS))
    (case.folder / "system/meshQualityDict").write_text(HEAD.format("meshQualityDict") + QUALITY)
    case.write("system/snappyHexMeshDict", """#includeEtc "caseDicts/mesh/generation/snappyHexMeshDict.cfg"
castellatedMesh on; snap on; addLayers on;
geometry { ball { type triSurface; file "ball.stl"; } }
castellatedMeshControls
{
    features (); insidePoint (0.9012 0.9013 0.9017); nCellsBetweenLevels 3; maxLocalCells 100000000;
    refinementSurfaces { ball { level (2 2); patchInfo { type wall; } } } refinementRegions {}
}
addLayersControls
{
    layers { "ball.*" { nSurfaceLayers 3; } }
    relativeSizes on; expansionRatio 1.2; finalLayerThickness 0.4; minThickness 1e-3;
}
writeFlags (); mergeTolerance 1e-6;
""")
    case.do("snappyHexMesh", "-overwrite")


def prisms(case, n, deep=20):
    """Triangles pulled into layers."""
    plate(case.folder / "plate.stl", max(2, round((n / deep / 2) ** 0.5)))
    case.write("system/extrudeMeshDict", f"""constructFrom surface; surface "{(case.folder / 'plate.stl').absolute().as_posix()}"; flipNormals false; mergeFaces false; mergeTol 0;
extrudeModel {{ type linearNormal; nLayers {deep}; expansionRatio 1.1; thickness 0.1; }}
""")
    case.do("extrudeMesh")


def plain_text(case, n):
    structured(Case(case.folder, "ascii"), n)


def compressed(case, n):
    structured(Case(case.folder, "ascii", True), n)
    assert gzip.open(next((case.folder / "constant/polyMesh").glob("faces.gz"))).read(8)


def shuffled(case, n):
    """Cells numbered at random, so that neighbours are far apart in memory."""
    tetrahedra(case, n)
    case.write("system/renumberMeshDict", "writeMaps false; sortCoupledFaceCells false; method random;\n")
    case.do("renumberMesh", "-dict", "system/renumberMeshDict", "-noFields")


def damaged(maker, by):
    """The same mesh with its points moved about, by a share of a cell, until checks fail."""
    def make_it(case, n):
        maker(Case(case.folder, "ascii"), n)
        shake(case.folder, by * (BALL / n) ** (1 / 3))

    make_it.__name__ = f"{maker.__name__}_damaged"
    return make_it


def region(case, n):
    """One of the two regions a mesh was split into."""
    zones(case, n)
    case.do("splitMeshRegions", "-cellZones", "(half rest)")
    case.checks = ("-region", "half"), case.folder / "constant/half"


KINDS = {k.__name__: k for k in (
    structured, plain_text, compressed, duct, layers, flat, wedge, periodic, sliding, zones, baffles, pieces, patches, refined,
    tetrahedra, shuffled, polyhedra, prisms, cartesian, cartesian_layers, snappy, region,
    *(damaged(k, 0.15) for k in (polyhedra, prisms, cartesian_layers, snappy)), damaged(tetrahedra, 0.5), damaged(sliding, 0.5),
    # Bent further, OpenFOAM cannot tell which plane a wedge belongs to
    damaged(wedge, 0.02))}


def make(job):
    name, n, folder = job
    try:
        case = Case(folder)
        KINDS[name](case, n)
        return case, None
    except Exception as wrong:  # one kind that cannot be made here must not hide the others
        return None, str(wrong)


def their_check(made):
    case, stopped = made
    return None if stopped else run("checkMesh", "-case", case.folder, *case.checks[0])


def counted(report):
    return next((int(x.split()[-1]) for x in report.splitlines() if x.strip().startswith("cells:")), 0)


def main():
    ask = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ask.add_argument("work", type=Path)
    ask.add_argument("--cells", nargs="+", type=int, default=[20000])
    ask.add_argument("--only", nargs="+", choices=KINDS, default=list(KINDS))
    ask.add_argument("--stokesmesh", default="stokesmesh")
    ask.add_argument("--side-by-side", type=int, default=max(1, (os.cpu_count() or 4) // 4))
    ask.add_argument("--markdown", type=Path)
    ask.add_argument("--keep", action="store_true")
    asked = ask.parse_args()
    good, rows = True, []
    for n in asked.cells:
        jobs = [(k, n, asked.work / f"{k}_{n}") for k in asked.only]
        # A few at a time, which also is what has to fit on the disk
        for part in (jobs[i:i + asked.side_by_side] for i in range(0, len(jobs), asked.side_by_side)):
            good &= compare_some(part, asked, rows)
    if asked.markdown:
        table = ["| kind | cells | checkMesh | one core | all cores | faster by |", "| --- | --- | --- | --- | --- | --- |"]
        table += [f"| {k} | {c:,} | {t:.2f} s | {o:.2f} s | {e:.2f} s | {t / e:.0f} |" for k, c, t, o, e in rows]
        asked.markdown.write_text("\n".join(table) + "\n")
    return 0 if good else 1


def compare_some(jobs, asked, rows):
    good = True
    with ThreadPoolExecutor(asked.side_by_side) as pool:
        made = list(pool.map(make, jobs))
        theirs = list(pool.map(their_check, made))
    for (name, _, folder), (case, stopped), said in zip(jobs, made, theirs):
        if stopped:
            print(f"FAIL {name:18} could not be made: {stopped}")
            good = False
            continue
        one = min((run(asked.stokesmesh, "check", case.checks[1], "--checkmesh-only", "--cores", "1") for _ in range(3)), key=lambda x: x[2])
        every = min((run(asked.stokesmesh, "check", case.checks[1], "--checkmesh-only") for _ in range(3)), key=lambda x: x[2])
        wrong = compare_reports(said[1], every[1])
        if one[1] != every[1]:
            wrong.append(("(one core and all cores differ)", ""))
        if (said[0] == 0) != (every[0] in (0, 1)):
            wrong.append((f"(ends with {said[0]})", f"(ends with {every[0]})"))
        cells = counted(every[1])
        rows.append((name, cells, said[2], one[2], every[2]))
        print(f"{'FAIL' if wrong else 'ok  '} {name:18} {cells:>10,} cells {said[2]:8.2f} s {one[2]:7.2f} s {every[2]:7.2f} s"
              f"  {said[2] / every[2]:6.1f} x  {verdict(every[1])}", flush=True)
        for x, y in wrong[:12]:
            print(f"       checkMesh:  {x}\n       stokesmesh: {y}")
        good &= not wrong
        if not asked.keep:
            shutil.rmtree(folder, ignore_errors=True)
    return good


if __name__ == "__main__":
    sys.exit(main())
