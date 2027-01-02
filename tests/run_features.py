#!/usr/bin/env python3
"""One small case per feature, each checked against a number worked out by hand.

    python3 run_features.py <parts folder> <work folder> [names ...]
"""

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import run_parts
from make_parts import ball, box, inside_out, pipe, rotate, write
from stacks import cells, patch_width, read, stacks

TESTS = {}


def feature(f):
    TESTS[f.__name__] = f
    return f


class Bench:
    def __init__(self, parts, work):
        self.parts, self.work = Path(parts), Path(work)
        self.facts = json.loads((self.parts / "parts.json").read_text())

    def mesh(self, name, mesher, part, body, marked=False, ok=True):
        run_parts.CASES[name] = (mesher, part, marked, body)
        r = run_parts.run(name, self.parts, self.work, self.facts, 4, 600)
        assert r["exit"] == 0, f"{name}: {r.get('error', r['exit'])}"
        assert r["ok"] or not ok, f"{name}: checkMesh says {r['faults']}"
        r["case"] = self.work / name
        return r

    def heights(self, name, mesher, part, size, patch, entries, n, marked=False):
        body = f'maxCellSize {size};\nboundaryLayers {{ patchBoundaryLayers {{ "{patch}" {{ {entries} }} }} }}'
        r = self.mesh(name, mesher, part, body, marked)
        found = stacks(r["case"], patch)
        return found, np.median(np.array([h[:n] for h in found if len(h) >= n]), axis=0)


def close(got, want, within=0.03):
    got, want = np.atleast_1d(got).astype(float), np.atleast_1d(want).astype(float)
    assert np.all(np.abs(got / want - 1) < within), f"got {np.round(got, 6)}, wanted {np.round(want, 6)}"


@feature
def layers_first_height(b):
    for mesher, size in (("cartesianMesh", 0.08), ("tetMesh", 0.1), ("pMesh", 0.1)):
        entries = "nLayers 5; thicknessRatio 1.2; firstLayerThickness 0.004;"
        _, h = b.heights(f"first_{mesher}", mesher, "pipe", size, "wall", entries, 5)
        close(h, 0.004 * 1.2 ** np.arange(5))


@feature
def layers_total_thickness(b):
    entries = "nLayers 5; thicknessRatio 1.2; totalThickness 0.03;"
    _, h = b.heights("total", "cartesianMesh", "pipe", 0.08, "wall", entries, 5)
    close(sum(h), 0.03)
    close(h[1:] / h[:-1], 1.2)


@feature
def layers_first_and_total(b):
    entries = "nLayers 5; firstLayerThickness 0.002; totalThickness 0.03;"
    _, h = b.heights("first_total", "cartesianMesh", "pipe", 0.08, "wall", entries, 5)
    close([h[0], sum(h)], [0.002, 0.03])


@feature
def layers_aspect_ratio(b):
    entries = "nLayers 5; thicknessRatio 1.2; firstLayerAspectRatio 20;"
    _, h = b.heights("aspect", "cartesianMesh", "pipe", 0.08, "wall", entries, 5)
    close(h[0], 0.08 / 20, 0.15)


@feature
def layers_outer_growth(b):
    entries = "nLayers 5; thicknessRatio 1.1; firstLayerThickness 0.002; nOuterLayers 2; outerThicknessRatio 1.5;"
    _, h = b.heights("outer", "cartesianMesh", "pipe", 0.08, "wall", entries, 5)
    close(h[1:] / h[:-1], [1.1, 1.1, 1.5, 1.5])


@feature
def layers_for_all_walls(b):
    """The same words straight in boundaryLayers count for every wall."""
    for name, words, want in (
        ("first", "firstLayerThickness 0.004;", 0.004 * 1.2 ** np.arange(5)),
        ("total", "totalThickness 0.03;", 0.03 / 7.4416 * 1.2 ** np.arange(5)),
        ("outer", "firstLayerThickness 0.004; nOuterLayers 2; outerThicknessRatio 1.4;", 0.004 * np.cumprod([1, 1.2, 1.2, 1.4, 1.4])),
    ):
        body = "maxCellSize 0.08; boundaryLayers { nLayers 5; thicknessRatio 1.2; %s }" % words
        r = b.mesh(f"all_{name}", "cartesianMesh", "pipe", body)
        h = np.median(np.array([h[:5] for h in stacks(r["case"], "wall") if len(h) >= 5]), axis=0)
        close(h, want)


@feature
def layers_fifty(b):
    entries = "nLayers 50; thicknessRatio 1.05; firstLayerThickness 0.0001;"
    found, h = b.heights("fifty", "cartesianMesh", "pipe", 0.08, "wall", entries, 50)
    assert min(map(len, found)) >= 50
    close(h, 0.0001 * 1.05 ** np.arange(50))


@feature
def layers_drop_but_keep_first(b):
    entries = "nLayers 8; thicknessRatio 1.2; firstLayerThickness 0.004;%s"
    squeezed, _ = b.heights("squeeze", "cartesianMesh", "pipe", 0.08, "wall", entries % "", 3)
    kept, _ = b.heights("drop", "cartesianMesh", "pipe", 0.08, "wall", entries % " keepFirstLayerThickness yes;", 3)
    assert np.percentile([h[0] for h in squeezed], 5) < 0.003, "nothing to squeeze, so this tests nothing"
    first = [h[0] for h in kept if len(h) > 2]
    close(np.percentile(first, [5, 95]), [0.004, 0.004])
    assert len({min(len(h), 9) for h in kept}) > 1, "no layers were dropped"


def area(p):
    return np.linalg.norm(np.cross(p - p[0], np.roll(p, -1, 0) - p[0]).sum(0)) / 2


@feature
def layers_exact_first_height(b):
    """All layers fit only if the cells above make room: asked for 1.5 to 2 times the row's height."""
    for mesher, size in (("cartesianMesh", 0.08), ("tetMesh", 0.1), ("pMesh", 0.1)):
        entries = f"nLayers 8; thicknessRatio 1.2; firstLayerThickness {0.05 * size}; exactFirstLayerThickness yes;"
        found, h = b.heights(f"exact_{mesher}", mesher, "pipe", size, "wall", entries, 8)
        # Square to the wall: the distance between face centres is longer where a column leans
        points, faces, owner, _, patches = read(b.work / f"exact_{mesher}")
        volume = cells(b.work / f"exact_{mesher}")[1]
        first = np.array([volume[owner[f]] / area(points[faces[f]]) for f in patches["wall"]])
        assert np.mean(np.abs(first / (0.05 * size) - 1) < 0.05) > 0.95, f"{mesher}: {np.percentile(first, [5, 50, 95])}"
        assert np.mean([len(x) >= 8 for x in found]) > 0.95, f"{mesher}: layers were left out"
        close(sum(h), 0.05 * size * sum(1.2 ** np.arange(8)), 0.08)


@feature
def layers_exit_at_narrow_corners(b):
    entries = "nLayers 4; thicknessRatio 1.2; firstLayerThickness 0.004; layerExitAngle 50; maxLayerStep 1;"
    found, _ = b.heights("exit", "cartesianMesh", "wedge", 0.06, ".*", entries, 3)
    assert any(len(h) < 3 for h in found) and sum(len(h) >= 4 for h in found) > len(found) / 2


@feature
def layers_left_out_where_they_fold(b):
    """Slices of a squeezed row of cells would fail checkMesh: the row stays whole there, and only there."""
    r = b.mesh("fold", "cartesianMesh", "wedge", "maxCellSize 0.06; boundaryLayers { nLayers 5; thicknessRatio 1.2; }")
    log = (r["case"] / "log.mesh").read_text(errors="replace")
    whole, faces = map(int, re.findall(r"One whole cell instead of layers at (\d+) of (\d+) faces", log)[-1])
    assert 0 < whole < 0.03 * faces, f"{whole} of {faces} without layers"


@feature
def layers_smoothed_within_limits(b):
    """The smoothing is undone at the slightest rise in skewness, unless a rise is allowed."""
    entries = "nLayers 3; thicknessRatio 1.2;"
    body = "maxCellSize 0.08; boundaryLayers { patchBoundaryLayers { wall { %s } } optimiseLayer 1; %s }"
    spread = {}
    for name, extra in (("strict", ""), ("allowed", "allowedSkewness 2; "), ("steep", "allowedSkewness 2; allowedNonOrthogonality 20; ")):
        more = "optimisationParameters { relThicknessTol 0.05; %s}" % extra
        r = b.mesh(f"smooth_{name}", "cartesianMesh", "pipe", body % (entries, more))
        total = [sum(h[:3]) for h in stacks(r["case"], "wall") if len(h) >= 3]
        low, middle, high = np.percentile(total, [5, 50, 95])
        spread[name] = (high - low) / middle
        log = (r["case"] / "log.mesh").read_text(errors="replace")
        assert ("optimisation accepted" in log) == (name == "allowed"), f"{name}: the wrong choice"
    assert spread["allowed"] < 0.8 * spread["strict"], spread
    assert abs(spread["steep"] - spread["strict"]) < 1e-6, spread


@feature
def layers_step_between_walls(b):
    """Two halves of one pipe wall. Unasked, both get the larger number of layers."""
    each = "wall_a { nLayers 5; thicknessRatio 1.2; %s } wall_b { nLayers 2; thicknessRatio 1.2; %s }"
    for word, want in (("", 5), ("allowDiscontinuity yes;", 2)):
        body = f"maxCellSize 0.1; boundaryLayers {{ patchBoundaryLayers {{ {each % (word, word)} }} }}"
        r = b.mesh(f"step{want}", "tetMesh", "pipe_halves", body)
        assert np.median([len(h) for h in stacks(r["case"], "wall_a")]) == 5
        assert np.median([len(h) for h in stacks(r["case"], "wall_b")]) == want


@feature
def layers_end_in_the_middle_of_a_wall(b):
    """Layers on one half of a smooth pipe only. They once ended in faces with a skewness of 21."""
    entries = "wall_a { nLayers 5; thicknessRatio 1.2; }"
    for mesher in ("cartesianMesh", "tetMesh", "pMesh"):
        body = f"maxCellSize 0.1; boundaryLayers {{ patchBoundaryLayers {{ {entries} }} }}"
        r = b.mesh(f"end_{mesher}", mesher, "pipe_halves", body)
        thin, bare = (np.median([h[0] for h in stacks(r["case"], f"wall_{w}") if h]) for w in "ab")
        assert bare > 3 * thin, f"the bare half was split too: {bare}, {thin}"


@feature
def touching_blocks_are_opened(b):
    """Joined along the edge they share, the part comes out too large."""
    body = "maxCellSize 0.13; keepCellsIntersectingBoundary yes; checkForGluedMesh %s;"
    joined = b.mesh("glued", "cartesianMesh", "checker", body % "no", marked=True)
    opened = b.mesh("opened", "cartesianMesh", "checker", body % "yes", marked=True)
    assert joined["volume_error_pct"] > 2 and abs(opened["volume_error_pct"]) < 0.5


@feature
def thin_places_are_removed(b):
    """The narrow way between two rooms, kept or left out by the names of its walls."""
    body = "maxCellSize 0.09; keepCellsIntersectingBoundary yes; %s"
    kept = b.mesh("thin_kept", "cartesianMesh", "slot", body % "")
    gone = b.mesh("thin_gone", "cartesianMesh", "slot", body % "removeCellsIntersectingPatches (side2 side8);")
    assert abs(kept["volume_error_pct"]) < 0.5
    close(1 + gone["volume_error_pct"] / 100, 0.5 / 1.05)


@feature
def sizes_stretched_inside_a_box(b):
    """Cells a third as long along x inside the box, and their own size along y and z."""
    box = "anisotropicSources { b { type box; centre (0.35 0 0.8); lengthX 1.2; lengthY 1.2; lengthZ 0.5; scaleX 1; scaleY 1; scaleZ 0.33; } }"
    r = b.mesh("stretch_box", "cartesianMesh", "ell", "maxCellSize 0.1;" + box)
    points, faces, *_ = read(r["case"])
    edge = np.concatenate([points[f] - points[np.roll(f, -1)] for f in faces])
    middle = np.concatenate([(points[f] + points[np.roll(f, -1)]) / 2 for f in faces])
    here = (np.abs(middle - [0.35, 0, 0.8]) < [0.5, 0.5, 0.2]).all(1)
    long = np.linalg.norm(edge, axis=1)
    along = [np.median(long[here & (np.abs(edge[:, k]) > 0.9 * long)]) for k in range(3)]
    assert along[2] < 0.5 * min(along[:2]), along


SIZES = "maxCellSize 0.1; automaticSizing { minCellSize 0.002; %s }"


@feature
def sizes_across_gaps(b):
    for cells in (4, 8):
        r = b.mesh(f"gap{cells}", "cartesianMesh", "slot", SIZES % f"cellsAcrossGaps {cells}; largestGap 0.2;")
        across = np.median([len(h) for h in stacks(r["case"], "side2")])
        assert cells <= across <= 2 * cells + 2, f"{across} cells across, wanted {cells}"
        assert patch_width(r["case"], "side11") > 0.05, "the wide rooms were refined too"


@feature
def sizes_between_parts(b):
    r = b.mesh("parts", "cartesianMesh", "balls", SIZES % "cellsBetweenParts 5; largestGap 0.2;")
    # The walls also face the balls, but further away than the largest gap
    assert patch_width(r["case"], "ball1", smallest=True) < 0.1 / 5 * 1.1
    assert patch_width(r["case"], "low_y") > 0.09


@feature
def sizes_by_curvature(b):
    radius = 0.3
    for angle in (15, 7):
        r = b.mesh(f"bend{angle}", "cartesianMesh", "balls", SIZES % f"curvatureAngle {angle};")
        width, most = patch_width(r["case"], "ball1"), np.radians(angle) * radius
        assert 0.4 * most < width < 1.1 * most, f"wall cells {width}, wanted up to {most}"
        assert patch_width(r["case"], "low_y") > 0.09, "flat walls were refined too"


@feature
def sizes_on_chosen_patches(b):
    rule = "patches { ball1 { curvatureAngle 10; } ball2 { fixedSize yes; } }"
    r = b.mesh("chosen", "cartesianMesh", "balls", SIZES % rule)
    one, two = (len(read(r["case"])[4][name]) for name in ("ball1", "ball2"))
    assert one > 1.7 * two, f"{one} faces on the chosen ball, {two} on the other"


@feature
def sizes_hold_when_fixed(b):
    rule = "curvatureAngle 6; patches { ball2 { fixedSize yes; } }"
    r = b.mesh("fixed", "cartesianMesh", "balls", SIZES % rule)
    one, two = (len(read(r["case"])[4][name]) for name in ("ball1", "ball2"))
    assert one > 5 * two, f"{one} faces by the rule, {two} on the fixed ball"


@feature
def sizes_from_triangles(b):
    r = b.mesh("edges", "cartesianMesh", "balls", SIZES % "cellsPerTriangleEdge 1;")
    assert patch_width(r["case"], "ball1") < 0.04


@feature
def sizes_from_a_file(b):
    case = b.work / "asked.sizes"
    case.parent.mkdir(parents=True, exist_ok=True)
    spots = [(-0.6 + 0.02 * i, 0.7 + 0.02 * j, 0.02 * k, 0.025) for i in range(10) for j in range(5) for k in range(5)]
    case.write_text(f"{len(spots)}\n(\n" + "\n".join("(%g %g %g %g)" % s for s in spots) + "\n)\n")
    r = b.mesh("asked", "cartesianMesh", "balls", SIZES % f'sizesFrom "{case.resolve()}";')
    plain = b.mesh("plain", "cartesianMesh", "balls", "maxCellSize 0.1;")
    cloud = run_parts.points_of(r["case"])
    near = np.all((cloud > (-0.6, 0.7, 0)) & (cloud < (-0.42, 0.78, 0.08)), axis=1).sum()
    assert near > 60 and r["cells"] < 2 * plain["cells"], f"{near} points there"


def refined_volume(case, size):
    """Volume of the region where cells are no larger than size, from the points' spacing."""
    centres, volumes = cells(case)
    return centres[volumes < 1.3 * size**3], volumes[volumes < 1.3 * size**3]


@feature
def sizes_in_a_tapered_box(b):
    shape = "type taperedBox; cellSize 0.05; p0 (-0.9 0.6 0); p1 (1.6 0.6 0); side (0 1 0); size0 (0.1 0.2); size1 (0.4 1.2);"
    r = b.mesh("taper", "cartesianMesh", "balls", "maxCellSize 0.1; objectRefinements { t { %s } }" % shape)
    centres, _ = refined_volume(r["case"], 0.05)
    centres = centres[centres[:, 1] > 0.35]
    # The top of the box rises from 0.1 to 0.6 along its length, and one ring of cells is added around it
    for x, top in ((-0.6, 0.16), (0.35, 0.35), (1.4, 0.56)):
        reach = np.abs(centres[np.abs(centres[:, 0] - x) < 0.1][:, 2]).max()
        assert top - 0.06 < reach < top + 0.16, f"refined up to {reach} at x = {x}, the box ends at {top}"


@feature
def sizes_inside_a_surface(b):
    from make_parts import ball, write

    path = (b.work / "influence.stl").resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    write(path, {"ball": ball(np.array([1.1, 0.4, 0.4]), 0.35, 8)})
    asked = 'maxCellSize 0.1; surfaceMeshRefinement { b { surfaceFile "%s"; cellSize 0.0499; refineInside yes; } }' % path
    r = b.mesh("influence", "cartesianMesh", "balls", asked)
    centres, volumes = cells(r["case"])
    deep = np.linalg.norm(centres - (1.1, 0.4, 0.4), axis=1) < 0.25
    assert volumes[deep].max() < 1.5 * 0.05**3, "large cells were left inside"
    assert deep.sum() > 0.8 * 4.19 * 0.25**3 / 0.05**3


@feature
def stretching_from_a_plane(b):
    asked = """maxCellSize 0.1; anisotropicSources { p { type gradedPlane; origin (0 0 0.25); normal (0 0 1);
        scalingFactor 0.2; scalingDistance 0.04; gradingDistance 0.1; bothSides yes; } }"""
    r = b.mesh("graded", "cartesianMesh", "slot", asked)
    z = np.sort(cells(r["case"])[0][:, 2])
    levels = np.array([g.mean() for g in np.split(z, np.where(np.diff(z) > 0.004)[0] + 1) if len(g) > 50])
    steps = np.diff(levels)
    middle = np.argmin(np.abs(levels - 0.25))
    assert steps[middle] < 0.03 and steps[0] > 0.04 and steps[-1] > 0.04, f"steps {np.round(steps, 3)}"
    assert max(np.max(steps[1:] / steps[:-1]), np.max(steps[:-1] / steps[1:])) < 2.6, f"steps {np.round(steps, 3)}"


def tool(b, name, source, *words):
    """Run the stokesmesh program on a finished case, into a new one, and have checkMesh look at it."""
    case = b.work / name
    shutil.rmtree(case, ignore_errors=True)
    shutil.copytree(source / "system", case / "system")
    done = subprocess.run(["stokesmesh", words[0], source, *words[1:], "-o", case], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    log = subprocess.run(["checkMesh"], cwd=case, capture_output=True, text=True).stdout
    assert "Mesh OK" in log, f"{name}: " + " ".join(re.findall(r"\*\*\*(.*)", log))[:300]
    find = lambda what: float(re.search(what + r"[:=]?\s*=?\s*([\d.eE+-]+\d|\d)", log).group(1))  # noqa: E731
    kinds = ("hexahedra", "prisms", "pyramids", "tetrahedra", "polyhedra")
    return case, {k: int(find(rf"\n\s+{k}")) for k in kinds}, find("Total volume")


@feature
def cells_of_standard_shapes(b):
    source = b.mesh("mixed", "cartesianMesh", "slot", SIZES % "cellsAcrossGaps 4; largestGap 0.2;")["case"]
    _, kinds, volume = tool(b, "standard", source, "convert", "--standard-shapes")
    assert kinds["polyhedra"] == 0 and kinds["hexahedra"] > 5000
    close(volume, 1.05, 1e-6)


@feature
def cells_hex_core(b):
    source = b.mesh("round", "cartesianMesh", "pipe", "maxCellSize 0.08;")["case"]
    walls = ("--walls", "wall,inlet,outlet", "--rows", "2")
    _, kinds, _ = tool(b, "hexcore", source, "convert", "--hex-core", *walls)
    assert kinds["polyhedra"] == kinds["prisms"] == 0 and kinds["hexahedra"] > 2000 and kinds["tetrahedra"] > 20000


@feature
def cells_only_hexahedra(b):
    for mesher in ("tetMesh", "pMesh"):
        source = b.mesh(f"to_hex_{mesher}", mesher, "pipe", "maxCellSize 0.15;")["case"]
        _, kinds, _ = tool(b, f"allhex_{mesher}", source, "convert", "--all-hex")
        assert kinds.pop("hexahedra") > 10000 and not any(kinds.values()), kinds


@feature
def mesh_extruded_and_repeated(b):
    source = b.mesh("one", "cartesianMesh", "slot", SIZES % "cellsAcrossGaps 2; largestGap 0.2;")["case"]
    _, _, longer = tool(b, "longer", source, "extrude", "--patch", "side5", "--thickness", "0.5", "--layers", "5")
    close(longer, 1.05 + 0.5 * 0.5, 1e-6)
    _, _, three = tool(b, "three", source, "repeat", "--count", "3", "--by", "0,0,0.5")
    close(three, 3 * 1.05, 1e-6)


@feature
def narrow_places_are_kept(b):
    """One cell across a channel is lost by default, and half of the part with it."""
    lost = b.mesh("lost", "cartesianMesh", "slot", "maxCellSize 0.1;")
    kept = b.mesh("kept", "cartesianMesh", "slot", "maxCellSize 0.1; keepCellsIntersectingBoundary 1;", ok=False)
    assert lost["volume_error_pct"] < -50
    assert abs(kept["volume_error_pct"]) < 8, f"{kept['volume_error_pct']} % off with the setting"
    for r, warned in ((lost, True), (kept, False)):
        assert ("The mesh is not the whole part" in (r["case"] / "log.mesh").read_text()) == warned


def swept(b, name, part, size, more, *finish):
    """Prepare, mesh in the plane, and carry through: the three steps of a swept mesh."""
    case = b.work / name
    shutil.rmtree(case, ignore_errors=True)
    plain = b.mesh(f"{name}_plain", "cartesianMesh", part, f"maxCellSize {size};")["case"]
    shutil.copytree(plain / "system", case / "system")
    (case / "constant").mkdir()
    shutil.copy(b.parts / f"{part}.stl", case / "constant/part.stl")
    run_tool("sweep-prepare", case / "constant/part.stl", "-o", case / "constant/ribbon.stl", "--size", size)
    head = run_parts.HEAD % "meshDict"
    (case / "system/meshDict").write_text(f'{head}surfaceFile "constant/ribbon.stl";\nmaxCellSize {size};\n{more}\n')
    done = subprocess.run(["cartesian2DMesh"], cwd=case, capture_output=True, text=True)
    assert done.returncode == 0, done.stdout[-600:]
    run_tool("sweep-finish", case, "--surface", case / "constant/part.stl", *finish)
    log = subprocess.run(["checkMesh"], cwd=case, capture_output=True, text=True).stdout
    (case / "log.check").write_text(log)
    assert "Mesh OK" in log, " ".join(re.findall(r"\*\*\*(.*)", log))[:300]
    return case


@feature
def cells_swept_through_a_body(b):
    case = swept(b, "sweep", "slot", 0.05, "", "--layers", 12, "--ratio", 1.2, "--both-ends")
    centres, volumes = cells(case)
    close(volumes.sum(), 1.05, 1e-3)
    levels = np.unique(np.round(centres[:, 2], 6))
    assert len(levels) == 12, f"{len(levels)} layers"
    steps = np.diff(levels)
    close(steps[1] / steps[0], 1.2, 0.02)
    assert {"bottom", "top", "side3", "side8"} <= set(read(case)[4])


@feature
def cells_swept_with_layers(b):
    walls = 'boundaryLayers { patchBoundaryLayers { "wall" { nLayers 5; thicknessRatio 1.2; firstLayerThickness 0.004; } } }'
    case = swept(b, "sweep_pipe", "pipe", 0.08, walls, "--layers", 30)
    close(cells(case)[1].sum(), b.facts["pipe"]["volume"], 5e-3)
    found = stacks(case, "wall")
    close(np.median([h[0] for h in found]), 0.004)
    assert np.median([len(h) for h in found]) >= 5


def blocks(b, name, part, size, *more):
    """A structured mesh straight from the surface."""
    case = b.work / name
    shutil.rmtree(case, ignore_errors=True)
    plain = b.mesh("blocks_plain", "cartesianMesh", "ell", "maxCellSize 0.2;", ok=False)["case"]
    shutil.copytree(plain / "system", case / "system")
    said = run_tool("blocks", case, "--surface", b.parts / f"{part}.stl", "--size", size, *more)
    log = subprocess.run(["checkMesh"], cwd=case, capture_output=True, text=True).stdout
    (case / "log.check").write_text(log)
    assert "Mesh OK" in log, name + ": " + " ".join(re.findall(r"\*\*\*(.*)", log))[:300]
    worst = [float(re.search(p, log).group(1)) for p in (r"non-orthogonality Max: ([0-9.]+)", r"skewness = ([0-9.e-]+)")]
    kinds = {k: int(n) for k, n in re.findall(r"(hexahedra|prisms|polyhedra|tetrahedra): +([0-9]+)", log)}
    assert not kinds["prisms"] + kinds["polyhedra"] + kinds["tetrahedra"], kinds
    centres, volumes = cells(case)
    print(f"    {name}: {len(volumes)} cells, {worst[0]:.1f} degrees, skewness {worst[1]:.2f}. {said.splitlines()[0]}")
    return case, centres, volumes, worst


@feature
def blocks_between_square_faces(b):
    """Exact, with cells growing from the walls: twelve corners, a hole, and one that touches itself along an edge."""
    names = ",".join(["bottom", "top"] + [f"side{k}" for k in range(12)])
    case, _, volumes, worst = blocks(b, "blocks_slot", "slot", 0.1, "--first", 0.01, "--ratio", 1.2, "--walls", names)
    close(volumes.sum(), b.facts["slot"]["volume"], 1e-9)
    assert max(worst) < 0.1
    found = stacks(case, "side0")
    close([h[0] for h in found], 0.01, 1e-6)
    close([h[1] for h in found], 0.012, 1e-6)
    for part in ("drilled", "ell", "checker"):
        _, _, volumes, _ = blocks(b, f"blocks_{part}", part, 0.2)
        close(volumes.sum(), b.facts[part]["volume"], 1e-6)


@feature
def blocks_with_a_zone_inside(b):
    """The core of a drilled block as a zone of regular cells in one mesh with the rest."""
    case, centres, volumes, _ = blocks(
        b, "blocks_zone", "block_and_core", 0.25, "--zones", f"core={b.parts / 'core.stl'}"
    )
    close(volumes.sum(), 36, 1e-9)
    inside = (np.abs(centres[:, :2]) < 0.5).all(1)
    text = (case / "constant/polyMesh/cellZones").read_text()
    assert f"\n{inside.sum()}\n(" in text and "core" in text
    assert "core" in (case / "constant/polyMesh/faceZones").read_text()


@feature
def blocks_round_a_curve(b):
    """A pipe, an oval, a pipe wall with its bore off the middle and a bend: layers on the round walls."""
    layers = ("--first", 0.01, "--ratio", 1.2, "--walls")
    for part, walls, wide in (("pipe", "wall", 22), ("oval", "wall", 36), ("bored", "outside,bore", 36), ("elbow", "wall", 5)):
        case, _, volumes, worst = blocks(b, f"blocks_{part}", part, 0.1, *layers, walls)
        close(volumes.sum(), b.facts[part]["volume"], 8e-3)
        assert worst[0] < wide, worst
        first = [h[0] for h in stacks(case, walls.split(",")[0])]
        close(np.median(first), 0.01, 0.06)
    done = subprocess.run(
        ["stokesmesh", "blocks", b.work / "no", "--surface", b.parts / "gyroid.stl", "--size", "0.1"],
        capture_output=True,
        text=True,
    )
    assert done.returncode and "no single block" in done.stderr


@feature
def blocks_in_a_row(b):
    """Outlines one inside another along an axis: a shaft with three widths, a pipe with an orifice plate, a pipe wall with
    a square flange, and a square duct that opens into a wider one. Layers on the walls and on the steps."""
    layers = ("--first", 0.01, "--ratio", 1.2, "--walls", "walls,steps")
    for part, wide, off in (("shaft", 28, 9e-3), ("orifice", 28, 9e-3), ("flange", 46, 9e-3), ("widening", 46, 1e-6)):
        case, _, volumes, worst = blocks(b, f"row_{part}", part, 0.12, *layers)
        close(volumes.sum(), b.facts[part]["volume"], off)
        assert worst[0] < wide, worst
        for patch in ("walls", "steps"):
            close(np.median([h[0] for h in stacks(case, patch)]), 0.01, 0.15)
        assert set(read(case)[4]) == {"walls", "steps", "inlet", "outlet"}


@feature
def blocks_in_pipes_that_meet(b):
    """Tees with a branch of a quarter of the width up to the same, one that leans, a cross and a header: hexahedra only,
    layers of the height asked for on the wall, and the volume of the exact shape."""
    layers = ("--first", 0.01, "--ratio", 1.2, "--walls", "wall")

    def exact(length, *branches):
        """Of a pipe 0.5 in radius, less what of each branch lies within it: (radius, length from the axis, lean)."""
        total = np.pi * 0.25 * length
        for r, high, lean in branches:
            t = (np.arange(4000) + 0.5) / 4000 * np.pi - np.pi / 2
            inside = np.sum(2 * (r * np.cos(t)) ** 2 * np.sqrt(0.25 - (r * np.sin(t)) ** 2)) * np.pi / 4000
            total += np.pi * r * r * high - inside / np.cos(np.radians(lean))
        return total

    for part, volume in (
        ("tee", exact(4, (0.3, 1.5, 0))),
        ("tee_even", exact(4, (0.5, 1.8, 0))),
        ("tee_small", exact(4, (0.12, 1.2, 0))),
        ("tee_leaning", exact(4, (0.35, 1.8, 30))),
        ("crossing", exact(4, (0.35, 1.5, 0), (0.35, 1.2, 0))),
        ("header", exact(7.5, *[(0.35, 1.5, 0)] * 3)),
    ):
        case, _, volumes, worst = blocks(b, f"meet_{part}", part, 0.08, *layers)
        close(volumes.sum(), volume, 9e-3)
        assert worst[0] < 73 and worst[1] < 3.8, worst
        assert set(read(case)[4]) == {"wall", "low", "high", "branch"}
        close(np.median([h[0] for h in stacks(case, "wall")]), 0.01, 0.05)
    for part, why in (("tee_beside", "do not meet"), ("tee_at_the_end", "too near an end")):
        done = subprocess.run(
            ["stokesmesh", "blocks", b.work / "no", "--surface", b.parts / f"{part}.stl", "--size", "0.1"],
            capture_output=True,
            text=True,
        )
        assert done.returncode and why in done.stderr, done.stderr


@feature
def cells_through_a_stack_of_plates(b):
    """Three round plates of different width in one mesh, each a zone but the last: the same faces on both sides of each
    contact, and each plate's own volume."""
    zones = ",".join(f"{n}={b.parts / f'plate_{n}.stl'}" for n in ("low", "mid"))
    case, centres, volumes, _ = blocks(b, "stack", "plates", 0.06, "--along", 0.02, "--zones", zones)
    z = (centres @ rotate(np.eye(3)).T)[:, 2]  # the parts are turned
    for name, low, high in (("low", 0, 0.1), ("mid", 0.1, 0.15)):
        inside = (z > low) & (z < high)
        close(volumes[inside].sum(), b.facts[f"plate_{name}"]["volume"], 8e-3)
        text = (case / "constant/polyMesh/cellZones").read_text()
        assert f"\n{inside.sum()}\n(" in text and name in text
    close(volumes.sum(), b.facts["plates"]["volume"], 8e-3)


@feature
def mesh_with_a_thin_plate(b):
    source = b.mesh("open", "cartesianMesh", "slot", SIZES % "cellsAcrossGaps 4; largestGap 0.2;")["case"]
    where = ("--name", "plate", "--point", "1.5,0.5,0.25", "--normal", "0,0,1", "--box", "1.2,0,0", "1.8,1,1")
    marked, _, _ = tool(b, "marked", source, "zone-from-plane", *where)
    case, _, volume = tool(b, "plate", marked, "open-faces", "--zone", "plate", "--apart")
    sides = read(case)[4]["plate"]
    assert len(sides) % 2 == 0 and len(sides) >= 12, len(sides)
    close(volume, 1.05, 1e-6)


@feature
def tetrahedra_where_walls_lie_on_the_grid(b):
    """Flat walls on the planes of the octree once left the mesh a cell outside the part, 13 % too large."""
    for mesher in ("tetMesh", "pMesh"):
        r = b.mesh(f"grid_{mesher}", mesher, "drilled", "maxCellSize 0.1;", marked=True)
        assert abs(r["volume_error_pct"]) < 0.02, f"{mesher}: {r['volume_error_pct']} %"


def openings(case, region):
    """The areas of a body's faces at its two ends along z."""
    alone = case / "alone"
    shutil.rmtree(alone, ignore_errors=True)
    shutil.copytree(case / "constant" / region / "polyMesh", alone / "constant/polyMesh")
    points, faces, _, neighbour, _ = read(alone)
    z = points[np.unique(np.concatenate([np.asarray(f) for f in faces])), 2]
    low, high = z.min(), z.max()
    area = [0.0, 0.0]
    for f in faces[len(neighbour):]:
        p = points[f]
        for i, end in enumerate((low, high)):
            if np.abs(p[:, 2] - end).max() < 1e-6:
                c = p.mean(axis=0)
                area[i] += abs(0.5 * np.cross(p - c, np.roll(p, -1, axis=0) - c).sum(axis=0)[2])
    return area


@feature
def bodies_share_one_set_of_faces(b):
    """A square and a round channel, meshed with what surrounds them and cut apart along the wall."""
    exact = {"core": (4.0, 32.0), "tube": (b.facts["tube"]["volume"], 12.0 - b.facts["tube"]["volume"])}
    for mesher in ("cartesianMesh", "tetMesh", "pMesh"):
        for inner, outer, whole in (("core", "hole", "block_and_core"), ("tube", "shell", "shell_and_tube")):
            size = 0.17 if inner == "core" else 0.09
            source = b.mesh(f"one_{inner}_{mesher}", mesher, whole, f"maxCellSize {size};", marked=True)["case"]
            case = b.work / f"share_{inner}_{mesher}"
            shutil.rmtree(case, ignore_errors=True)
            shutil.copytree(source, case)
            (case / "constant/geometry").mkdir(parents=True, exist_ok=True)
            shutil.copy(b.parts / f"{inner}.stl", case / f"constant/geometry/body_{inner}.stl")
            said = run_tool("share", case, "--regions", f"{inner},{outer}")
            log = subprocess.run(["checkMesh"], cwd=case, capture_output=True, text=True).stdout
            faults = [line.strip()[:90] for line in log.splitlines() if "***" in line]
            volumes = []
            for region in (inner, outer):
                run_tool("quality", case / "constant" / region, "--json", case / "quality.json")
                volumes.append(json.loads((case / "quality.json").read_text())["volume"])
            off = [100 * (v / e - 1) for v, e in zip(volumes, exact[inner])]
            print(f"  {mesher} {inner}: {said.splitlines()[0]}; volumes off by {off[0]:.3f} % and {off[1]:.3f} %; {faults or 'Mesh OK'}")
            assert " 0 left whole" in said and "faces of " + inner + "_to_" + outer + " match" in said, said
            # Straight edges on a circle of radius 0.5 lose about 0.5 % of it at this size
            assert abs(off[0]) < (1.0 if inner == "tube" else 0.1) and abs(off[1]) < 0.3, off
            if inner == "core":
                # Its ends as well: a corner cut across there makes an opening too small, though the volume hardly shows it
                ends = openings(case, inner)
                print(f"  {mesher} {inner}: ends {ends[0]:.5f} and {ends[1]:.5f}, 1 each")
                close(np.array(ends), np.ones(2), 0.002)
            assert not faults, faults


@feature
def layers_grow_at_a_shared_wall(b):
    """Inside the flow only, at the height asked for; the wall stays one set of faces."""
    source = b.mesh("one_for_layers", "cartesianMesh", "block_and_core", "maxCellSize 0.17;", marked=True)["case"]
    case = b.work / "share_layers"
    shutil.rmtree(case, ignore_errors=True)
    shutil.copytree(source, case)
    (case / "constant/geometry").mkdir(parents=True, exist_ok=True)
    (case / "system/core").mkdir()
    shutil.copy(b.parts / "core.stl", case / "constant/geometry/body_core.stl")
    layers = "core_to_hole { nLayers 3; thicknessRatio 1.2; firstLayerThickness 0.01; }"
    text = (case / "system/meshDict").read_text()
    (case / "system/core/meshDict").write_text(text + f"\nboundaryLayers {{ patchBoundaryLayers {{ {layers} }} }}\n")
    run_tool("share", case, "--regions", "core,hole")
    run_tool("layers-start", case, "--name", "core")
    done = subprocess.run(["generateBoundaryLayers"], cwd=case, capture_output=True, text=True)
    assert done.returncode == 0, done.stdout[-400:]
    run_tool("layers-finish", case, "--name", "core")
    assert "faces of core_to_hole match" in run_tool("couple", case, "--regions", "core,hole")
    log = subprocess.run(["checkMesh"], cwd=case, capture_output=True, text=True).stdout
    assert "Mesh OK" in log, log[-600:]
    core = case / "only_core"
    shutil.copytree(case / "constant/core/polyMesh", core / "constant/polyMesh")
    found = stacks(core, "core_to_hole")
    close(np.median(np.array([h[:3] for h in found]), axis=0), 0.01 * 1.2 ** np.arange(3))


@feature
def bodies_meshed_apart_and_coupled(b):
    """The core in hexahedra and the block round it in tetrahedra: one wall, two sets of faces."""
    case = b.work / "apart"
    for name, mesher, part in (("core", "cartesianMesh", "core"), ("hole", "tetMesh", "drilled")):
        made = b.mesh(f"apart_{name}", mesher, part, "maxCellSize 0.2;", marked=True)["case"]
        to = case / "constant" / name / "polyMesh"
        shutil.rmtree(to, ignore_errors=True)
        shutil.copytree(made / "constant/polyMesh", to)
    said = run_tool("couple", case, "--regions", "core,hole")
    assert "do not match" in said, said
    boundary = (case / "constant/core/polyMesh/boundary").read_text()
    assert "mappedWall" in boundary and "intersection" in boundary
    run_tool("quality", case, "--json", case / "quality.json")
    close(json.loads((case / "quality.json").read_text())["volume"], 36.0, 1e-4)


@feature
def bodies_are_meshed_side_by_side(b):
    """The same two at the same time, against one after the other."""
    case = b.work / "together"
    shutil.rmtree(case, ignore_errors=True)
    plain = b.mesh("together_plain", "cartesianMesh", "core", "maxCellSize 0.2;")["case"]
    shutil.copytree(plain / "system", case / "system")
    (case / "constant/geometry").mkdir(parents=True)
    head = run_parts.HEAD % "meshDict" + 'surfaceFile "constant/geometry/domain.fms";\n'
    bodies = (("core", "cartesianMesh", "core", 0.06), ("hole", "tetMesh", "drilled", 0.12))
    for name, _, part, size in bodies:
        shutil.copy(b.parts / f"{part}.stl", case / f"constant/geometry/body_{name}.stl")
        (case / "system" / name).mkdir()
        (case / "system" / name / "meshDict").write_text(f"{head}maxCellSize {size};\n")
    words = [w for name, mesher, _, _ in bodies for w in ("--body", name, mesher)]
    took = {}
    for cores in (1, 2):
        start = time.perf_counter()
        said = run_tool("bodies", case, *words, "--cores", cores, "--mark", 30, "--improve", 65, 3.5)
        took[cores] = time.perf_counter() - start
        assert f"2 bodies meshed, {cores} at a time" in said, said
        assert "do not match" in run_tool("couple", case, "--regions", "core,hole")
    print(f"    one after the other {took[1]:.1f} s, side by side {took[2]:.1f} s")
    run_tool("quality", case, "--json", case / "quality.json")
    close(json.loads((case / "quality.json").read_text())["volume"], 36.0, 1e-4)
    assert not (case / "bodies").exists() and (case / "log.hole_tetMesh").is_file()
    (case / "system/hole/meshDict").write_text(head)  # no size: tetMesh stops
    done = subprocess.run(["stokesmesh", "bodies", case, *words, "--mark", "30"], capture_output=True, text=True)
    assert done.returncode and "hole: tetMesh failed" in done.stderr, done.stderr[-300:]
    assert "core: cartesianMesh" in done.stdout, "the other body is still made"


@feature
def fitted_in_smaller_steps(b):
    """The way to the surface set by hand: the same surface is met, by other cells."""
    gentle = "surfaceFitting { passes 5; step 0.3; largestMove 0.2; smoothing 15; }"
    for mesher in ("cartesianMesh", "tetMesh", "pMesh"):
        size = "maxCellSize 0.12;"
        usual = b.mesh(f"fit_usual_{mesher}", mesher, "dented", size, marked=True, ok=False)
        fitted = b.mesh(f"fit_gentle_{mesher}", mesher, "dented", f"{size} {gentle}", marked=True)
        keys = ("non_ortho", "skew", "volume_error_pct")
        print(f"    {mesher}: " + ", ".join(f"{k} {usual[k]} -> {fitted[k]}" for k in keys))
        assert "Surface fitting: 5 passes, step 0.3, 15 rounds" in (fitted["case"] / "log.mesh").read_text()
        assert abs(fitted["volume_error_pct"]) < abs(usual["volume_error_pct"]) + 0.2
        assert (usual["non_ortho"], usual["skew"]) != (fitted["non_ortho"], fitted["skew"])
    run_parts.CASES["fit_bad"] = ("cartesianMesh", "dented", True, f"{size} surfaceFitting {{ step 2; }}")
    said = run_parts.run("fit_bad", b.parts, b.work, b.facts, 4, 600)
    assert said["exit"] and "step is above 0" in said["error"], said


@feature
def cells_along_a_tilted_patch(b):
    """A tilted part turned to the grid and its mesh turned back: cubes, where the grid cut it at a slant before."""
    tilted = b.mesh("slant", "cartesianMesh", "ell", "maxCellSize 0.1;", marked=True)
    case = b.work / "aligned"
    shutil.rmtree(case, ignore_errors=True)
    shutil.copytree(tilted["case"] / "system", case / "system")
    (case / "constant/geometry").mkdir(parents=True)
    surface = case / "constant/geometry/domain.stl"
    shutil.copy(b.parts / "ell.stl", surface)
    assert "Turned by" in run_tool("surface-align", surface, "-o", surface, "--patch", "bottom")
    head = run_parts.HEAD % "meshDict" + 'surfaceFile "constant/geometry/domain.fms";\n'
    (case / "system/meshDict").write_text(f"{head}maxCellSize 0.1;\n")
    for program in (["surfaceFeatureEdges", "constant/geometry/domain.stl", "constant/geometry/domain.fms", "-angle", "30"], ["cartesianMesh"]):
        done = subprocess.run(program, cwd=case, capture_output=True, text=True)
        assert done.returncode == 0, done.stdout[-600:]
    run_tool("align-back", case, "--surface", surface)
    log = subprocess.run(["checkMesh"], cwd=case, capture_output=True, text=True).stdout
    found = []
    for text in ((tilted["case"] / "log.check").read_text(), log):
        whole, hexes = (int(re.search(rf"\n\s+{k}:\s+(\d+)", text).group(1)) for k in ("cells", "hexahedra"))
        found.append((whole - hexes, float(re.search(r"non-orthogonality Max: \S+ average: ([\d.]+)", text).group(1))))
    print(f"    cells that are not hexahedra, average non-orthogonality: {found[0]} -> {found[1]}")
    assert "Mesh OK" in log and found[1][0] < 0.1 * found[0][0] and found[1][1] < 0.5 * found[0][1]
    close(cells(case)[1].sum(), 3.0, 1e-6)
    points = np.array(read(case)[0])
    for corner in b.facts["ell"]["corners"]:
        assert np.min(np.linalg.norm(points - corner, axis=1)) < 1e-6, "not turned back to where it was"


@feature
def flat_bodies_joined(b):
    """Two domains in 2D: one cell through each, coupled at the line they share."""
    case = b.work / "flat"
    shutil.rmtree(case, ignore_errors=True)
    plain = b.mesh("flat_plain", "cartesianMesh", "core", "maxCellSize 0.2;")["case"]
    shutil.copytree(plain / "system", case / "system")
    (case / "constant/geometry").mkdir(parents=True)
    head = run_parts.HEAD % "meshDict" + 'surfaceFile "constant/geometry/domain.fms";\n'
    for name, part, size in (("core", "core", 0.05), ("hole", "drilled", 0.1)):
        surface = case / f"constant/geometry/body_{name}.stl"
        run_tool("sweep-prepare", b.parts / f"{part}.stl", "-o", surface, "--size", 0.1, "--direction", "0,0,1")
        (case / "system" / name).mkdir()
        (case / "system" / name / "meshDict").write_text(f"{head}maxCellSize {size};\n")
    run_tool("bodies", case, "--body", "core", "cartesian2DMesh", "--body", "hole", "cartesian2DMesh", "--mark", 30, "--cores", 2)
    said = run_tool("couple", case, "--regions", "core,hole")
    assert "do not match" in said, said
    log = subprocess.run(["checkMesh"], cwd=case, capture_output=True, text=True).stdout
    assert "Mesh OK" in log and "Mesh has 2 geometric (non-empty/wedge) directions" in log, log[-1500:]
    boundary = (case / "constant/core/polyMesh/boundary").read_text()
    assert "mappedWall" in boundary and "empty" in boundary
    centres, volumes = cells(case)
    assert len(np.unique(np.round(centres[:, 2], 6))) == 1, "one cell through"
    close(volumes.sum() / (centres[0, 2] * 2), 9.0, 1e-6)


@feature
def tiny_steps_pinched_out(b):
    """A step of 0.004 on a part in cells of 0.1."""
    surface = b.work / "pinched.stl"
    said = run_tool("surface-pinch", b.parts / "sliver.stl", "-o", surface, "--size", 0.02)
    assert "Under the size still: 0 edges, 0 narrow" in said, said
    check = json.loads(run_tool("surface-check", surface))
    assert check["closed"] and check["crossings"] == 0 and check["turned_edges"] == 0, check
    close(check["volume"], b.facts["sliver"]["volume"], 0.004)
    shutil.copy(surface, b.parts / "sliver_pinched.stl")
    b.facts["sliver_pinched"] = {"volume": check["volume"], "corners": []}
    before = b.mesh("sliver", "tetMesh", "sliver", "maxCellSize 0.1;", marked=True, ok=False)
    after = b.mesh("sliver_pinched", "tetMesh", "sliver_pinched", "maxCellSize 0.1;", marked=True)
    print(f"    non-orthogonality {before['non_ortho']} -> {after['non_ortho']}, faults before: {before['faults']}")


@feature
def plate_where_it_is_drawn(b):
    """A plate on no plane of the mesh: the cells it crosses are cut in two."""
    source = b.mesh("plain", "cartesianMesh", "core", "maxCellSize 0.1;", marked=True)["case"]
    where = ("--point", "0.03,0,2", "--normal", "1,0,0", "--box", "-1,-1,0.96", "1,1,3.04", "--wall", "core_to_hole")
    case, _, volume = tool(b, "cut", source, "cut-plane", *where)
    close(volume, 4.0, 1e-6)
    close(patch_area(case, "core_to_hole") - patch_area(source, "core_to_hole"), 2 * 2.1, 0.06)


@feature
def sides_become_periodic(b):
    """checkMesh reads the pair and would stop at faces that do not answer each other."""
    source = b.mesh("ends", "cartesianMesh", "core", "maxCellSize 0.1;", marked=True)["case"]
    case, _, volume = tool(b, "pair", source, "pair-sides", "--patches", "low_z,high_z")
    close(volume, 4.0, 1e-4)
    assert (case / "constant/polyMesh/boundary").read_text().count("cyclic;") == 2


@feature
def mesh_and_its_mirror_image(b):
    source = b.mesh("half", "cartesianMesh", "core", "maxCellSize 0.1;", marked=True)["case"]
    case, _, volume = tool(b, "whole", source, "reflect", "--normal", "0,0,1")
    close(volume, 8.0, 1e-6)
    close(patch_area(case, "core_to_hole"), 32.0, 1e-4)


@feature
def lost_edges_are_told(b):
    """The same block with and without its sharp edges marked."""
    good = b.mesh("kept_edges", "cartesianMesh", "ell_one_wall", "maxCellSize 0.1;", marked=True)["case"]
    lost = b.mesh("lost_edges", "cartesianMesh", "ell_one_wall", "maxCellSize 0.1;", ok=False)["case"]
    part = b.parts / "ell_one_wall.stl"
    assert ", 0 missed" in run_tool("fit-check", good, "--surface", part, "--stop")
    done = subprocess.run(["stokesmesh", "fit-check", lost, "--surface", part, "--stop"], capture_output=True, text=True)
    assert done.returncode != 0 and "sharp edges" in done.stderr, done.stdout


def far_from(points, line):
    """How far each point is from a line with corners, and how far along it the nearest place is."""
    best, along, before = np.full(len(points), np.inf), np.zeros(len(points)), 0.0
    for a, c in zip(line, line[1:]):
        d = c - a
        t = np.clip((points - a) @ d / (d @ d), 0, 1)
        off = np.linalg.norm(points - a - t[:, None] * d, axis=1)
        nearer = off < best
        best[nearer], along[nearer] = off[nearer], before + t[nearer] * np.linalg.norm(d)
        before += np.linalg.norm(d)
    return best, along, before


@feature
def drawn_lines_are_followed(b):
    """A bent line across the flat top of a block, and one drawn askew round a pipe: cells end all along both."""
    write(b.parts / "plank.stl", box((0, 0, 0), (2, 1, 0.5))[0])
    write(b.parts / "round.stl", pipe(0.5, 3.0))
    b.facts |= {"plank": {"volume": 1.0, "corners": []}, "round": b.facts["pipe"]}
    turn = np.linspace(0, 2 * np.pi, 49)
    lines = {
        "plank": np.array([(0, 0.3, 0.5), (0.9, 0.62, 0.5), (2, 0.4, 0.5)]),
        "round": np.array([0.5 * np.cos(turn), 0.5 * np.sin(turn), 1.5 + 0.3 * np.cos(turn)]).T,
    }
    for name, wall in (("plank", "high_z"), ("round", "wall")):
        line, file = lines[name], (b.work / f"{name}.txt").resolve()
        file.write_text("# x y z\n" + "\n".join(" ".join(f"{x:.9g}" for x in p) for p in line) + "\n")
        for program in ("cartesianMesh", "tetMesh"):
            mesh = [b.mesh(f"drawn_{name}_{i}", program, name, "maxCellSize 0.1;", marked=m) for i, m in enumerate((True, ["-lines", str(file)]))]
            found = []
            for r in mesh:
                assert r["ok"], r["faults"]
                points, faces, _, _, patches = read(r["case"])
                assert set(patches) == set(read(mesh[0]["case"])[4]), patches.keys()
                own = np.unique(np.concatenate([faces[i] for i in patches[wall]]))
                off, along, length = far_from(np.asarray(points)[own], line)
                there = np.sort(along[off < 0.003])
                found.append(np.diff(np.concatenate([[0], there, [length]])).max() / 0.1)
            print(f"    {program} {name}: longest way along the line without a point, in cells: {found[0]:.1f} -> {found[1]:.1f}")
            assert found[1] < 1.6 and found[0] > 3, found
    # One that divides nothing is told, and one that is not on the part is refused
    said = {}
    for name, rows in {"short": "0.5 0.5 0.5\n1 0.5 0.5\n", "off": "0.5,0.5,0.9\n1,0.5,0.9\n", "word": "0.5 0.5\n"}.items():
        (b.work / f"{name}.txt").write_text(rows)
        words = [str(b.parts / "plank.stl"), str(b.work / "no.fms"), "-lines", str(b.work / f"{name}.txt")]
        said[name] = subprocess.run(["surfaceFeatureEdges", *words], capture_output=True, text=True)
    assert said["short"].returncode == 0 and said["short"].stdout.count("A line ends at") == 2, said["short"].stdout
    assert said["off"].returncode != 0 and "away from the surface" in said["off"].stderr, said["off"].stderr
    assert said["word"].returncode != 0 and "row 1: not three numbers" in said["word"].stderr, said["word"].stderr


@feature
def false_edges_are_left_out(b):
    """A flat top with ten points standing out, whose triangles meet as sharply as the block's own edges.
    Tetrahedra forced onto them come out flat: 85.9 degrees off at worst, against 42.3 without."""
    kept, worst = {}, {}
    for name, more in {"all": [], "long": ["-shortest", "0.4"], "smooth": ["-smooth", "cast"]}.items():
        r = b.mesh(f"dented_{name}", "tetMesh", "dented", "maxCellSize 0.03;", marked=more or True, ok=False)
        log = (r["case"] / "log.edges").read_text()
        found = re.search(r"Kept (\d+) sharp edges", log)
        kept[name] = int(found.group(1)) if found else None
        check = (r["case"] / "log.check").read_text()
        worst[name] = float(re.search(r"non-orthogonality Max: ([0-9.]+)", check).group(1))
        print("   ", name, kept[name], r["cells"], "cells, worst non-orthogonality", round(worst[name], 1))
    # The block's own: twelve edges, eight of them in 40 pieces round the grid and the bottom, four upright
    assert kept["long"] == kept["smooth"] == 8 * 40 + 4, kept
    assert max(worst["long"], worst["smooth"]) < 0.7 * worst["all"], worst
    case = b.work / "dented_smooth"
    done = subprocess.run(
        ["surfaceFeatureEdges", "part.stl", "no.fms", "-smooth", "nose"], cwd=case, capture_output=True, text=True
    )
    assert done.returncode != 0 and "no patch nose" in done.stdout + done.stderr


def patch_area(case, patch):
    points, faces, _, _, patches = read(case)
    total = 0.0
    for f in patches[patch]:
        p = points[faces[f]]
        total += 0.5 * np.linalg.norm(np.cross(p - p[0], np.roll(p, -1, 0) - p[0]).sum(0))
    return total


def run_tool(*words):
    done = subprocess.run(["stokesmesh", *map(str, words)], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    return done.stdout


@feature
def surface_wrapped_and_meshed(b):
    """Two boxes that cross, one with a hole in its lid: a surface no mesher takes, made into one it does."""
    from make_parts import box, write

    b.work.mkdir(parents=True, exist_ok=True)
    one, _ = box((0, 0, 0), (1, 1, 1))
    two, _ = box((0.5, 0.25, 0.3), (1.6, 0.75, 0.8))
    w = 0.04
    lid = [((x0, y0, 1), (x1, y0, 1), (x1, y1, 1)) for x0, y0, x1, y1 in ((0, 0, 1, 0.5 - w), (0, 0.5 + w, 1, 1), (0, 0.5 - w, 0.5 - w, 0.5 + w), (0.5 + w, 0.5 - w, 1, 0.5 + w))]
    lid += [((x0, y0, 1), (x1, y1, 1), (x0, y1, 1)) for (x0, y0, _), _, (x1, y1, _) in lid]
    one["high_z"] = lid
    write(b.work / "dirty.stl", {**{"a_" + k: v for k, v in one.items()}, **{"b_" + k: v for k, v in two.items()}})
    found = json.loads(run_tool("surface-check", b.work / "dirty.stl"))
    assert found["crossings"] > 0 and found["open_edges"] > 0
    leak = json.loads(run_tool("surface-leak", b.work / "dirty.stl", "--size", 0.02, "--inside", "0.2,0.2,0.5"))
    assert leak["open"] and abs(leak["width"] - 2 * w) < 0.03, leak["width"]
    run_tool("surface-wrap", b.work / "dirty.stl", "--size", 0.03, "--gap", 0.12, "-o", b.parts / "wrapped.stl")
    b.facts["wrapped"] = {"volume": 1 + 1.1 * 0.5 * 0.5 - 0.5 * 0.5 * 0.5, "corners": []}
    clean = json.loads(run_tool("surface-check", b.parts / "wrapped.stl"))
    assert clean["closed"] and clean["crossings"] == 0 and clean["pieces"] == 1
    r = b.mesh("from_wrap", "cartesianMesh", "wrapped", "maxCellSize 0.06;")
    assert abs(r["volume_error_pct"]) < 1.5, r["volume_error_pct"]


@feature
def surface_made_even(b):
    run_tool("surface-remesh", b.parts / "ell.stl", "--length", 0.15, "-o", b.parts / "even.stl")
    b.facts["even"] = b.facts["ell"]
    found = json.loads(run_tool("surface-check", b.parts / "even.stl"))
    assert found["closed"] and found["triangles"] > 500 and abs(found["volume"] - 3) < 1e-6
    r = b.mesh("from_even", "cartesianMesh", "even", "maxCellSize 0.1;")
    assert r["corners_missed"] == 0 and abs(r["volume_error_pct"]) < 0.01


def said(case):
    """What the mesher's log says about the finished mesh."""
    return (case / "log.mesh").read_text(errors="replace").split("The mesh fills")[-1]


@feature
def log_says_what_helps(b):
    """A tip the mesh does not reach is named, and the setting the log gives reaches it."""
    size = "maxCellSize 0.06;"
    short = b.mesh("tip_short", "cartesianMesh", "wedge", size)
    log = said(short["case"])
    assert short["volume_error_pct"] < -2 and "stops short of 2 points" in log, log[:500]
    where = np.array(re.search(r"furthest is at \(([^)]*)\)", log)[1].split(), float)
    corners = np.array(b.facts["wedge"]["corners"], float)
    assert np.linalg.norm(corners - where, axis=1).min() < 1e-6, where
    assert "keepCellsIntersectingBoundary" in log

    full = b.mesh("tip_full", "cartesianMesh", "wedge", size + " keepCellsIntersectingBoundary yes;")
    assert abs(full["volume_error_pct"]) < 0.05 and "What helps" not in said(full["case"])

    rough = b.mesh("rough_said", "cartesianMesh", "gyroid", "maxCellSize 0.03;", marked=True, ok=False)
    assert ("Faces checkMesh will complain about" in said(rough["case"])) == (not rough["ok"])


@feature
def ship_hull(b):
    """The tutorial passes checkMesh, and uses no value that was never set: that stopped one run in four."""
    case = b.work / "ship"
    shutil.rmtree(case, ignore_errors=True)
    here = Path(__file__).resolve().parent
    shutil.copytree(here.parent / "tutorials/cartesianMesh/ship5415Octree", case)
    unset = b.work / "unset_memory.so"
    subprocess.run(["g++", "-O1", "-shared", "-fPIC", "-o", unset, here / "unset_memory.C"], check=True)
    # At 75 degrees fewer edges are marked, and layers of no height arise at the ends
    for angle, good in ((75, False), (45, True)):
        shutil.rmtree(case / "constant/polyMesh", ignore_errors=True)
        subprocess.run(
            ["surfaceFeatureEdges", "5415Joined2.stl", "5415Joined3.ftr", "-angle", str(angle)], cwd=case, check=True, capture_output=True
        )
        with open(case / "log.mesh", "w") as out:
            code = subprocess.run(
                ["cartesianMesh"], cwd=case, stdout=out, stderr=subprocess.STDOUT, env={**os.environ, "LD_PRELOAD": str(unset.resolve())}
            ).returncode
        assert code == 0, f"{angle} degrees: exit {code}"
    r = run_parts.check(case)
    assert r["ok"] or not good, r["faults"]


@feature
def mesh_improved(b):
    """Two faces of this lattice are too skewed; moving a few points settles them."""
    r = b.mesh("rough", "cartesianMesh", "gyroid", "maxCellSize 0.03;", marked=True, ok=False)
    tool(b, "smooth", r["case"], "improve")


@feature
def meshers_say_how_the_mesh_stands(b):
    """The mesher's own summary is that of `quality`, nothing asks in a log, and the rounds end with a mesh that misses less."""
    r = b.mesh("stands", "cartesianMesh", "gyroid", "maxCellSize 0.03;", marked=True, ok=False)
    log = (r["case"] / "log.mesh").read_text(errors="replace")
    row = r"(non-orthogonality|skewness|orthogonal quality|volume ratio|face flatness) +\w+ ([0-9.-]+), (none|\d+) of the"
    said = {n: (float(v), 0 if k == "none" else int(k)) for n, v, k in re.findall(row, log)}

    def targets():
        run_tool("quality", r["case"], "--json", r["case"] / "q.json")
        return {t["name"]: (t["worst"], t["missed"]) for t in json.loads((r["case"] / "q.json").read_text())["targets"]}

    before = targets()
    print("  " + ", ".join(f"{n} {v:.3g} ({k})" for n, (v, k) in said.items()))
    assert said.keys() == before.keys() and "Keep this mesh?" not in log and re.search(r"The mesh has \d+ cells", log)
    for n, (worst, missed) in before.items():
        assert abs(said[n][0] / worst - 1) < 0.01 and abs(said[n][1] - missed) <= 1, (n, said[n], worst, missed)
    assert run_tool("improve", r["case"], "--ask") == "", "a question without anybody there"
    missed = sum(k for _, k in before.values())
    run_tool("improve", r["case"], "--tries", 3, "--minutes", 1)
    after = sum(k for _, k in targets().values())
    print(f"  {missed} faces and cells missed a target, {after} after the rounds")
    assert missed and after < missed


@feature
def whole_mesh_improved(b):
    """Every mean and 99th percentile falls or stays, no worst value rises, and the walls and their layers do not move."""
    layers = ("--walls", "wall", "--layers", 4, "--first", 0.01)
    for part, way in (("pipe", "polyhedra"), ("pipe", "poly-hexcore"), ("elbow", "tetrahedra")):
        case = filled(b, f"whole_{part}_{way}", part, 0.08, "--with", way, *layers)["case"]
        volume, stood = cells(case)[1].sum(), stacks(case, "wall")
        said = run_tool("improve", case, "--small", 0.2, "--whole")
        rows = re.findall(r"^([a-z-][a-z -]*?) +([0-9.]+) -> ([0-9.]+) +([0-9.]+) -> ([0-9.]+) +([0-9.]+) -> ([0-9.]+)", said, re.M)
        assert len(rows) == 4, said
        for name, *numbers in rows:
            was, now = [float(x) for x in numbers[::2]], [float(x) for x in numbers[1::2]]
            assert all(y <= 1.002 * x + 0.001 for x, y in zip(was, now)), (part, way, name, was, now)
        angle = [float(x) for x in rows[0][1:3]]
        print(f"    {part}, {way}: mean angle {angle[0]:.1f} to {angle[1]:.1f} degrees")
        assert rows[0][0] == "non-orthogonality" and angle[1] < angle[0]
        r = run_parts.check(case)
        assert r["ok"], r["faults"]
        close(cells(case)[1].sum(), volume, 1e-6)
        now = stacks(case, "wall")
        assert len(now) == len(stood) and all(np.allclose(x[:4], y[:4], rtol=1e-6) for x, y in zip(now, stood)), "a layer has moved"


def filled(b, name, part, length, *words, ok=True):
    """A part's surface made even, then a volume mesh from exactly that surface. checkMesh's findings, and the case."""
    case = b.work / name
    shutil.rmtree(case, ignore_errors=True)
    run_parts.prepare(case)
    run_tool("surface-remesh", b.parts / f"{part}.stl", "--length", length, "-o", case / "s.stl")
    run_tool("fill", case, "--surface", case / "s.stl", *words)
    r = run_parts.check(case)
    assert r["ok"] or not ok, f"{name}: checkMesh says {r['faults']}"
    r["surface"] = json.loads(run_tool("surface-check", case / "s.stl"))
    r["case"] = case
    return r


@feature
def one_passage_of_many(b):
    """A twisted blade passage with a gap over the blade: its sides get the same faces, and OpenFOAM takes them as a pair.
    Then the same mesh changed in place, and a pipe that repeats along itself."""
    layers = ("--layers", 4, "--first", 0.01)

    def paired(name, part, length, sides, walls, way, turned):
        case = b.work / name
        shutil.rmtree(case, ignore_errors=True)
        run_parts.prepare(case)
        run_tool("surface-remesh", b.parts / f"{part}.stl", "--length", length, "-o", case / "s.stl", "--same-sides", sides)
        run_tool("fill", case, "--surface", case / "s.stl", "--with", way, "--walls", walls, *layers, "--same-sides", sides)
        said = run_tool("pair-sides", case, "--patches", sides)
        assert turned in said and "within 0.00 %" in said, said
        r = run_parts.check(case)
        assert r["ok"], (name, r["faults"])
        close(cells(case)[1].sum(), b.facts[part]["volume"], 0.02)
        print(f"    {part}, {way}: {r['cells']} cells, {said.split(';')[0]}")
        return case

    for way in ("tetrahedra", "hexcore", "polyhedra", "poly-hexcore"):
        case = paired(f"passage_{way}", "passage", 0.1, "side_a,side_b", "hub,shroud,blade", way, "turned 40.0000 degrees")
    run_tool("improve", case, "--small", 0.1, "--join")
    r = run_parts.check(case)
    assert r["ok"], r["faults"]
    paired("pipe_repeats", "pipe", 0.12, "inlet,outlet", "wall", "polyhedra", "moved")


@feature
def filled_from_the_surface_mesh(b):
    """The four fills of one pipe. The first two have the surface mesh's own triangles on the outside."""
    cells = {}
    for way in ("tetrahedra", "hexcore", "polyhedra", "poly-hexcore"):
        r = filled(b, f"fill_{way}", "pipe", 0.05, "--with", way, "--walls", "wall")
        cells[way] = r["cells"]
        faces = sum(len(p) for p in read(r["case"])[4].values())
        if way in ("tetrahedra", "hexcore"):
            assert faces == r["surface"]["triangles"], (way, faces, r["surface"]["triangles"])
            close(r["volume"], r["surface"]["volume"], 1e-6)
        else:
            # Corners of the polygons lie on the curve, not on the triangles, so more of the pipe is there
            assert faces < 0.6 * r["surface"]["triangles"]
            assert abs(r["volume"] / b.facts["pipe"]["volume"] - 1) < 0.005, r["volume"]
    assert cells["polyhedra"] < 0.3 * cells["tetrahedra"], cells
    assert cells["poly-hexcore"] < 0.4 * cells["hexcore"], cells


@feature
def filled_over_layers(b):
    words = ("--walls", "wall", "--layers", 5, "--first", 0.004, "--ratio", 1.2)
    for way in ("tetrahedra", "hexcore", "polyhedra", "poly-hexcore"):
        r = filled(b, f"fill_layers_{way}", "pipe", 0.06, "--with", way, *words)
        h = np.median(np.array([h[:5] for h in stacks(r["case"], "wall") if len(h) >= 5]), axis=0)
        close(h, 0.004 * 1.2 ** np.arange(5), 0.04)


@feature
def filled_with_other_layers_on_each_wall(b):
    """Every wall has the number and the heights asked for on it, and they step down one at a time where walls meet."""
    asked = {"low_x": (8, 0.002, 1.3), "low_y": (3, 0.01, 1.2), "high_y": (5, 0.004, 1.25), "low_z": (5, 0.004, 1.25)}
    low, high = np.zeros(3), np.array([1.5, 1.0, 1.0])
    solid = box(low, high)[0]
    write(b.parts / "four_walls.stl", solid)
    words = ["--walls", "low_x,low_y,high_y,low_z", "--layers", 5, "--first", 0.004, "--ratio", 1.25]
    words += [w for name in ("low_x", "low_y") for w in ("--layers-on", name, *asked[name])]
    for way in ("tetrahedra", "hexcore", "polyhedra", "poly-hexcore"):
        r = filled(b, f"layers_on_{way}", "four_walls", 0.06, "--with", way, *words)
        close(r["volume"], 1.5, 1e-6)
        for name, (n, first, ratio) in asked.items():
            found = stacks(r["case"], name, square=True)
            # Well inside the wall; near the others there are fewer
            own = [h for h in found if len(h) >= n]
            assert r["non_ortho"] < 70 and len(own) > 0.25 * len(found), (way, name, np.bincount([len(h) for h in found]))
            close(np.median([h[:n] for h in own], axis=0), first * ratio ** np.arange(n), 0.02)

    # Two bodies with their own on either side of the wall between them
    case = b.work / "layers_on_bodies"
    shutil.rmtree(case, ignore_errors=True)
    run_parts.prepare(case)
    (case / "constant/geometry").mkdir(parents=True, exist_ok=True)
    for name, part in (("core", "core"), ("hole", "drilled")):
        shutil.copy(b.parts / f"{part}.stl", case / f"constant/geometry/body_{name}.stl")
    on = ("--layers-on", "core_to_hole", 6, 0.004, 1.2, "--layers-on", "hole/hole_to_core", 3, 0.02, 1.1)
    said = run_tool("fill-bodies", case, "--regions", "core,hole", "--length", 0.1, "--with", "tetrahedra", *on)
    assert " match\n" in said and "do not match" not in said and run_parts.check(case)["ok"], said
    for name, n, first in (("core", 6, 0.004), ("hole", 3, 0.02)):
        wall = "core_to_hole" if name == "core" else "hole_to_core"
        alone = b.work / f"layers_on_{name}"
        shutil.rmtree(alone, ignore_errors=True)
        shutil.copytree(case / "constant" / name / "polyMesh", alone / "constant/polyMesh")
        found = [h for h in stacks(alone, wall, square=True) if len(h) >= n]
        assert len(found) > 100, (name, len(found))
        close(np.median([h[0] for h in found]), first, 0.02)


@feature
def filled_with_sharp_edges(b):
    """Layers on all walls of parts with inner and outer corners, whose shape has to stay exactly as it is."""
    for part, length in (("ell", 0.12), ("drilled", 0.25), ("wedge", 0.07)):
        faces = ",".join(run_parts.solids(b.parts / f"{part}.stl"))
        for way in ("tetrahedra", "poly-hexcore"):
            r = filled(b, f"fill_{part}_{way}", part, length, "--with", way, "--walls", faces, "--layers", 4, "--first", length / 12)
            close(r["volume"], b.facts[part]["volume"], 1e-4)


@feature
def walls_that_nearly_touch(b):
    """Two balls a fiftieth of a cell apart, and a shaft whose bearing is closer than a flat triangle's curve is deep."""
    room, _ = box((-1.2, -1, -0.503), (2.6, 1, 1))
    balls = {f"ball{k}": inside_out(ball(np.array([1.002 * k, 0, 0]), 0.5, 24)) for k in (0, 1)}
    write(b.parts / "balls.stl", room | balls)
    for way in ("tetrahedra", "poly-hexcore"):
        words = ("--with", way, "--walls", "ball0,ball1,low_z", "--layers", 4, "--first", 0.008)
        r = filled(b, f"fill_balls_{way}", "balls", 0.1, *words)
        # Repairs at the contact keep to the balls, instead of cutting across them
        close(r["volume"], r["surface"]["volume"], 4e-4)

    n, high, off = 180, 0.4, 0.001
    turn = 2 * np.pi * np.arange(n + 1) / n
    ring = lambda r, x, z: np.stack([x + r * np.cos(turn), r * np.sin(turn), np.full(n + 1, z)], 1)
    s, t, u, v = ring(0.5, off, 0), ring(0.5, off, high), ring(0.502, 0, 0), ring(0.502, 0, high)
    band = lambda p, q: [x for i in range(n) for x in ((p[i], p[i + 1], q[i + 1]), (p[i], q[i + 1], q[i]))]
    write(b.parts / "bearing.stl", {"shaft": band(t, s), "bearing": band(u, v), "low": band(s, u), "high": band(v, t)})
    even = b.work / "bearing.stl"
    for gaps in (0.25, 0):
        # Without the knob the triangles come out longer and cross at first, and are then made shorter there alone
        run_tool("surface-remesh", b.parts / "bearing.stl", "--length", 0.1, "--clearance", gaps, "-o", even)
        said = json.loads(run_tool("surface-check", even))
        assert said["crossings"] == 0, (gaps, said)
        if gaps:
            close(said["volume"], np.pi * (0.502**2 - 0.25) * high, 0.02)
    case = b.work / "film"
    shutil.rmtree(case, ignore_errors=True)
    run_parts.prepare(case)
    words = ("--size", 0.008, "--along", 0.05, "--first", 2e-4, "--walls", "shaft,bearing")
    run_tool("blocks", case, "--surface", b.parts / "bearing.stl", *words)
    r = run_parts.check(case)
    assert r["ok"], r["faults"]
    close(r["volume"], np.pi * (0.502**2 - 0.25) * high, 0.01)


@feature
def filled_up_to_a_square_box(b):
    """A ball in a long box. The cubes go right up to its sides, which come out exactly, each its own patch."""
    low, high = np.array([-4.0, -3.0, -3.0]), np.array([8.0, 3.2, 3.0])
    sides = box(low, high)[0]
    body = inside_out(ball(np.zeros(3), 0.5, 24))
    write(b.parts / "ball_in_box.stl", sides | {"body": body})
    named = ",".join(sides)
    words = ("--on", "body", 0.1, "--walls", "body", "--layers", 3, "--first", 0.01, "--largest", 0.8)
    room = float(np.prod(high - low))
    for way in ("hexcore", "poly-hexcore"):
        case = b.work / f"fill_square_{way}"
        shutil.rmtree(case, ignore_errors=True)
        run_parts.prepare(case)
        run_tool("surface-remesh", b.parts / "ball_in_box.stl", "--length", 0.8, *words[:3], "-o", case / "s.stl")
        fill = ("fill", case, "--surface", case / "s.stl", "--with", way, *words[3:])
        run_tool(*fill)
        before = run_parts.check(case)
        said = run_tool(*fill, "--square", named)
        assert "too near" not in said, said
        r = run_parts.check(case)
        assert r["ok"], r["faults"]
        solid = room - r["volume"]
        assert 0.97 < solid / (np.pi / 6) < 1.0, solid
        assert r["cells"] < before["cells"], (r["cells"], before["cells"])
        points, faces, _, _, patches = read(case)
        for name in sides:
            axis = "xyz".index(name[-1])
            at = (low if name.startswith("low") else high)[axis]
            own = [np.asarray(points)[f] for f in (faces[i] for i in patches[name])]
            assert max(abs(p[:, axis] - at).max() for p in own) < 1e-9, name
            area = sum(np.linalg.norm(0.5 * np.cross(p - p[0], np.roll(p, -1, 0) - p[0]).sum(0)) for p in own)
            close(area, room / (high - low)[axis], 1e-9)
        h = [len(x) for x in stacks(case, "body")]
        assert min(h) >= 3, np.bincount(h)
    # Too near a side for cubes between them, the box is filled the usual way
    near = inside_out(ball(np.array([-3.45, 0.0, 0.0]), 0.5, 24))
    write(b.parts / "ball_near.stl", sides | {"body": near})
    run_tool("surface-remesh", b.parts / "ball_near.stl", "--length", 0.8, *words[:3], "-o", case / "s.stl")
    said = run_tool("fill", case, "--surface", case / "s.stl", "--with", "hexcore", "--square", named, "--largest", 0.8)
    assert "too near" in said and run_parts.check(case)["ok"], said


@feature
def filled_round_a_body_on_the_ground(b):
    """A block and a tower standing on the bottom of a square box. Cubes go up to all six sides, and what is left of the
    ground between them and the body has no more and no less than its area."""
    low, high = np.array([-4.0, -5.0, 0.0]), np.array([6.0, 5.0, 5.0])
    top = {"block": 1.0, "tower": 3.0}
    whole = [(-4.0, -5.0, 0.0), (6.0, -5.0, 0.0), (6.0, 5.0, 0.0), (-4.0, 5.0, 0.0)]
    foot = [(-0.5, -0.5, 0.0), (0.5, -0.5, 0.0), (0.5, 0.5, 0.0), (-0.5, 0.5, 0.0)]
    ground = []
    for k in range(4):
        a, c, d, e = whole[k], whole[(k + 1) % 4], foot[(k + 1) % 4], foot[k]
        ground += [(a, d, c), (a, e, d)]
    for name, height in top.items():
        sides = dict(box(low, high)[0]) | {"low_z": ground}
        body = dict(box((-0.5, -0.5, 0.0), (0.5, 0.5, height))[0])
        body.pop("low_z")
        write(b.parts / f"{name}.stl", sides | {"body": [tuple(reversed(t)) for f in body.values() for t in f]})
        for way in ("hexcore", "poly-hexcore"):
            for layers in ((), ("--walls", "body", "--layers", 5, "--first", 0.004)):
                case = b.work / f"fill_standing_{name}_{way}"
                shutil.rmtree(case, ignore_errors=True)
                run_parts.prepare(case)
                run_tool("surface-remesh", b.parts / f"{name}.stl", "--length", 0.8, "--on", "body", 0.12, "-o", case / "s.stl")
                words = ("--with", way, "--largest", 0.8, "--square", ",".join(sides), *layers)
                said = run_tool("fill", case, "--surface", case / "s.stl", *words)
                assert "too near" not in said and "again" not in said, said
                r = run_parts.check(case)
                assert r["ok"] and r["non_ortho"] < 70, (name, way, r)
                close(r["volume"], 500.0 - height, 1e-6)
                points, faces, _, _, patches = read(case)
                own = [np.asarray(points)[faces[i]] for i in patches["low_z"]]
                assert max(abs(p[:, 2]).max() for p in own) < 1e-9
                area = sum(np.cross(p - p[0], np.roll(p, -1, 0) - p[0]).sum(0)[2] / 2 for p in own)
                close(-area, 99.0, 1e-6)


@feature
def filled_finer_in_places(b):
    """Smaller cells in a wake, a box, a cylinder, a ball and near a body, in every kind of fill."""
    low, high = (-4.0, -3.0, -3.0), (8.0, 3.2, 3.0)
    sides = box(low, high)[0]
    write(b.parts / "ball_in_box.stl", sides | {"body": inside_out(ball(np.zeros(3), 0.5, 24))})
    size = 0.16
    places = {
        "cone:0.6,0,0,4.4,0,0,0.5,0.9": lambda p: (
            (p[:, 0] > 0.6) & (p[:, 0] < 4.4) & (np.hypot(p[:, 1], p[:, 2]) < 0.5 + 0.4 * (p[:, 0] - 0.6) / 3.8)
        ),
        "box:-3,-2,-2,-2,-1,-1": lambda p: np.all((p > (-3, -2, -2)) & (p < (-2, -1, -1)), axis=1),
        "cylinder:-3,1.5,-1,-3,1.5,1,0.5": lambda p: (abs(p[:, 2]) < 1) & (np.hypot(p[:, 0] + 3, p[:, 1] - 1.5) < 0.5),
        "ball:6,1.5,1.2,0.7": lambda p: np.linalg.norm(p - (6, 1.5, 1.2), axis=1) < 0.7,
        "near:body,0.4": lambda p: np.linalg.norm(p, axis=1) < 0.9,
    }
    finer = [w for place in places for w in ("--finer", place, size)]
    case = b.work / "finer"
    shutil.rmtree(case, ignore_errors=True)
    run_parts.prepare(case)
    run_tool("surface-remesh", b.parts / "ball_in_box.stl", "--length", 0.8, "--on", "body", 0.12, *finer, "-o", case / "s.stl")
    # The volume of a cell whose edges are as long as one; of a polyhedron round a point of such tetrahedra
    for way, of_one in (("tetrahedra", 0.118), ("hexcore", 1.0), ("polyhedra", 0.65), ("poly-hexcore", 1.0)):
        words = ("fill", case, "--surface", case / "s.stl", "--with", way, "--largest", 0.8, *finer)
        run_tool(*words, *(("--square", ",".join(sides)) if way == "poly-hexcore" else ()))
        r = run_parts.check(case)
        assert r["ok"], f"{way}: {r['faults']}"
        middle, volume = cells(case)
        elsewhere = np.ones(len(volume), bool)
        found = []
        for place, inside in places.items():
            own = inside(middle)
            elsewhere &= ~own
            # As much room as cells of the size asked for would take, or less
            found.append((volume[own].mean() / of_one) ** (1 / 3) / size)
            assert 0.4 < found[-1] < 1.15, f"{way}: cells of {found[-1]:.2f} times the size in {place}"
        assert volume[elsewhere].max() > 0.05, "the whole mesh became fine"
        print(f"  {way}: {r['cells']} cells, sizes {np.round(found, 2)} of those asked for")

    # Several bodies: finer near the wall between two of them, on both sides of it
    count = {}
    for more in ((), ("--finer", "near:chip/chip_to_air,0.05", 0.04)):
        case = b.work / "finer_bodies"
        shutil.rmtree(case, ignore_errors=True)
        run_parts.prepare(case)
        (case / "constant/geometry").mkdir(parents=True, exist_ok=True)
        for name in ("air", "chip", "heater"):
            shutil.copy(b.parts / f"{name}.stl", case / f"constant/geometry/body_{name}.stl")
        said = run_tool("fill-bodies", case, "--regions", "air,chip,heater", "--length", 0.1, "--with", "polyhedra", *more)
        assert said.count(" match\n") == 2 and run_parts.check(case)["ok"], said
        for name in ("air", "chip"):
            log = subprocess.run(["checkMesh", "-region", name], cwd=case, capture_output=True, text=True).stdout
            count.setdefault(name, []).append(int(re.search(r"cells: +(\d+)", log)[1]))
    print(f"  cells of the bodies before and after: {count}")
    assert all(after > 1.5 * before for before, after in count.values()), count


@feature
def body_put_into_another_mesh(b):
    """A ball with layers in a small box of its own, put into a block mesh twice, the second time turned."""
    outside = {"outside": [t for f in box((-1, -1, -1), (1, 1, 1))[0].values() for t in f]}
    write(b.parts / "ball_box.stl", outside | {"ball": inside_out(ball(np.zeros(3), 0.5, 24))})
    write(b.parts / "around.stl", box((-3, -2.4, -2.4), (6, 2.4, 2.4))[0])
    body, tunnel = b.work / "insert_body", b.work / "insert_tunnel"
    for case in (body, tunnel):
        shutil.rmtree(case, ignore_errors=True)
        run_parts.prepare(case)
    run_tool("surface-remesh", b.parts / "ball_box.stl", "--length", 0.2, "--on", "ball", 0.08, "-o", body / "s.stl")
    layers = ("--walls", "ball", "--layers", 5, "--first", 0.01)
    run_tool("fill", body, "--surface", body / "s.stl", "--with", "poly-hexcore", *layers, "--largest", 0.2)
    run_tool("blocks", tunnel, "--surface", b.parts / "around.stl", "--size", 0.2)
    solid = 8 - run_parts.check(body)["volume"]
    heights = [h[:5] for h in stacks(body, "ball")]
    run_tool("insert", tunnel, "--mesh", body, "--outer", "outside", "--zone", "first")
    turned = ("--turn", "1,1,0", 30, "--by", "3.03,0.2,-0.1")
    run_tool("insert", tunnel, "--mesh", body, "--outer", "outside", "--zone", "second", *turned)
    r = run_parts.check(tunnel)
    assert r["ok"], r["faults"]
    close(r["volume"], 9 * 4.8 * 4.8 - 2 * solid, 1e-6)
    zones = (tunnel / "constant/polyMesh/cellZones").read_text()
    assert "first" in zones and "second" in zones
    assert set(read(tunnel)[4]) == set(box((0, 0, 0), (1, 1, 1))[0]) | {"ball"}
    # The layers are the body's own
    now = [h[:5] for h in stacks(tunnel, "ball")]
    assert len(now) == 2 * len(heights)
    close(np.sort(np.array(now)[:, 0])[::2], np.sort(np.array(heights)[:, 0]), 0.02)
    words = ("stokesmesh", "insert", str(tunnel), "--mesh", str(body), "--outer", "outside", "--by", "0,1.3,0")
    done = subprocess.run(words, capture_output=True, text=True)
    assert done.returncode != 0 and "no room beside high_y" in done.stderr, done.stderr


def propeller(path):
    """The propeller in its box as an STL, every triangle the way round it has in the repository's own file."""
    words = (Path(__file__).parent.parent / "PropellerCleanDomain_singleFarfield.fms").read_text().split("\n(\n")
    points = np.array(words[2].split("\n)")[0].replace("(", " ").replace(")", " ").split(), float).reshape(-1, 3)
    rows = np.array(words[3].split("\n)")[0].replace("(", " ").replace(")", " ").split(), int).reshape(-1, 4)
    with open(path, "w") as f:
        for s, name in enumerate(("propeller", "farfield")):
            f.write(f"solid {name}\n")
            for t in points[rows[rows[:, 3] == s, :3]]:
                corners = "".join("vertex %.9g %.9g %.9g\n" % tuple(p) for p in t)
                f.write(f"facet normal 0 0 0\nouter loop\n{corners}endloop\nendfacet\n")
            f.write(f"endsolid {name}\n")


@feature
def filled_round_a_propeller(b):
    """Thin blades with sharp edges, narrow CAD triangles that face the wrong way, and a box far away."""
    case = b.work / "fill_propeller"
    shutil.rmtree(case, ignore_errors=True)
    run_parts.prepare(case)
    propeller(b.parts / "propeller.stl")
    size = ("--length", 0.25, "--on", "propeller", 0.012)
    # The file has an edge of 0.3 mm where each blade meets the hub, too short for any mesh there to be good
    run_tool("surface-pinch", b.parts / "propeller.stl", "-o", b.parts / "propeller_even.stl", "--size", 0.0006)
    run_tool("surface-remesh", b.parts / "propeller_even.stl", *size, "-o", case / "s.stl")
    layers = ("--walls", "propeller", "--layers", 5, "--first", 0.0005, "--ratio", 1.2)
    said = run_tool("fill", case, "--surface", case / "s.stl", "--with", "hexcore", *layers)
    assert "turned round" in said, said
    r = run_parts.check(case)
    assert r["ok"], r["faults"]
    # The box less the metal. With the inside of the metal filled as well it was 40.338
    close(r["volume"], 40.3023, 1e-4)
    h = [len(x) for x in stacks(case, "propeller")]
    assert np.mean(np.array(h) >= 5) > 0.95, np.bincount(h)


@feature
def filled_with_hexahedra(b):
    """Squares on the walls carry hexahedra; where a corner would bend one there are prisms."""
    for part, length, fewest in (("pipe", 0.08, 0.3), ("elbow", 0.05, 0.3), ("drilled", 0.2, 0.4)):
        case = b.work / f"fill_hexahedra_{part}"
        shutil.rmtree(case, ignore_errors=True)
        run_parts.prepare(case)
        said = run_tool("surface-remesh", b.parts / f"{part}.stl", "--length", length, "--quads", "-o", case / "s.stl")
        paired = float(re.search(r"quads \(([\d.]+) %\)", said)[1])
        assert paired > 95, said
        walls = ",".join(n for n in run_parts.solids(b.parts / f"{part}.stl") if n not in ("inlet", "outlet"))
        words = ("--walls", walls, "--layers", 6, "--first", length / 6, "--ratio", 1.3)
        run_tool("fill", case, "--surface", case / "s.stl", "--with", "hexahedra", *words)
        r = run_parts.check(case)
        assert r["ok"], f"{part}: checkMesh says {r['faults']}"
        log = subprocess.run(["checkMesh"], cwd=case, capture_output=True, text=True).stdout
        share = int(re.search(r"hexahedra: +(\d+)", log)[1]) / r["cells"]
        print(f"  {part}: {paired:.0f} % of the triangles in squares, {100 * share:.0f} % of the cells hexahedra")
        assert share > fewest, share
        close(r["volume"], b.facts[part]["volume"], 0.006)


@feature
def bodies_filled_together(b):
    """Several bodies from one surface mesh: the walls they share have the same faces on both sides, also where layers
    grow on one side only, run out half-way across a wall, or stand beside it."""
    kinds = {
        "core,hole": (0.17, {"core": "core", "hole": "drilled"}, ("core_to_hole", "low_y,high_x,high_y,low_x")),
        "air,chip,heater": (0.1, {}, ("air_to_chip,air_to_heater", "ymin,zmin")),
    }
    for regions, (size, files, walls) in kinds.items():
        names = regions.split(",")
        exact = [b.facts[files.get(name, name)]["volume"] for name in names]
        for way in ("tetrahedra", "hexcore", "polyhedra", "poly-hexcore"):
            for where in ("", *walls):
                case = b.work / f"fill_{names[0]}_{way}_{'plain' if not where else where.split(',')[0]}"
                shutil.rmtree(case, ignore_errors=True)
                run_parts.prepare(case)
                (case / "constant/geometry").mkdir(parents=True, exist_ok=True)
                for name in names:
                    shutil.copy(b.parts / f"{files.get(name, name)}.stl", case / f"constant/geometry/body_{name}.stl")
                words = ["--walls", where, "--layers", 3, "--first", size / 10] if where else []
                said = run_tool("fill-bodies", case, "--regions", regions, "--length", size, "--with", way, *words)
                assert said.count(" match\n") == len(names) - 1 and "do not match" not in said, said
                r = run_parts.check(case)
                assert r["ok"], f"{case.name}: checkMesh says {r['faults']}"
                close(r["volume"], sum(exact), 1e-6)
                for name, volume in zip(names, exact):
                    log = subprocess.run(["checkMesh", "-region", name], cwd=case, capture_output=True, text=True).stdout
                    assert "Mesh OK" in log, (case.name, name)
                    close(float(re.search(r"Total volume = ([\d.e+-]+)\.", log)[1]), volume, 1e-5)


@feature
def dirty_surface_cleaned_and_filled(b):
    """An elbow torn: every triangle by itself and a little off, some missing, and specks beside it. What is wrong is
    told with its size, and after cleaning by those sizes it is meshed like the whole one."""
    whole = filled(b, "clean_elbow", "elbow", 0.08, "--with", "polyhedra")
    text = (whole["case"] / "s.stl").read_text()
    solids = re.findall(r"solid (\S+)\n(.*?)endsolid", text, re.S)
    points = {name: np.array(re.findall(r"vertex (\S+) (\S+) (\S+)", body), float).reshape(-1, 3, 3) for name, body in solids}
    rng = np.random.default_rng(1)
    wall = max((n for n in points if n not in ("inlet", "outlet")), key=lambda n: len(points[n]))
    gone = np.zeros(len(points[wall]), bool)
    gone[rng.choice(len(gone), 5, replace=False)] = True
    points[wall] = points[wall][~gone]
    speck = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float) * 0.01
    away = np.concatenate(list(points.values())).max((0, 1)) + 0.3
    specks = [speck[list(f)] + away + [0.05 * i, 0, 0] for i in range(4) for f in ((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2))]
    points[wall] = np.concatenate([points[wall], specks])
    dirty = b.work / "dirty.stl"
    with dirty.open("w") as out:
        for name, triangles in points.items():
            out.write(f"solid {name}\n")
            for t in triangles + rng.uniform(-1e-5, 1e-5, triangles.shape):
                corners = "".join(f"   vertex {x:.9e} {y:.9e} {z:.9e}\n" for x, y, z in t)
                out.write(f" facet normal 0 0 0\n  outer loop\n{corners}  endloop\n endfacet\n")
            out.write(f"endsolid {name}\n")
    run_tool("surface-clean", dirty, "--merge", 1e-4, "-o", b.work / "merged.stl")
    found = {k["kind"]: k for k in json.loads(run_tool("surface-details", b.work / "merged.stl", "--size", 0.02))["details"]}
    assert 1 <= found["open_holes"]["count"] <= 5 and found["loose_pieces"]["count"] == 4, found
    assert all(len(d["at"]) == 3 for d in found["open_holes"]["list"])
    words = ("--merge", 1e-4, "--holes", 1.01 * found["open_holes"]["largest"], "--pieces", 1.01 * found["loose_pieces"]["largest"])
    run_tool("surface-clean", dirty, *words, "-o", b.work / "cleaned.stl")
    check = json.loads(run_tool("surface-check", b.work / "cleaned.stl"))
    assert check["closed"] and check["pieces"] == 1 and check["doubled"] == check["crossings"] == 0, check
    case = b.work / "dirty_filled"
    run_parts.prepare(case)
    run_tool("fill", case, "--surface", b.work / "cleaned.stl", "--with", "polyhedra")
    r = run_parts.check(case)
    assert r["ok"], r["faults"]
    close(r["volume"], whole["volume"], 2e-3)


@feature
def cells_mended_by_place(b):
    """A cell and a short edge taken out where they are, a point moved, and a move too far refused."""
    source = filled(b, "to_mend", "elbow", 0.08, "--with", "tetrahedra")["case"]
    count = lambda case: max(int(x) for x in read(case)[2]) + 1  # noqa: E731
    before, volume = count(source), run_parts.check(source)["volume"]
    points = np.array(read(source)[0])
    inside = points[np.linalg.norm(points - points.mean(axis=0), axis=1).argmin()]
    at = ",".join(f"{x:.9g}" for x in inside)
    for name, words in (("one_fewer", ["merge-cells"]), ("shorter", ["merge-points"]), ("nudged", ["move-point", "--by", "0.002,0,0"])):
        case, _, now = tool(b, name, source, words[0], "--near", at, *words[1:])
        close(now, volume, 1e-6)
        fewer = before - count(case)
        assert {"one_fewer": fewer == 1, "shorter": fewer >= 3, "nudged": fewer == 0}[name], (name, fewer)
    for name, words in (("far", ["move-point", "--near", at, "--by", "5,0,0"]), ("missed", ["split-patch", "--patch", "inlet", "--box", "8,8,8", "9,9,9", "--name", "x"])):
        case = b.work / name
        done = subprocess.run(["stokesmesh", words[0], source, *words[1:], "-o", case], capture_output=True, text=True)
        assert done.returncode != 0 and "nothing is changed" in done.stderr, (name, done.stderr)
        assert not (case / "constant" / "polyMesh").exists()


@feature
def steered_by_what_it_says(b):
    """From a mesh that fails to one that passes, reading nothing but the program's own JSON."""
    known = {c["name"]: {o["name"] for o in c.get("options", [])} for c in json.loads(run_tool("commands", "--json"))["commands"]}
    assert {"--layers", "--growth", "--rows"} <= known["fill"] and "morph" in known
    failed = 0
    # The last is hard: a twisted blade with a narrow gap over it, in layers
    layers = ("--layers", 4, "--first", 0.1 / 12)
    for part, length, more in (("elbow", 0.055, ()), ("orifice", 0.1, ()), ("drilled", 0.25, ()), ("flange", 0.12, ()), ("passage", 0.1, layers)):
        walls = ",".join(n for n in run_parts.solids(b.parts / f"{part}.stl") if n not in ("inlet", "outlet", "side_a", "side_b"))
        words = ("--with", "poly-hexcore", "--walls", walls, "--as-made", *more)
        case = filled(b, f"steer_{part}", part, length, *words, ok=False)["case"]
        said = json.loads(run_tool("advise", case, "--json"))
        failed += not said["sound"]
        for problem in said["problems"]:
            assert problem["count"] > 0 and len(problem["at"]) == 3 and problem["near"] and problem["try"]
        for _ in range(3):
            if said["sound"]:
                break
            command = next(t for p in said["problems"] if p["fails_check"] for t in p["try"] if t.startswith("improve"))
            run_tool(command.split()[0], case)
            said = json.loads(run_tool("advise", case, "--json"))
        print(f"  {part}: {said['cells']} cells, sound {said['sound']}, {len(said['problems'])} left to better")
        assert said["sound"] and run_parts.check(case)["ok"], (part, said["problems"][:1])
    assert failed, "none of them had anything to mend"


@feature
def layers_are_measured(b):
    """What `layers-seen` reads off the mesh is what was asked for, on the walls that were to have them and no others."""
    walls = ",".join(n for n in run_parts.solids(b.parts / "elbow.stl") if n not in ("inlet", "outlet"))
    bare = filled(b, "seen_bare", "elbow", 0.08, "--with", "polyhedra")["case"]
    case = filled(b, "seen", "elbow", 0.08, "--with", "polyhedra", "--walls", walls, "--layers", "5", "--first", "0.004")["case"]
    for one in (bare, case):
        for name in walls.split(","):
            run_tool("patch-type", one, name, "wall")
    for w in json.loads(run_tool("layers-seen", bare, "--json")):
        assert w["covered"] < 0.05, w
    seen = json.loads(run_tool("layers-seen", case, "--json"))
    assert {w["wall"] for w in seen} == set(walls.split(","))
    for w in seen:
        print(f"  {w['wall']}: {w['layers']} layers on {100 * w['covered']:.1f} %, the first {w['first']:.2e}")
        assert w["layers"] == 5 and w["covered"] > 0.95 and abs(w["first"] / 0.004 - 1) < 0.1, w
    said = run_tool("advise", case, "--json")
    assert json.loads(said)["walls"] == seen and max(map(len, said.splitlines())) < 1000


@feature
def the_settings_page_is_right(b):
    """Every name in the tables of docs/MESHDICT.md is read by the source, and its example meshes a pipe."""
    top = Path(__file__).parents[1]
    page = (top / "docs" / "MESHDICT.md").read_text(encoding="utf-8")
    source = "".join(p.read_text(encoding="utf-8", errors="replace") for p in (top / "meshLibrary").rglob("*.[CH]"))
    rows = [r.split("|")[1] for r in page[: page.index("## Stopping half way")].splitlines() if r.startswith("| `")]
    names = [n for r in rows for n in re.findall(r"`(\w+)`", r)]
    unread = [n for n in names if f'"{n}"' not in source]
    assert len(names) > 40 and not unread, unread
    example = "".join(page.split("```")[3].splitlines(True)[2:]).replace("blade.*", "wall")  # without the surface
    for old, new in (("0.02;", "0.1;"), ("0.01;", "0.05;"), ("0.002;", "0.05;"), ("0.005;", "0.05;"), ("1e-5", "2e-3")):
        example = example.replace(old, new)
    r = b.mesh("settings_page", "cartesianMesh", "pipe", example)
    assert r["ok"], r["faults"]
    kinds = (b.work / "settings_page" / "constant/polyMesh/boundary").read_text()
    assert re.search(r"blades\s*\{\s*type\s+wall;", kinds), kinds[-900:]


@feature
def filling_says_what_is_wrong(b):
    """A surface with a triangle missing is refused before anything is filled."""
    source = (b.parts / "ell.stl").read_text()
    start, end = source.index("facet"), source.index("endfacet") + len("endfacet")
    (b.parts / "open.stl").write_text(source[:start] + source[end:])
    case = b.work / "fill_open"
    run_parts.prepare(case)
    words = ["stokesmesh", "fill", str(case), "--surface", str(b.parts / "open.stl")]
    r = subprocess.run(words, capture_output=True, text=True)
    assert r.returncode and "not closed" in r.stderr, r.stderr


@feature
def thin_solids_stay(b):
    """A plate and a sharp blade thinner than the cells keep their walls, up to the edges."""
    for part, mesher, size in (("plate", "tetMesh", 0.08), ("blade", "tetMesh", 0.08), ("plate", "pMesh", 0.1)):
        part += "_in_box"
        r = b.mesh(f"{part}_{mesher}", mesher, part, f"maxCellSize {size};", True)
        points, faces, _, _, patches = read(r["case"])
        wall = [points[faces[i]] for i in patches["thin"]]
        assert wall, f"{part}: {mesher} lost it"
        area = sum(np.linalg.norm(np.cross(p - p[0], np.roll(p, -1, 0) - p[0]).sum(0)) / 2 for p in wall)
        close(area, b.facts[part]["area"], 0.06)
        wall = np.concatenate(wall)
        off = max(np.linalg.norm(wall - c, axis=1).min() for c in b.facts[part]["corners"])
        assert off < size, f"{part}: {mesher} stays {off / size:.2f} cells from a corner"


@feature
def layers_stay_upright_at_rims(b):
    """Points that go back to a sharp rim take their layers along, or the thin cells there turn over."""
    entries = "nLayers 8; thicknessRatio 1.2; maxFirstLayerThickness 0.004;"
    body = 'maxCellSize 0.1; boundaryLayers { patchBoundaryLayers { "thin.*" { %s } } }' % entries
    b.mesh("block_layers", "tetMesh", "block_in_box", body, True)


@feature
def smoothed_mesh_returns_to_corners(b):
    """The last smoothing of pMesh pulls points off the corners, by 0.4 cells here. One thread, so that it repeats."""
    r = run_parts.run("ell_poly", b.parts, b.work, b.facts, 1, 600)
    assert r["ok"] and r["corner_gap_cells"] < 0.2, r["corner_gap_cells"]


def main():
    bench = Bench(sys.argv[1], sys.argv[2])
    failed = 0
    for name in sys.argv[3:] or TESTS:
        start = time.perf_counter()
        try:
            TESTS[name](bench)
            word = "ok"
        except AssertionError as error:
            failed += 1
            word = f"FAILED: {error}"
        print(f"{name:32} {time.perf_counter() - start:6.1f} s  {word}", flush=True)
    raise SystemExit(1 if failed else 0)


if __name__ == "__main__":
    main()
