#!/usr/bin/env python3
"""One small case per feature, each checked against a number worked out by hand.

    python3 run_features.py <parts folder> <work folder> [names ...]
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import run_parts
from stacks import patch_width, read, stacks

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


@feature
def layers_exit_at_narrow_corners(b):
    entries = "nLayers 4; thicknessRatio 1.2; firstLayerThickness 0.004; layerExitAngle 50; maxLayerStep 1;"
    found, _ = b.heights("exit", "cartesianMesh", "wedge", 0.06, ".*", entries, 3)
    assert any(len(h) < 3 for h in found) and sum(len(h) >= 4 for h in found) > len(found) / 2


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
