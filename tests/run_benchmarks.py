#!/usr/bin/env python3
"""The shapes that cfMesh and snappyHexMesh are shown with, meshed by StokesMesh: is every mesh sound, and what did it cost?

    python3 tests/run_benchmarks.py work --list
    python3 tests/run_benchmarks.py work motorBike elbow --ways hexcore poly-hexcore
    python3 tests/run_benchmarks.py work --against docs/benchmarks          # everything, and fail where it got worse
    python3 tests/run_benchmarks.py work motorBike --save docs/benchmarks   # and docs/BENCHMARKS.md, the table of all

The shapes come from `tutorials/` here and from OpenFOAM's own tutorials ($FOAM_TUTORIALS, or --openfoam <folder>); none is
copied into this repository. Every way of meshing a shape is asked for the same lengths and the same layers. `tutorial` is
the case's own mesher with its own settings, so it is another mesh with other cells: a landmark and not a race.

Needs OpenFOAM's environment, Python 3.10 and numpy; Windows or Linux.
"""

import argparse
import gzip
import json
import os
import platform
import re
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from make_parts import box, write
from run_parts import HEAD
from scale import memory, run

HERE = Path(__file__).resolve().parent.parent / "tutorials"
FILLS = ("hexcore", "poly-hexcore")


def read(path):
    """The triangles of an STL or OBJ file, by the name of their solid or group."""
    path = path if path.exists() else path.with_name(path.name + ".gz")
    points, solids, name, corners = [], {}, path.name.split(".")[0], []
    with gzip.open(path, "rt", errors="replace") if path.suffix == ".gz" else open(path, errors="replace") as lines:
        for line in lines:
            w = line.split()
            if not w:
                continue
            if w[0] in ("solid", "g", "o"):
                name = re.sub(r"\W+", "_", w[1]) if len(w) > 1 else name
            elif w[0] == "vertex":
                corners.append([float(x) for x in w[1:4]])
                if len(corners) == 3:
                    solids.setdefault(name, []).append(corners)
                    corners = []
            elif w[0] == "v":
                points.append([float(x) for x in w[1:4]])
            elif w[0] == "f":
                at = [int(x.split("/")[0]) for x in w[1:]]
                at = [points[i - 1 if i > 0 else i] for i in at]
                solids.setdefault(name, []).extend([at[0], at[k], at[k + 1]] for k in range(1, len(at) - 1))
    return {k: np.array(v) for k, v in solids.items()}


def one(solids, name):
    return {name: np.concatenate(list(solids.values()))}


def turned(solids):
    """The other side of every triangle: a body that the flow goes round."""
    return {k: v[:, ::-1] for k, v in solids.items()}


def room(low, high, **names):
    """The box round a flow. Its sides are x0 x1 y0 y1 z0 z1 unless named."""
    sides = {}
    for t in (np.array(t) for face in box(low, high)[0].values() for t in face):
        axis = int(np.argmin(np.ptp(t, axis=0)))
        side = "xyz"[axis] + ("0" if abs(t[0, axis] - low[axis]) < abs(t[0, axis] - high[axis]) else "1")
        sides.setdefault(names.get(side, side), []).append(t)
    return {k: np.array(v) for k, v in sides.items()}


@dataclass
class Case:
    source: str  # the tutorial's folder
    surface: object  # from a function that reads the tutorial's files to the named triangles
    length: float  # triangles, and so cells, where nothing finer is asked
    on: dict = field(default_factory=dict)  # finer solids
    walls: str = ""  # layers grow here
    layers: tuple = (5, 0.15, 1.2)  # how many, the first one's height as a share of the length there, ratio
    clean: tuple = ()  # words for surface-clean
    wrap: tuple = ()  # words for surface-wrap: for shapes that leak or run through each other
    shortest: float = 0.0  # no edge below this, however the surface bends
    pinch: float = 0.0  # steps and slivers up to this are closed
    largest: float = 0.0
    tutorial: tuple = ()  # the programs its Allrun has
    note: str = ""


CFMESH = "cartesianMesh/"
CASES = {
    "asmo": Case(CFMESH + "asmoOctree", lambda f: read(f("geom.stl")), 0.08,
                 {"defaultFaces0006": 0.01, "defaultFaces0008": 0.01, "defaultFaces0007": 0.005, "defaultFaces0009": 0.005,
                  "defaultFaces0004": 0.04}, "defaultFaces0006,defaultFaces0007,defaultFaces0008,defaultFaces0009,defaultFaces0004",
                 tutorial=("cartesianMesh",), note="half a simplified car in a wind tunnel"),
    "bunny": Case(CFMESH + "bunnyOctree", lambda f: read(f("bunnyWrapped.stl")), 25, {}, "VOLUME_SURFACE",
                  tutorial=("cartesianMesh",), note="the Stanford bunny, filled"),
    "elbow": Case(CFMESH + "elbow_90degree", lambda f: read(f("elbow_90degree.stl")), 1.0, {"ringArea_S78": 0.3},
                  "bendOuter_S75,bendOuter_S76,bendInner_S77,ringArea_S78,fixedWalls_S79,fixedWalls_S80,fixedWalls_S81",
                  tutorial=("cartesianMesh",), note="a pipe elbow with a narrow ring"),
    "intakePort": Case(CFMESH + "intakePortOctree", lambda f: read(f("geom2.stl")), 2.5,
                       {f"patch00{i}": 1.0 for i in range(1, 9)}, ",".join(["patch000"] + [f"patch00{i}" for i in range(3, 9)]),
                       tutorial=("cartesianMesh",), note="an engine's intake port with two valves"),
    "singleOrifice": Case(CFMESH + "singleOrifice", lambda f: read(f("singleOrifice.stl")), 1.0,
                          {f"orificeRegion_S1{i}": 0.3 for i in (3, 4, 5)},
                          ",".join([f"orificeRegion_S1{i}" for i in (3, 4, 5)] + [f"fixedWalls_S1{i}" for i in (6, 7, 8, 9)]),
                          tutorial=("cartesianMesh",), note="a pipe with one orifice"),
    "multipleOrifices": Case(CFMESH + "multipleOrifices", lambda f: read(f("multipleOrifices.stl")), 1.2,
                             {f"orifice0{1 + (i - 44) // 3}_S{i}": (0.1, 0.15, 0.25, 0.15, 0.25, 0.25)[(i - 44) // 3]
                              for i in range(44, 62)} | {f"tubes_S{i}": 0.5 for i in range(62, 74)},
                             ",".join([f"orifice0{1 + (i - 44) // 3}_S{i}" for i in range(44, 62)]
                                      + [f"tubes_S{i}" for i in range(62, 74)] + [f"fixedWalls_S{i}" for i in range(74, 82)]),
                             tutorial=("cartesianMesh",), note="six tubes, each with an orifice of its own"),
    "saw": Case(CFMESH + "sawOctree", lambda f: read(f("sav1.stl")), 0.4, {}, "patch,patch000,patch003,patch006",
                tutorial=("cartesianMesh",), note="half a cyclone's scroll with its outlet pipe"),
    "sBend": Case(CFMESH + "sBendOctree", lambda f: read(f("sBend.fms")), 0.05, {}, "walls",
                  tutorial=("cartesianMesh", "improveSymmetryPlanes"), note="a curved pipe on a symmetry plane"),
    "ship5415": Case(CFMESH + "ship5415Octree",
                     lambda f: turned(read(f("5415Joined1.stl"))) | room((-3309, -900, -497), (14690, 900, 1003)), 150, {"HULL": 30}, "HULL",
                     wrap=("--size", 150, "--on", "HULL", 15, "--inside", "-2000,0,0"),
                     tutorial=("surfaceFeatureEdges 5415Joined2.stl 5415Joined3.ftr", "cartesianMesh"),
                     note="the DTMB 5415 warship; its surface has open edges and crossings"),
    "cutCube": Case("tetMesh/cutCubeOctree", lambda f: read(f("geom1.stl")), 0.1, {"patch0000": 0.05, "patch0007": 0.05},
                    ",".join(f"patch000{i}" for i in range(9)), tutorial=("tetMesh",), note="a cube with a corner cut out"),
    "socket": Case("tetMesh/socketOctree", lambda f: read(f("socket.fms")), 4.5, {}, "", tutorial=("tetMesh",), note="a socket"),
    "flange": Case("mesh/snappyHexMesh/flange", lambda f: read(f("flange.stl")), 0.0006, {}, "", tutorial=("snappyHexMesh",),
                   note="a flange with a bolt circle"),
    "motorBike": Case("incompressibleFluid/motorBike/motorBike",
                      lambda f: turned(one(read(f("motorBike.obj")), "motorBike")) | room((-5, -4, 0), (15, 4, 8), z0="ground"), 0.6,
                      {"motorBike": 0.02, "ground": 0.3}, "motorBike", wrap=("--size", 0.6, "--on", "motorBike", 0.01, "--inside", "3,3,0.43"), shortest=0.01, pinch=0.003, layers=(3, 0.1, 1.2),
                      tutorial=("snappyHexMesh",), note="motorbike and rider: open, overlapping parts"),
    "drivaer": Case("incompressibleFluid/drivaerFastback",
                    lambda f: turned(one(read(f("body.obj")), "body") | read(f("frontWheels.obj")) | read(f("rearWheels.obj")))
                    | room((-6, -4, 0), (12, 4, 5), z0="ground"), 0.5, {"body": 0.04, "frontWheels": 0.03, "rearWheels": 0.03, "ground": 0.3},
                    "body,frontWheels,rearWheels", wrap=("--size", 0.5, "--on", "body", 0.015, "--on", "frontWheels", 0.015, "--on", "rearWheels", 0.015,
                                                           "--inside", "0,0,3"), shortest=0.01, pinch=0.004, tutorial=("snappyHexMesh",),
                    note="the DrivAer fastback car on its wheels"),
    "DTCHull": Case("incompressibleVoF/DTCHull",
                    lambda f: turned(one(read(f("DTC-scaled.stl")), "hull")) | room((-6, -4, -3), (12, 4, 2)), 0.4, {"hull": 0.03}, "hull",
                    wrap=("--size", 0.4, "--on", "hull", 0.012, "--inside", "-3,0,0"), tutorial=("snappyHexMesh",), note="the Duisburg container ship"),
    "propeller": Case("incompressibleFluid/propeller",
                      lambda f: turned(read(f("propeller.obj"))) | read(f("propeller-outerCylinder.obj")), 0.04,
                      {"propellerTip": 0.003, "propellerStem": 0.005}, "propellerTip,propellerStem",
                      wrap=("--size", 0.02, "--on", "propellerTip", 0.0015, "--on", "propellerStem", 0.0015, "--inside", "0.2,-0.4,0"),
                      pinch=2.5e-4, tutorial=("snappyHexMesh",),
                      note="a ship's propeller in a cylinder; the shaft leaves through its end"),
    "cyclone": Case("incompressibleDenseParticleFluid/cyclone", lambda f: one(read(f("cyclone.stl")), "walls"), 0.03, {}, "walls",
                    clean=("--holes", 0.31), tutorial=("snappyHexMesh",),
                    note="a dust cyclone, open at its inlet and outlets"),
    "mixerVessel": Case("incompressibleVoF/mixerVessel",
                        lambda f: {k: t for n in ("vessel", "oilInlet", "outlet", "shaftRotating", "shaft", "sparger", "stirrer", "baffles")
                                   for k, t in read(f(f"mixerVessel-{n}.stl")).items()}, 0.02,
                        {"stirrer": 0.006, "sparger": 0.006, "baffles": 0.006},
                        "vessel,stirrer,shaft,shaftRotating", 
                        wrap=("--size", 0.004, "--on", "stirrer", 0.002, "--on", "baffles", 0.002, "--sheet", "stirrer", 0.005,
                              "--sheet", "baffles", 0.005, "--inside", "0.15,0.1,0.5"), shortest=0.002, pinch=0.0005, tutorial=("snappyHexMesh",),
                        note="a stirred vessel: shaft, turbines, sparger and thin baffles run through each other"),
    "buildings": Case("incompressibleFluid/windAroundBuildings",
                      lambda f: turned(one(read(f("buildings.obj")), "buildings")) | room((-20, -20, 0), (330, 230, 140), z0="ground"), 20,
                      {"buildings": 3, "ground": 8}, "buildings,ground", wrap=("--size", 20, "--on", "buildings", 1.5, "--inside", "1,1,100"),
                      tutorial=("snappyHexMesh",), note="a block of buildings, standing on the ground"),
    "terrain": Case("incompressibleFluid/turbineSiting",
                    lambda f: read(f("terrain.stl")) | room((581321, 4785370, 930), (582290, 4786240, 1500)), 60, {"patch0": 15}, "patch0",
                    wrap=("--size", 60, "--on", "patch0", 8, "--inside", "581770,4785800,1300"), tutorial=("snappyHexMesh",),
                    note="hills at map coordinates of millions of metres"),
}


class Bench:
    def __init__(self, work, openfoam, limit):
        self.work, self.openfoam, self.limit = work, openfoam, limit

    def file(self, case):
        """Where a tutorial's file is: in its own folder, or among OpenFOAM's shared shapes."""
        roots = [HERE / case.source]
        if self.openfoam:
            roots += [self.openfoam / case.source / "constant/geometry", self.openfoam / "resources/geometry"]

        def find(name):
            for path in (r / n for r in roots for n in (name, name + ".gz")):
                if path.exists():
                    return path
            sys.exit(f"{name} of {case.source} is not in {', '.join(map(str, roots))}: name OpenFOAM's tutorials with --openfoam")

        return find

    def step(self, folder, log, *words):
        code, seconds, held = run(words, folder, log, os.cpu_count(), self.limit)
        return {"exit": code, "seconds": round(seconds, 1), "memory_GB": round(held / 1e9, 2)}

    def folder(self, path, words=""):
        shutil.rmtree(path, ignore_errors=True)
        (path / "system").mkdir(parents=True)
        (path / "constant").mkdir()
        (path / "system/controlDict").write_text(
            HEAD % "controlDict" + "application x; startFrom latestTime; startTime 0; stopAt endTime; endTime 1; deltaT 1; writeControl "
            "timeStep; writeInterval 1; writeFormat binary; writePrecision 12; timeFormat general; runTimeModifiable no;\n")
        (path / "system/fvSchemes").write_text(HEAD % "fvSchemes" + "ddtSchemes{} gradSchemes{} divSchemes{} laplacianSchemes{} "
                                               "interpolationSchemes{} snGradSchemes{}\n")
        (path / "system/fvSolution").write_text(HEAD % "fvSolution")
        return path

    def surface(self, name, case):
        """The part as it comes, then closed if it has to be, then in even triangles; a report of each."""
        home = self.work / name
        home.mkdir(parents=True, exist_ok=True)
        now = {"raw": "raw.stl"}
        if case.surface is not None and case.source.endswith(("sBendOctree", "socketOctree")):
            fms = next((HERE / case.source).glob("*.fms"))
            shutil.copy(fms, home / "raw.fms")
            self.step(home, "log.fms", "FMSToSurface", "raw.fms", "raw.stl")
        else:
            write(home / "raw.stl", case.surface(self.file(case)))
        out = {"raw": self.look(home, "raw.stl")}
        last = now["raw"]
        for verb, words in (("clean", case.clean), ("wrap", case.wrap)):
            if words:
                out[verb] = self.step(home, f"log.{verb}", "stokesmesh", f"surface-{verb}", last, "-o", f"{verb}.stl", *words)
                last = f"{verb}.stl"
                if out[verb]["exit"] == 0:
                    out[verb] |= self.look(home, last)
        words = [w for solid, length in case.on.items() for w in ("--on", solid, length)]
        words += ["--shortest", case.shortest] if case.shortest else []
        out["even"] = self.step(home, "log.even", "stokesmesh", "surface-remesh", last, "-o", "even.stl", "--length", case.length, *words)
        if out["even"]["exit"] == 0 and case.pinch:
            done = self.step(home, "log.pinch", "stokesmesh", "surface-pinch", "even.stl", "-o", "even.stl", "--size", case.pinch)
            out["even"] |= {"exit": done["exit"], "seconds": round(out["even"]["seconds"] + done["seconds"], 1)}
        if out["even"]["exit"] == 0:
            out["even"] |= self.look(home, "even.stl")
        return out

    def look(self, home, stl):
        self.step(home, "log.look", "stokesmesh", "surface-check", stl, "--json", "look.json")
        try:
            seen = json.loads((home / "look.json").read_text())
        except (OSError, ValueError):
            return {"unreadable": True}
        return {k: seen.get(k) for k in ("triangles", "pieces", "closed", "volume", "open_edges", "crowded_edges", "turned_edges", "crossings")}

    def heights(self, case):
        """Layers on each wall, their first one a share of the length there."""
        n, share, ratio = case.layers
        return {w: (n, share * case.on.get(w, case.length), ratio) for w in case.walls.split(",") if w}

    def fill(self, name, case, way):
        at = self.folder(self.work / name / way)
        words = ["stokesmesh", "fill", ".", "--surface", "../even.stl", "--with", way]
        for wall, (n, first, ratio) in self.heights(case).items():
            words += ["--layers-on", wall, n, f"{first:.6g}", ratio]
        if case.largest:
            words += ["--largest", case.largest]
        return at, self.step(at, "log.mesh", *words)

    def cartesianMesh(self, name, case, way):
        at = self.folder(self.work / name / way)
        last = "wrap.stl" if case.wrap else "clean.stl" if case.clean else "raw.stl"
        shutil.copy(self.work / name / last, at / "part.stl")
        self.step(at, "log.edges", "surfaceFeatureEdges", "part.stl", "part.fms", "-angle", 30)
        finer = "".join(f"{s} {{ cellSize {length}; }} " for s, length in case.on.items())
        layers = "".join(f"{w} {{ nLayers {n}; thicknessRatio {r}; firstLayerThickness {h:.6g}; }} "
                         for w, (n, h, r) in self.heights(case).items())
        (at / "system/meshDict").write_text(
            HEAD % "meshDict" + f'surfaceFile "part.fms";\nmaxCellSize {case.largest or 4 * case.length};\nboundaryCellSize {case.length};\n'
            f"localRefinement {{ {finer} }}\nboundaryLayers {{ patchBoundaryLayers {{ {layers} }} }}\n")
        done = self.step(at, "log.mesh", "cartesianMesh")
        if done["exit"] == 0:
            for wall in filter(None, case.walls.split(",")):
                self.step(at, "log.type", "stokesmesh", "patch-type", ".", wall, "wall")
            done = self.improved(at, done)
        return at, done

    def improved(self, at, done):
        """Where the grid mesher left faces that fail the check, what its log and the guides say to do."""
        for extra in ([], ["--join"]):
            self.step(at, "log.check", "stokesmesh", "check", ".")
            if "Mesh OK" in (at / "log.check").read_text(errors="replace"):
                break
            more = self.step(at, "log.improve", "stokesmesh", "improve", ".", *extra)
            took = round(done.get("improved_in", 0) + more["seconds"], 1)
            done |= {"improved_in": took, "seconds": round(done["seconds"] + more["seconds"], 1)}
        return done

    def tutorial(self, name, case, way):
        """The case as it is shipped. OpenFOAM's are run by its own Allrun steps, on one core."""
        at = self.work / name / way
        shutil.rmtree(at, ignore_errors=True)
        if case.tutorial != ("snappyHexMesh",):
            shutil.copytree(HERE / case.source, at)
            took = 0.0
            for k, words in enumerate(case.tutorial):
                done = self.step(at, f"log.{k}" if k + 1 < len(case.tutorial) else "log.mesh", *words.split())
                took += done["seconds"]
                if done["exit"] != 0:
                    break
            done["seconds"] = round(took, 1)
            return at, self.improved(at, done) if done["exit"] == 0 else done
        shutil.copytree(self.openfoam / case.source, at)
        # As its Allrun does; the smallest of the car's sizes
        for path in at.glob("system/*.orig"):
            shutil.copy(path, path.with_suffix(""))
        shapes = at / "constant/geometry"
        shapes.mkdir(parents=True, exist_ok=True)
        for path in (self.openfoam / "resources/geometry").iterdir():
            if path.name.split(".")[0] in (at / "system/snappyHexMeshDict").read_text():
                shutil.copy(path, shapes)
        total = 0.0
        for words in ("surfaceFeatures", "blockMesh", "refineMesh", "snappyHexMesh -overwrite"):
            if words in ("surfaceFeatures", "refineMesh") and not (at / f"system/{words}Dict").exists():
                continue
            done = self.step(at, "log.mesh" if "snappy" in words else f"log.{words}", *words.split())
            total += done["seconds"]
        return at, done | {"seconds": round(total, 1)}

    def judge(self, at, walls):
        """What the finished mesh is like: our check, and the layers that came out on the walls."""
        self.step(at, "log.check", "stokesmesh", "check", ".")
        log = (at / "log.check").read_text(errors="replace")
        get = lambda pattern: (re.search(pattern, log) or [None, None])[1]  # noqa: E731
        out = {
            "cells": int(get(r"\n\s+cells:\s+(\d+)") or 0),
            "check": "OK" if "Mesh OK" in log else re.findall(r"\*\*\*\s*(.*)", log) or log[-300:],
            "non_orthogonality": get(r"non-orthogonality Max: ([\d.]+)"),
            "average": get(r"average: ([\d.]+)"),
            "skewness": get(r"[Ss]kewness = ([\d.e+-]+)"),
            "volume": (get(r"[Tt]otal volume = ([\d.e+-]+)") or "").rstrip("."),
        }
        if walls and out["cells"]:
            self.step(at, "log.layers", "stokesmesh", "layers-seen", ".", "--json")
            text = (at / "log.layers").read_text(errors="replace")
            try:
                out["layers"] = json.loads(text[min(i for i in (text.find("["), text.find("{")) if i >= 0):])
            except ValueError:
                out["layers"] = text[-300:]
        return out

    def case(self, name, ways):
        case = CASES[name]
        out = {"case": name, "what": case.note, "from": case.source, "ways": {}}
        if any(w != "tutorial" for w in ways):
            out["surface"] = self.surface(name, case)
        for way in ways:
            if way in FILLS and out["surface"]["even"]["exit"] != 0:
                out["ways"][way] = {"exit": "no surface mesh"}
                continue
            at, done = {"cartesianMesh": self.cartesianMesh, "tutorial": self.tutorial}.get(way, self.fill)(name, case, way)
            if done["exit"] == 0:
                done |= self.judge(at, case.walls if way != "tutorial" else "")
            else:
                done["said"] = " ".join((at / "log.mesh").read_text(errors="replace")[-600:].split())
            out["ways"][way] = done
        return out


def worse(new, old):
    """What is worse than the benchmark that was saved: soundness first, then size, layers and time by a wide margin."""
    out = []
    for way, was in old["ways"].items():
        now = new["ways"].get(way)
        if now is None or way == "tutorial":
            continue
        if was.get("check") == "OK" and now.get("check") != "OK":
            out.append(f"{way}: passed the check, now {now.get('check') or now.get('said') or now['exit']}")
        if was.get("cells") and now.get("cells") and abs(now["cells"] / was["cells"] - 1) > 0.15:
            out.append(f"{way}: {was['cells']} cells, now {now['cells']}")
        angle = [float(x.get("non_orthogonality") or 0) for x in (was, now)]
        if angle[1] > max(75, angle[0] + 5):
            out.append(f"{way}: {angle[0]:.0f} degrees at the worst, now {angle[1]:.0f}")
    return out


def verdict(r):
    """What the check said, in a few words."""
    check = r.get("check")
    if r["exit"] == "timeout":
        return f"stopped at {r['seconds'] / 60:.0f} min"
    if not check:
        return "no mesh"
    if check == "OK":
        return "passes"
    found = [re.search(r"(\d+) (?:highly )?(\w+ faces|faces are \w+ \w+)", c) for c in check]
    says = [f"{f[1]} {f[2].replace('skew faces', 'skewed').replace('faces are incorrectly oriented', 'turned over')}" if f else c[:60]
            for f, c in zip(found, check)]
    return "**fails**: " + ", ".join(says).replace("|", "/")


def table(folder):
    """All the benchmarks in one page."""
    out = [
        "# Benchmarks", "",
        "The shapes that cfMesh and snappyHexMesh are shown with, meshed by StokesMesh. No official set exists; these are the ones their own",
        "tutorials ship. `tests/run_benchmarks.py` made this page and `docs/benchmarks/`, which has every number behind it.", "",
        "The last row of each shape is for scale: StokesMesh's `cartesianMesh`, `tetMesh` or `pMesh` with the settings cfMesh's tutorial",
        "has, or OpenFOAM 14's `snappyHexMesh` with the settings of its own. It is no race. Those settings ask for other cells and other",
        "layers, and `snappyHexMesh` ran on one core here, the others on all four; other settings could make its meshes better.", "",
        "*Layers* is how much of the walls' faces has them; where little is missing it is at spikes and in narrow gaps. Times and memory are",
        "of the volume mesh alone; what Gmsh holds while it fills the last gap is not in them.", "",
        "Angle is the non-orthogonality in degrees. A mesh of hexahedra has a lower average than one of tetrahedra or polyhedra, and that",
        "is so here: where the average matters most take `cartesianMesh`.", "",
        "With a star, `stokesmesh improve` ran after the mesher, as its log or the guides say to, and is in the time.", "",
        "| Shape | Mesh | Cells | Seconds | GB | Angle, mean | worst | Skew | Layers | `checkMesh` |",
        "|---|---|--:|--:|--:|--:|--:|--:|--:|---|",
    ]
    hosts, surfaces = set(), []
    for path in sorted(folder.glob("*.json"), key=lambda p: list(CASES).index(p.stem) if p.stem in CASES else 99):
        case = json.loads(path.read_text())
        hosts.add(case["host"])
        name = f"**{case['case']}**"
        for way, r in case["ways"].items():
            walls = [w for w in r.get("layers", []) if isinstance(w, dict)]
            faces = sum(w["faces"] for w in walls)
            covered = f"{100 * sum(w['covered'] * w['faces'] for w in walls) / faces:.0f} %" if faces else ""
            label = way
            if way == "tutorial" and case["case"] in CASES:
                own = next(w.split()[0] for w in CASES[case["case"]].tutorial if "Mesh" in w)
                label = "`snappyHexMesh`, 1 core" if own == "snappyHexMesh" else f"{own}, tutorial's"
            sizes = " | | | "
            if r.get("check"):
                sizes = f"{float(r['average'] or 0):.1f} | {float(r['non_orthogonality'] or 0):.0f} | {float(r['skewness'] or 0):.1f} | {covered}"
            out.append(f"| {name} | {label}{'\\*' if 'improved_in' in r else ''} | {format(r['cells'], ',') if r.get('cells') else ''} | "
                       f"{r.get('seconds', 0):.4g} | {r.get('memory_GB', 0):.2f} | {sizes} | {verdict(r)} |")
            name = ""
        s = case.get("surface")
        if s:
            took = sum(v.get("seconds", 0) for v in s.values())
            raw, even = s["raw"], s["even"]
            surfaces.append(f"| {case['case']} | {case['what']} | {raw.get('triangles') or 0:,} | {raw.get('open_edges')} | {raw.get('crossings')} | "
                            f"{'wrapped' if 'wrap' in s else 'holes closed' if 'clean' in s else ''} | {even.get('triangles') or 0:,} | {took:g} |")
    out += ["", "## The surfaces first", "", "What each shape came with, and what it took to get an even surface mesh from it.", "",
            "| Shape | What it is | Triangles | Open edges | Crossings | Mended | Even triangles | Seconds |", "|---|---|--:|--:|--:|---|--:|--:|", *surfaces,
            "", "Measured on: " + "; ".join(sorted(hosts)) + "."]
    folder.with_name("BENCHMARKS.md").write_text("\n".join(out) + "\n", encoding="utf-8")


def main():
    ask = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ask.add_argument("work", type=Path)
    ask.add_argument("cases", nargs="*", metavar="case")
    ask.add_argument("--ways", nargs="+", default=[*FILLS, "cartesianMesh"], choices=[*FILLS, "polyhedra", "tetrahedra", "cartesianMesh", "tutorial"])
    ask.add_argument("--openfoam", type=Path, default=os.environ.get("FOAM_TUTORIALS"), help="OpenFOAM's tutorials")
    ask.add_argument("--minutes", type=float, default=30, help="the longest one step may take")
    ask.add_argument("--save", type=Path, help="write each case's benchmark into this folder")
    ask.add_argument("--against", type=Path, help="compare with the benchmarks in this folder")
    ask.add_argument("--keep", action="store_true", help="keep the meshes; else only logs and results stay")
    ask.add_argument("--list", action="store_true")
    a = ask.parse_args()
    if a.list:
        for name, case in CASES.items():
            print(f"{name:18}{case.note}")
        return 0
    unknown = set(a.cases) - set(CASES)
    if unknown:
        ask.error(f"no such case: {', '.join(sorted(unknown))}")
    a.work = a.work.resolve()
    bench, bad = Bench(a.work, a.openfoam and Path(a.openfoam), 60 * a.minutes), []
    host = f"{platform.system()} {platform.machine()}, {os.cpu_count()} threads, {memory() / 1e9:.0f} GB"
    for name in a.cases or CASES:
        found = bench.case(name, a.ways) | {"host": host}
        (a.work / name).mkdir(parents=True, exist_ok=True)
        (a.work / name / "result.json").write_text(json.dumps(found, indent=1))
        for way, r in found["ways"].items():
            print(f"{name:17}{way:14}{r.get('cells', 0):>10,} cells {r.get('seconds', 0):>7} s  {r.get('non_orthogonality') or '-':>8} "
                  f"{r.get('skewness') or '-':>8}  {r.get('check') or r.get('said') or r['exit']}", flush=True)
        if a.save:
            a.save.mkdir(parents=True, exist_ok=True)
            old = a.save / f"{name}.json"
            if old.exists():
                before = json.loads(old.read_text())
                found["ways"] = before["ways"] | found["ways"]
                found = before | found
            old.write_text(json.dumps(found, indent=1) + "\n")
        if a.against and (a.against / f"{name}.json").exists():
            bad += [f"{name}: {w}" for w in worse(found, json.loads((a.against / f"{name}.json").read_text()))]
        if not a.keep:
            for path in (a.work / name).glob("*/constant"):
                shutil.rmtree(path, ignore_errors=True)
            for path in (a.work / name).glob("*.stl"):
                path.unlink()
    if a.save:
        table(a.save)
    print("\n".join(["Worse than the benchmark:", *bad]) if bad else "Nothing worse than the benchmark" if a.against else "Done")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
