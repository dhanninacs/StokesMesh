"""Measure the layers in a finished mesh: walk inwards from each wall face, cell by cell."""

import re
import sys
from pathlib import Path

import numpy as np


def _body(path):
    text = Path(path).read_text(errors="replace")
    start = re.search(r"\n(\d+)\s*\n\(", text)
    return text[start.end() : text.rindex(")")]


def read(case):
    mesh = sorted(Path(case).glob("*/polyMesh"))[-1]
    points = np.array(re.findall(r"\(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)", _body(mesh / "points")), float)
    faces = [np.array(f.split(), int) for f in re.findall(r"\d+\s*\(([\d\s]+)\)", _body(mesh / "faces"))]
    owner = np.array(_body(mesh / "owner").split(), int)
    neighbour = np.array(_body(mesh / "neighbour").split(), int)
    neighbour = neighbour[neighbour >= 0]
    patches = {}
    for name, inside in re.findall(r"(\S+)\s*\{([^}]*)\}", _body(mesh / "boundary")):
        n, start = (int(re.search(rf"{k}\s+(\d+)", inside).group(1)) for k in ("nFaces", "startFace"))
        patches[name] = range(start, start + n)
    return points, faces, owner, neighbour, patches


def cells(case):
    """Centre and volume of every cell."""
    points, faces, owner, neighbour, _ = read(case)
    n = max(owner.max(), neighbour.max()) + 1
    middle, count = np.zeros((n, 3)), np.zeros(n)
    centres, areas = np.zeros((len(faces), 3)), np.zeros((len(faces), 3))
    for i, f in enumerate(faces):
        p = points[f]
        c = p.mean(0)
        tri = np.cross(p - c, np.roll(p, -1, 0) - c) / 2
        areas[i] = tri.sum(0)
        w = np.linalg.norm(tri, axis=1)
        centres[i] = ((p + np.roll(p, -1, 0) + c) / 3 * w[:, None]).sum(0) / max(w.sum(), 1e-300)
    inner = len(neighbour)
    for who, sel in ((owner, slice(None)), (neighbour, slice(0, inner))):
        np.add.at(middle, who, centres[sel])
        np.add.at(count, who, 1)
    middle /= count[:, None]
    volume, moment = np.zeros(n), np.zeros((n, 3))
    for who, sel, sign in ((owner, slice(None), 1), (neighbour, slice(0, inner), -1)):
        v = sign * np.einsum("ij,ij->i", areas[sel], centres[sel] - middle[who]) / 3
        np.add.at(volume, who, v)
        np.add.at(moment, who, v[:, None] * (0.75 * centres[sel] + 0.25 * middle[who]))
    return moment / volume[:, None], volume


def patch_width(case, patch, smallest=False):
    """Typical width of a patch's faces: the square root of their area."""
    points, faces, _, _, patches = read(case)
    widths = []
    for name, here in patches.items():
        if re.fullmatch(patch, name):
            for f in here:
                p = points[faces[f]]
                widths.append(np.linalg.norm(np.cross(p - p[0], np.roll(p, -1, 0) - p[0]).sum(0) / 2) ** 0.5)
    return float(np.percentile(widths, 2 if smallest else 50))


def stacks(case, patch, depth=80, square=False):
    """For every face of the patch, the heights of the cells above it, as long as they are prisms: from middle to middle,
    or `square` to the wall."""
    points, faces, owner, neighbour, patches = read(case)
    cells = [[] for _ in range(max(owner.max(), neighbour.max()) + 1)]
    for i, c in enumerate(owner):
        cells[c].append(i)
    for i, c in enumerate(neighbour):
        cells[c].append(i)
    result = []
    for name, faces_here in patches.items():
        if not re.fullmatch(patch, name):
            continue
        for start in faces_here:
            face, cell, heights = start, owner[start], []
            while len(heights) < depth:
                mine = set(faces[face])
                across = [f for f in cells[cell] if f != face and not mine & set(faces[f])]
                sides = len(cells[cell]) - 2
                if len(across) != 1 or len(faces[across[0]]) != len(mine) or sides != len(mine):
                    break
                gap = points[faces[across[0]]].mean(0) - points[faces[face]].mean(0)
                p = points[faces[face]]
                up = np.cross(p - p.mean(0), np.roll(p, -1, 0) - p.mean(0)).sum(0)
                heights.append(float(abs(gap @ up) / np.linalg.norm(up) if square else np.linalg.norm(gap)))
                face = across[0]
                if face >= len(neighbour):
                    break
                cell = neighbour[face] if owner[face] == cell else owner[face]
            result.append(heights)
    return result


if __name__ == "__main__":
    found = stacks(sys.argv[1], sys.argv[2])
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    full = [h[:n] for h in found if len(h) >= n]
    print(f"{len(full)} of {len(found)} wall faces have at least {n} cells above them")
    if full:
        for q in (5, 50, 95):
            print(f"  {q:2} %:", " ".join(f"{x:.4g}" for x in np.percentile(np.array(full), q, axis=0)))
