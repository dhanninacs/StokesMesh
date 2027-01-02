#!/usr/bin/env python3
"""Write the synthetic test parts as STL. Standard library and numpy only; every part is defined by
a formula, so its exact volume, corners and sharp edges are known.

    python3 make_parts.py <folder>
"""

import json
import math
import sys
from pathlib import Path

import numpy as np


def rotate(points, a=17.0, b=11.0):
    """Turn a part so that it does not line up with the mesher's own cells."""
    a, b = math.radians(a), math.radians(b)
    rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
    rx = np.array([[1, 0, 0], [0, math.cos(b), -math.sin(b)], [0, math.sin(b), math.cos(b)]])
    return np.asarray(points, float) @ rz.T @ rx.T


def prism(polygon, triangles, height):
    """The named faces of an extruded polygon (counter-clockwise), and its corners."""
    n = len(polygon)
    low = [(x, y, 0.0) for x, y in polygon]
    high = [(x, y, height) for x, y in polygon]
    faces = {
        "bottom": [(low[i], low[k], low[j]) for i, j, k in triangles],
        "top": [(high[i], high[j], high[k]) for i, j, k in triangles],
    }
    for i in range(n):
        j = (i + 1) % n
        faces[f"side{i}"] = [(low[i], low[j], high[j]), (low[i], high[j], high[i])]
    return faces, low + high


def pipe(radius, length, around=96, along=48):
    """A straight pipe: curved wall, two flat ends."""
    at = lambda i, z: (  # noqa: E731
        radius * math.cos(math.tau * (i % around) / around),
        radius * math.sin(math.tau * (i % around) / around),
        z,
    )
    faces = {"wall": [], "inlet": [], "outlet": []}
    for i in range(around):
        for j in range(along):
            z0, z1 = length * j / along, length * (j + 1) / along
            a, b, c, d = at(i, z0), at(i + 1, z0), at(i + 1, z1), at(i, z1)
            faces["wall"] += [(a, b, c), (a, c, d)]
        faces["inlet"].append(((0, 0, 0), at(i + 1, 0), at(i, 0)))
        faces["outlet"].append(((0, 0, length), at(i, length), at(i + 1, length)))
    return faces


def passage(across=20, along=30, up=10, twist=0.35):
    """One of nine passages between a hub and a shroud, its sides twisted along the axis, round a blade that stops short of
    the shroud. The sides are each other turned by 40 degrees, but have different triangles."""

    def at(i, j, k):
        z, r = 3.0 * j / along, 1.0 + k / up
        a = math.radians(40) * i / across + twist * z
        return (r * math.cos(a), r * math.sin(a), z)

    blade = lambda i, j, k: 9 <= i < 11 and 9 <= j < 21 and k < 9  # noqa: E731
    inside = lambda i, j, k: 0 <= i < across and 0 <= j < along and 0 <= k < up and not blade(i, j, k)  # noqa: E731
    ways = {(-1, 0, 0): "side_a", (1, 0, 0): "side_b", (0, -1, 0): "inlet", (0, 1, 0): "outlet", (0, 0, -1): "hub", (0, 0, 1): "shroud"}
    faces = {n: [] for n in (*ways.values(), "blade")}
    for i in range(across):
        for j in range(along):
            for k in range(up):
                if not inside(i, j, k):
                    continue
                for way, name in ways.items():
                    if inside(i + way[0], j + way[1], k + way[2]):
                        continue
                    axis = next(n for n in range(3) if way[n])
                    u, v = (axis + 1) % 3, (axis + 2) % 3
                    corners = []
                    for a, b in ((0, 0), (1, 0), (1, 1), (0, 1)):
                        p = [i, j, k]
                        p[axis] += way[axis] > 0
                        p[u] += a
                        p[v] += b
                        corners.append(at(*p))
                    if way[axis] < 0:
                        corners.reverse()
                    a, b, c, d = corners
                    where = "blade" if blade(i + way[0], j + way[1], k + way[2]) else name
                    faces[where] += [(a, b, c), (a, c, d)] if name != "side_b" else [(b, c, d), (b, d, a)]
    return faces


def tetra_surface(value, points, inside_low=True):
    """Triangles of value = 0 over a grid split into tetrahedra: closed when the grid's rim is
    outside the body. `value` and `points` are (n, n, n) and (n, n, n, 3)."""
    corner = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    tets = [(0, 5, 1, 6), (0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6)]
    n = value.shape[0] - 1
    grid = np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing="ij"), -1).reshape(-1, 3)
    out = []
    flat, xyz, m = value.ravel(), points.reshape(-1, 3), value.shape[0]
    ident = lambda c: ((grid + c) @ np.array([m * m, m, 1]))  # noqa: E731
    ids = np.stack([ident(np.array(c)) for c in corner], 1)
    for tet in tets:
        t = ids[:, tet]
        v = flat[t]
        inside = v < 0
        for pattern in range(1, 15):
            bits = np.array([(pattern >> k) & 1 for k in range(4)], bool)
            rows = t[(inside == bits).all(1)]
            if not len(rows):
                continue
            ins, outs = np.where(bits)[0], np.where(~bits)[0]
            def cut(a, b, rows=rows):
                lo, hi = np.minimum(rows[:, a], rows[:, b]), np.maximum(rows[:, a], rows[:, b])
                s = flat[lo] / (flat[lo] - flat[hi])
                return xyz[lo] + s[:, None] * (xyz[hi] - xyz[lo])
            if len(ins) == 1:
                polys = [[cut(ins[0], o) for o in outs]]
            elif len(ins) == 3:
                polys = [[cut(i, outs[0]) for i in ins]]
            else:
                q = [cut(ins[0], outs[0]), cut(ins[0], outs[1]), cut(ins[1], outs[1]), cut(ins[1], outs[0])]
                polys = [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]
            away = xyz[rows[:, outs]].mean(1) - xyz[rows[:, ins]].mean(1)
            for a, b, c in polys:
                flip = np.einsum("ij,ij->i", np.cross(b - a, c - a), away) < 0
                tri = np.stack([a, np.where(flip[:, None], c, b), np.where(flip[:, None], b, c)], 1)
                out.append(tri)
    return np.concatenate(out)


def gyroid(cells=1.5, wall=0.55, n=44):
    """One fluid of a gyroid lattice in a unit box: thin curved passages, the hard case."""
    s = np.linspace(-0.05, 1.05, n + 1)
    x, y, z = np.meshgrid(s, s, s, indexing="ij")
    k = math.tau * cells
    g = np.sin(k * x) * np.cos(k * y) + np.sin(k * y) * np.cos(k * z) + np.sin(k * z) * np.cos(k * x)
    box = np.max(np.abs(np.stack([x, y, z]) - 0.5), 0) - 0.4871
    value = np.maximum((wall - g) / k, box)
    return tetra_surface(value + 1e-12, np.stack([x, y, z], -1))


def ball(centre, radius, n=5):
    """A sphere from an icosahedron's faces, each cut into n x n triangles."""
    g = (1 + 5**0.5) / 2
    ring = [(-1, g), (1, g), (-1, -g), (1, -g)]
    v = [(a, b, 0) for a, b in ring] + [(0, a, b) for a, b in ring] + [(b, 0, a) for a, b in ring]
    index = "0 11 5 0 5 1 0 1 7 0 7 10 0 10 11 1 5 9 5 11 4 11 10 2 10 7 6 7 1 8 3 9 4 3 4 2 3 2 6 3 6 8 3 8 9 4 9 5 2 4 11 6 2 10 8 6 7 9 8 1"
    index = np.array(index.split(), int).reshape(-1, 3)
    out = []
    for a, b, c in np.array(v, float)[index]:
        at = lambda i, j: tuple(  # noqa: E731
            np.round(centre + radius * (p := a + (b - a) * i / n + (c - a) * j / n) / np.linalg.norm(p), 12)
        )
        for i in range(n):
            for j in range(n - i):
                out.append((at(i, j), at(i + 1, j), at(i, j + 1)))
                if i + j < n - 1:
                    out.append((at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)))
    return out


def inside_out(triangles):
    return [(a, c, b) for a, b, c in triangles]


def box(low, high):
    (x, y, z), (a, b, c) = low, high
    square = [(x, y), (a, y), (a, b), (x, b)]
    faces, corners = prism(square, [(0, 1, 2), (0, 2, 3)], c - z)
    up = np.array([0, 0, z])
    names = {"bottom": "low_z", "top": "high_z", "side0": "low_y", "side1": "high_x", "side2": "high_y", "side3": "low_x"}
    return {names[k]: [tuple(tuple(up + q) for q in t) for t in f] for k, f in faces.items()}, np.array(corners) + up


def drilled():
    """A 3 x 3 x 4 block with a 1 x 1 hole through it, square to the axes, and the core that fills the hole.
    The walls of the hole are patch hole_to_core on the block and core_to_hole on the core."""
    outer, _ = box((-1.5, -1.5, 0), (1.5, 1.5, 4))
    core, corners = box((-0.5, -0.5, 0), (0.5, 0.5, 4))
    sides = [t for k in ("low_x", "high_x", "low_y", "high_y") for t in core[k]]
    block = {"walls": [t for k in ("low_x", "high_x", "low_y", "high_y") for t in outer[k]]}
    big, small = [(-1.5, -1.5), (1.5, -1.5), (1.5, 1.5), (-1.5, 1.5)], [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)]
    ring = []
    for i in range(4):
        j = (i + 1) % 4
        ring += [(big[i], big[j], small[j]), (big[i], small[j], small[i])]
    block["high_z"] = [tuple((x, y, 4.0) for x, y in t) for t in ring]
    block["low_z"] = inside_out([tuple((x, y, 0.0) for x, y in t) for t in ring])
    block["hole_to_core"] = inside_out(sides)
    return block, {"low_z": core["low_z"], "high_z": core["high_z"], "core_to_hole": sides}, corners


def through(lines, height, names):
    """A body between closed lines in the plane (counter-clockwise, holes clockwise), carried up. The first line's
    points are joined to the second's one by one, or to its middle when there is none."""
    faces = {"low": [], "high": []}
    for line, name in zip(lines, names):
        for a, b in zip(line, line[1:] + line[:1]):
            faces.setdefault(name if isinstance(name, str) else name(a, b), []).extend(
                [((*a, 0.0), (*b, 0.0), (*b, height)), ((*a, 0.0), (*b, height), (*a, height))]
            )
    out = lines[0]
    n = len(out)
    hole = lines[1][:1] + lines[1][:0:-1] if len(lines) > 1 else [tuple(np.mean(out, axis=0))] * n
    for i in range(n):
        j = (i + 1) % n
        for a, b, c in ((hole[i], out[i], out[j]), (hole[i], out[j], hole[j])):
            if b != c and a != c:
                faces["high"].append(((*a, height), (*b, height), (*c, height)))
                faces["low"].append(((*a, 0.0), (*c, 0.0), (*b, 0.0)))
    return faces


def rounds():
    """Three bodies with a round side: an oval rod, a pipe wall with its bore off the middle, a quarter of a ring."""
    turn = [math.tau * k / 96 for k in range(96)]
    oval = [(1.0 * math.cos(a), 0.7 * math.sin(a)) for a in turn]
    yield "oval", through([oval], 2.0, ["wall"])
    rim = [(math.cos(a), math.sin(a)) for a in turn]
    bore = [(0.15 + 0.4 * math.cos(a), 0.4 * math.sin(a)) for a in turn]
    yield "bored", through([rim, bore[:1] + bore[:0:-1]], 2.0, ["outside", "bore"])
    arc = [math.pi / 2 * k / 32 for k in range(33)]
    bend = [(math.cos(a), math.sin(a)) for a in arc] + [(0.5 * math.cos(a), 0.5 * math.sin(a)) for a in arc[::-1]]
    ends = lambda a, b: "inlet" if a[1] == b[1] == 0 else "outlet" if abs(a[0]) + abs(b[0]) < 1e-9 else "wall"  # noqa: E731
    faces = through([bend], 0.5, [ends])
    # The two ends are fanned from the arcs, not from the middle, which lies outside
    faces["low"], faces["high"] = [], []
    for i in range(32):
        a, b, c, d = bend[i], bend[i + 1], bend[64 - i], bend[65 - i]
        for p, q, r in ((a, b, c), (a, c, d)):
            faces["high"].append(((*p, 0.5), (*q, 0.5), (*r, 0.5)))
            faces["low"].append(((*p, 0.0), (*r, 0.0), (*q, 0.0)))
    yield "elbow", faces


def row(lines, slabs):
    """A body of slabs one on another. `lines` are closed lines inside one another, all of as many points, the
    smallest first; a slab is (length, the first ring it fills, the last), ring 0 being what the smallest encloses."""
    n = len(lines[0])
    faces, h = {"walls": [], "steps": [], "inlet": [], "outlet": []}, 0.0

    def across(ring, z, up):
        out = []
        for i in range(n):
            j = (i + 1) % n
            a, b = lines[ring][i], lines[ring][j]
            if ring:
                c, d = lines[ring - 1][i], lines[ring - 1][j]
                out += [(c, a, b), (c, b, d)]
            else:
                out.append((tuple(np.mean(lines[0], axis=0)), a, b))
        return [tuple((*p, z) for p in (t if up else t[::-1])) for t in out]

    before = set()
    for k, (length, first, last) in enumerate(slabs):
        now = set(range(first, last + 1))
        for ring in now - before:
            faces["steps" if k else "inlet"] += across(ring, h, False)
        for ring in before - now:
            faces["steps"] += across(ring, h, True)
        top = h + length
        for i in range(n):
            j = (i + 1) % n
            a, b = lines[last][i], lines[last][j]
            faces["walls"] += [((*a, h), (*b, h), (*b, top)), ((*a, h), (*b, top), (*a, top))]
            if first:
                a, b = lines[first - 1][j], lines[first - 1][i]
                faces["walls"] += [((*a, h), (*b, h), (*b, top)), ((*a, h), (*b, top), (*a, top))]
        h, before = top, now
    for ring in before:
        faces["outlet"] += across(ring, h, True)
    return {name: f for name, f in faces.items() if f}


def rows():
    """Bodies whose outline changes in steps along them."""
    turn = [math.tau * k / 96 for k in range(96)]
    circle = lambda r: [(r * math.cos(a), r * math.sin(a)) for a in turn]  # noqa: E731

    def square(half):
        side = lambda a: max(abs(math.cos(a)), abs(math.sin(a)))  # noqa: E731
        return [(half * math.cos(a) / side(a), half * math.sin(a) / side(a)) for a in turn]

    yield "shaft", row([circle(0.3), circle(0.5), circle(0.8)], [(1.0, 0, 0), (0.6, 0, 2), (0.8, 0, 1)])
    yield "orifice", row([circle(0.25), circle(0.5)], [(1.0, 0, 1), (0.1, 0, 0), (2.0, 0, 1)])
    yield "flange", row([circle(0.4), circle(0.5), square(0.9)], [(1.0, 1, 1), (0.2, 1, 2)])
    # Three round plates of different width on one another, and the first two by themselves
    plates = [circle(0.4), circle(0.6), circle(0.9)]
    yield "plates", row(plates, [(0.1, 0, 2), (0.05, 0, 0), (0.2, 0, 1)])
    yield "plate_low", row(plates, [(0.1, 0, 2)])
    yield "plate_mid", {k: [tuple((x, y, z + 0.1) for x, y, z in t) for t in v] for k, v in row(plates, [(0.05, 0, 0)]).items()}
    yield "widening", row([square(0.3), square(0.6)], [(1.0, 0, 0), (1.5, 0, 1)])


def branched(radius, length, branches, around=64, along=10, beside=0.0):
    """A round pipe along x with others joining it: (x, angle round it, radius, length from the axis, lean in degrees) of
    each, whose axes pass that of the pipe `beside` it. Those next to each other have to be alike, as the wall round each is
    laid out from its own hole."""
    faces = {"wall": [], "low": [], "high": [], "branch": []}
    places = sorted({b[0] for b in branches})
    cuts = [0.0, *((a + b) / 2 for a, b in zip(places, places[1:])), length]
    rims = {"low": set(), "high": set()}
    fix = lambda p: tuple(round(c, 9) + 0.0 for c in p)  # noqa: E731
    on = lambda x, a: fix((x, radius * math.sin(a), radius * math.cos(a)))  # noqa: E731
    for x, angle, r, high, lean in branches:
        two = sum(b[0] == x for b in branches) == 2
        i = places.index(x)
        box = ((cuts[i], cuts[i + 1]), (-math.pi / 2, math.pi / 2) if two else (-math.pi, math.pi))
        d = (math.sin(math.radians(lean)), 0.0, math.cos(math.radians(lean)))
        e = (d[2], 0.0, -d[0])
        # Even round the hole, and round the ends of the main pipe
        quarter = around // 4 if two else around // 2
        stops = {}
        for a in box[0]:
            for k in range(-quarter, quarter + 1):
                stops[math.atan2(math.tau * k / around, a - x)] = (a, math.tau * k / around)
        for t in (math.tau * k / around - math.pi for k in range(around)):
            if min(abs(t - s) for s in stops) > 1e-3:
                stops[t] = None
        turns = sorted(stops)
        hole, rows = [], []
        for t in turns:
            c, s = r * math.cos(t), r * math.sin(t) + beside
            up = math.sqrt(max(0.0, radius**2 - s * s))
            h = (up - c * e[2]) / d[2]
            hole.append((c, s, h))
            start = (x + c * e[0] + h * d[0], math.atan2(s, up))
            u, v = math.cos(t), math.sin(t)
            far = min(((box[0][u > 0] - x) / u) if abs(u) > 1e-9 else 1e9, (box[1][v > 0] / v) if abs(v) > 1e-9 else 1e9)
            stop = stops[t] or (x + far * u, far * v)
            rows.append([tuple(p + (q - p) * k / along for p, q in zip(start, stop)) for k in range(along + 1)])
            for name, at in (("low", 0.0), ("high", length)):
                if abs(stop[0] - at) < 1e-9:
                    rims[name].add(round(angle + stop[1], 9))
        turn = lambda p, a=angle: on(p[0], round(p[1] + a, 9))  # noqa: E731
        for k in range(len(turns)):
            a, b = rows[k - 1], rows[k]
            for i in range(along):
                p, q, u, v = turn(a[i]), turn(a[i + 1]), turn(b[i + 1]), turn(b[i])
                faces["wall"] += [(p, q, u), (p, u, v)]
            tube = []
            for c, s, h in (hole[k - 1], hole[k]):
                up = [[c * e[n] + (h + (high - h) * m / along) * d[n] + (x if n == 0 else 0) for n in (0, 2)] for m in range(along + 1)]
                ca, sa = math.cos(angle), math.sin(angle)
                tube.append([fix((p[0], s * ca + p[1] * sa, p[1] * ca - s * sa)) for p in up])
            # The first ring is the hole's own points
            tube[0][0], tube[1][0] = turn(a[0]), turn(b[0])
            for i in range(along):
                p, q, u, v = tube[0][i], tube[1][i], tube[1][i + 1], tube[0][i + 1]
                faces["wall"] += [(p, q, u), (p, u, v)]
            m = (x + high * d[0], high * d[2] * sa + beside * ca, high * d[2] * ca - beside * sa)
            faces["branch"].append((fix(m), tube[0][along], tube[1][along]))
    for name, at in (("low", 0.0), ("high", length)):
        ring = sorted({(round(a % math.tau, 6) % 6.283185): a for a in rims[name]}.items())
        ring = [on(at, a) for _, a in ring]
        for k in range(len(ring)):
            t = ((at, 0.0, 0.0), ring[k - 1], ring[k])
            faces[name].append(t if name == "low" else (t[0], t[2], t[1]))
    return {k: [t for t in v if len(set(t)) == 3] for k, v in faces.items()}


def tees():
    yield "tee", branched(0.5, 4.0, [(2.0, 0.0, 0.3, 1.5, 0)])
    yield "tee_even", branched(0.5, 4.0, [(2.0, 0.0, 0.5, 1.8, 0)])
    yield "tee_small", branched(0.5, 4.0, [(2.0, 0.0, 0.12, 1.2, 0)])
    yield "tee_leaning", branched(0.5, 4.0, [(1.8, 0.0, 0.35, 1.8, 30)])
    yield "crossing", branched(0.5, 4.0, [(2.0, 0.0, 0.35, 1.5, 0), (2.0, math.pi, 0.35, 1.2, 0)])
    yield "header", branched(0.5, 7.5, [(k * 2.5 + 1.25, 0.0, 0.35, 1.5, 0) for k in range(3)])
    yield "tee_beside", branched(0.5, 4.0, [(2.0, 0.0, 0.2, 1.5, 0)], beside=0.2)
    yield "tee_at_the_end", branched(0.5, 4.0, [(0.33, 0.0, 0.3, 1.5, 0)])


def dented():
    """A block whose top, patch cast, is flat but for ten single points that stand out: their triangles meet
    at over 30 degrees, as corners do, though none is one."""
    (_, corners), n = box((0, 0, 0), (1, 1, 0.5)), 40
    top = lambda i, j: (i / n, j / n, 0.5 + (0.018 if (i, j) in dents else 0.0))  # noqa: E731
    dents = {(5 + 7 * k % 31, 5 + 11 * k % 31) for k in range(10)}
    grid = []
    for i in range(n):
        for j in range(n):
            a, b, c, d = top(i, j), top(i + 1, j), top(i + 1, j + 1), top(i, j + 1)
            grid += [(a, b, c), (a, c, d)]
    # The rim of the grid has points a plain block has not: the sides and the bottom get the same ones
    walls = []
    for i in range(n):
        s, e = i / n, (i + 1) / n
        for low, high in (((s, 0.0), (e, 0.0)), ((1.0, s), (1.0, e)), ((e, 1.0), (s, 1.0)), ((0.0, e), (0.0, s))):
            walls += [((*low, 0.0), (*high, 0.0), (*high, 0.5)), ((*low, 0.0), (*high, 0.5), (*low, 0.5))]
    rim = [(i / n, 0.0) for i in range(n)] + [(1.0, i / n) for i in range(n)]
    rim += [(1 - i / n, 1.0) for i in range(n)] + [(0.0, 1 - i / n) for i in range(n)]
    walls += [((0.5, 0.5, 0.0), (*rim[(i + 1) % len(rim)], 0.0), (*rim[i], 0.0)) for i in range(len(rim))]
    return {"walls": walls, "cast": grid}, corners


def checker():
    """A slab with two blocks on it that touch along one upright edge and nowhere else."""
    full = np.zeros((4, 4, 4), bool)
    full[1:3, 1:3, 1] = full[1, 1, 2] = full[2, 2, 2] = True
    axes, out = np.eye(3, dtype=int), []
    for i in np.argwhere(full):
        for d in range(3):
            for side in (0, 1):
                if full[tuple(i + (axes[d] if side else -axes[d]))]:
                    continue
                u, v = axes[(d + 1) % 3], axes[(d + 2) % 3]
                o = i - 1 + (axes[d] if side else 0)
                ring = [tuple(map(float, p)) for p in (o, o + u, o + u + v, o + v)][:: 1 if side else -1]
                out += [(ring[0], ring[1], ring[2]), (ring[0], ring[2], ring[3])]
    return {"walls": out}


def write(path, faces):
    with open(path, "w") as out:
        for name, triangles in faces.items():
            out.write(f"solid {name}\n")
            for t in triangles:
                n = np.cross(np.subtract(t[1], t[0]), np.subtract(t[2], t[0]))
                n = n / (np.linalg.norm(n) or 1.0)
                out.write("facet normal %.9g %.9g %.9g\n outer loop\n" % tuple(n))
                out.writelines("  vertex %.9g %.9g %.9g\n" % tuple(v) for v in t)
                out.write(" endloop\nendfacet\n")
            out.write(f"endsolid {name}\n")


def volume(faces):
    t = np.concatenate([np.asarray(f, float).reshape(-1, 3, 3) for f in faces.values()])
    return float(np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum() / 6)


def touching():
    """A chip on part of a channel's top, and a heater wholly inside it: three bodies of boxes, whose own triangles
    differ where they touch. Their walls are named <body>_to_<other>."""
    grid = ([0, 1, 2, 2.4, 3, 4], [0, 0.4, 1.1, 1.5], [0, 0.4, 0.7, 1, 1.3])

    def body(i, j, k):
        if k == 3:
            return "chip" if (i, j) == (1, 1) else None
        return "heater" if (i, j, k) == (3, 1, 1) else "air"

    def at(c):
        return body(*c) if all(0 <= x < len(g) - 1 for x, g in zip(c, grid)) else None

    out = {}
    for c in np.ndindex(*(len(g) - 1 for g in grid)):
        for axis in range(3 if at(c) else 0):
            for side in (0, 1):
                beside = list(c)
                beside[axis] += 2 * side - 1
                other = at(beside)
                if other == at(c):
                    continue
                u, v = (axis + 1) % 3, (axis + 2) % 3
                corner = []
                for a, b in ((0, 0), (1, 0), (1, 1), (0, 1)):
                    q = [0.0] * 3
                    for d, s in ((axis, side), (u, a), (v, b)):
                        q[d] = float(grid[d][c[d] + s])
                    corner.append(tuple(q))
                if not side:
                    corner.reverse()
                if other and at(c) > other:
                    corner = corner[1:] + corner[:1]
                name = f"{at(c)}_to_{other}" if other else "xyz"[axis] + ("max" if side else "min")
                p, q, r, s = corner
                out.setdefault(at(c), {}).setdefault(name, []).extend([(p, q, r), (p, r, s)])
    return out


def main(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    facts = {}

    def add(name, faces, corners=()):
        write(folder / f"{name}.stl", faces)
        facts[name] = {"volume": volume(faces), "corners": [list(map(float, c)) for c in corners]}

    def turned(faces, corners):
        return {k: [rotate(t) for t in v] for k, v in faces.items()}, rotate(corners)

    ell = [(0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2)]
    slot = [(0, 0), (1, 0), (1, 0.45), (2, 0.45), (2, 0), (3, 0)]
    slot += [(3, 1), (2, 1), (2, 0.55), (1, 0.55), (1, 1), (0, 1)]
    cuts = [(0, 1, 2), (0, 2, 9), (0, 9, 10), (0, 10, 11), (2, 3, 8), (2, 8, 9), (5, 6, 7), (5, 7, 8), (5, 8, 3), (5, 3, 4)]
    add("slot", *prism(slot, cuts, 0.5))
    faces, corners = box((-1, -1, -1), (1.7, 1, 1))
    faces["ball1"] = inside_out(ball(np.array([0, 0, 0]), 0.3, 10))
    faces["ball2"] = inside_out(ball(np.array([0.7, 0, 0]), 0.3, 10))
    add("balls", faces, corners)
    faces, corners = turned(*prism(ell, [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5)], 1.0))
    add("ell", faces, corners)
    add("ell_one_wall", {"walls": [t for f in faces.values() for t in f]}, corners)
    wedge = [(0, 0), (2, 0), (0.6, 0.7)]
    add("wedge", *turned(*prism(wedge, [(0, 1, 2)], 1.0)))
    add("pipe", {k: [rotate(t) for t in v] for k, v in pipe(0.5, 3.0).items()})
    halves = pipe(0.5, 3.0)
    wall = halves.pop("wall")
    halves["wall_a"] = [t for t in wall if sum(p[2] for p in t) < 4.5]
    halves["wall_b"] = [t for t in wall if sum(p[2] for p in t) >= 4.5]
    add("pipe_halves", {k: [rotate(t) for t in v] for k, v in halves.items()})
    add("checker", checker())
    add("dented", *dented())
    for name, faces in rounds():
        add(name, {k: [rotate(t) for t in v] for k, v in faces.items()})
    for name, faces in tees():
        add(name, {k: [rotate(t) for t in v] for k, v in faces.items()})
    for name, faces in rows():
        add(name, {k: [rotate(t) for t in v] for k, v in faces.items()})
    add("passage", {k: [rotate(t) for t in v] for k, v in passage().items()})
    add("gyroid", {"walls": list(gyroid())})
    block, core, corners = drilled()
    add("drilled", block, corners)
    add("core", core, corners)
    # The two as one body, and a round tube with the block round it
    add("block_and_core", *box((-1.5, -1.5, 0), (1.5, 1.5, 4)))
    tube = pipe(0.5, 3.0)
    ends = [np.array([t for t in f]) for f in tube.values()]
    low = min(float(np.min(np.array(f)[..., 2])) for f in ends)
    add("tube", {("tube_to_shell" if k == "wall" else k): f for k, f in tube.items()})
    # A step of 0.004 over half the top, as a careless CAD model has
    step = [(0, 0), (2, 0), (2, 1.004), (1, 1.004), (1, 1), (0, 1)]
    add("sliver", *turned(*prism(step, [(0, 4, 5), (0, 1, 4), (1, 2, 4), (2, 3, 4)], 1.0)))
    add("shell_and_tube", *box((-1.0, -1.0, low), (1.0, 1.0, low + 3.0)))
    for name, faces in touching().items():
        add(name, faces)
    # A box round a plate and round a blade with a sharp edge, both thinner than the cells, and
    # round a block
    outer = [t for f in box((-0.7, -0.7, -0.7), (0.7, 0.7, 0.7))[0].values() for t in f]
    thin = [(-0.4, -0.025), (0.4, -0.025), (0.4, 0.025), (-0.4, 0.025)]
    sharp = [(-0.4, -0.06), (0.4, 0.0), (-0.4, 0.06)]
    block = [(-0.4, -0.3), (0.4, -0.3), (0.4, 0.3), (-0.4, 0.3)]
    for name, outline in (("plate", thin), ("blade", sharp), ("block", block)):
        inner, corners = prism(outline, [(0, i, i + 1) for i in range(1, len(outline) - 1)], 0.6)
        shift = np.array([0, 0, -0.3])
        walls = inside_out([rotate(np.array(t) + shift) for f in inner.values() for t in f])
        add(f"{name}_in_box", {"outer": outer, "thin": walls}, rotate(np.array(corners) + shift))
        t = np.array(walls)
        area = np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1).sum() / 2
        facts[f"{name}_in_box"]["area"] = float(area)
    (folder / "parts.json").write_text(json.dumps(facts, indent=1))
    for name, f in facts.items():
        print(name, "volume %.6f" % f["volume"], len(f["corners"]), "corners")


if __name__ == "__main__":
    main(sys.argv[1])
