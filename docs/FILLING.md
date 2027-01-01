# Filling from a surface mesh

`cartesianMesh`, `tetMesh` and `pMesh` start from a grid and fit it to the part. `stokesmesh fill` goes the other way: you
make a surface mesh, look at it, and the volume is filled from exactly that.

```bash
stokesmesh surface-remesh part.stl -o surface.stl --length 0.01 --on blade 0.004   # even triangles, finer on one solid
stokesmesh surface-check surface.stl                                              # closed? crossings, folds, worst triangle
stokesmesh fill . --surface surface.stl --with poly-hexcore --walls wall,blade --layers 8 --first 1e-4 --ratio 1.2
checkMesh
```

Solids of the STL become patches. Those in `--walls` are of type `wall`, those
in `--symmetry` of type `symmetry`. `--only-surface` writes the surface mesh as a mesh of one cell, to look at in ParaView.

| `--with` | Cells |
|---|---|
| `tetrahedra` | tetrahedra, prisms in the layers |
| `hexcore` | cubes inside, tetrahedra between them and the surface |
| `polyhedra` | polyhedra, polygons on the surface: about a quarter as many cells as tetrahedra |
| `poly-hexcore` | cubes inside, polyhedra between them and the surface |
| `hexahedra` | hexahedra on the walls, cubes inside, tetrahedra between the two |

- **Layers.** `--layers n --first h1` with `--ratio r` or `--thickness t`. They slide along the solids that are not walls,
  so an inlet does not have to be flat. Where there is no room they get thinner, and in the tip of a wedge they run out.
  Where a wall goes on just as flat as a solid without layers they run out before it, and the last cells on the wall are
  large: the output says so. Give that solid layers as well, also when the flow slips along it. With `--strict` there is
  no mesh then but an error, for scripts whose output nobody reads.
- **All walls but some.** `--walls-except inlet,outlet` in place of `--walls`: every other solid is a wall with layers, so
  none is forgotten. The output lists which have layers and which have not. Solids of `--symmetry`, `--bare`, `--square`
  and `--same-sides` have none either and need not be named again.
- **Cubes.** `--largest` is their size far from the walls, `--growth` how fast they get there, `--rows` how many other cells
  lie between them and the walls.
- **The surface.** Tetrahedra and `hexcore` have your triangles on the outside, one for one. Polygons have their corners on
  the curve through them.
- **Repairs.** Points are moved, and tiny cells joined with a neighbour, where a cell misses the targets below. `--as-made`
  leaves that out.
  Flat tetrahedra with all corners on walls, where no point can move, are taken out with a few round them and the hole is
  filled from a new point inside it.
  Of polyhedra, a cell that others went into and that then fails the mesh check is cut in two again, along edges it has.
  Where faces of the layers stay too skewed, at thin edges mostly, there are no layers at those few points and the whole is
  filled again, up to three times. The log says so, and the best mesh is kept.

## What makes the tetrahedra

The space between the layers, or the cubes, and the surface is filled with tetrahedra, from which the polyhedra are made as
well. `--filler` says by what:

| `--filler` | |
|---|---|
| `automatic` | [Gmsh](https://gmsh.info), and our own way where Gmsh is missing or fails. The log says when |
| `gmsh` | Gmsh alone, 4.12 or later: on the PATH (`apt install gmsh`), or in a folder `gmsh` further up from `stokesmesh` itself, where FoamWin has it. It runs as a program of its own |
| `own` | our own way, without Gmsh |

Both leave your triangles as they are. Our own decides every question of which side a point is on in whole numbers, without
rounding, and the cells have to add up exactly to the space they fill; if they do not there is an error and no mesh. It uses
all cores, and the mesh is the same for any number of them. It is meant for a surface mesh, with even triangles: the long
slivers of a raw STL file are for `surface-remesh` first. A box that cubes go up to (`--square`) and that the body stands on
still needs Gmsh for the ground; without it the cubes stop short of the sides.

How it works: points inside on a graded lattice (Labelle and Shewchuk, *Isosurface stuffing*, 2007), Delaunay tetrahedra in
blocks side by side (Bowyer 1981; Watson 1981; Funke and Sanders, *Parallel d-D Delaunay triangulations*, 2017) with ties
broken as by Devillers and Teillaud (*Perturbations for Delaunay and weighted Delaunay 3D triangulations*, 2011), the triangles
that are not among them put back by filling the small pockets round them anew (Liu, Chen and Chen, *Small polyhedron
reconnection*, 2007; Marot, Verhetsel and Remacle, *Reviving the search for optimal tetrahedralizations*, 2019), and the worst
cells made better one by one (Freitag and Ollivier-Gooch, 1997; Klingner and Shewchuk, 2007).

## Quality targets

A mesh can pass `checkMesh` and still have cells that slow a solver down. So the repairs aim at what finite-volume solvers ask for
in general, a little inside each limit, and the log ends with how the mesh stands against it:

```
  non-orthogonality            highest 72.676, 1 of the faces over 70
  skewness                     highest 3.499, none of the faces over 4
  orthogonal quality           lowest 0.093, 1 of the cells under 0.1
  volume ratio                 highest 50.000, none of the faces over 100
  face flatness                lowest 0.612, none of the faces under 0.5
```

| Target | What it is | Asked for | Repaired from | To change it |
|---|---|--:|--:|---|
| non-orthogonality | the angle between a face's normal and the line between its two cells, in degrees | 70 | 65 | `--non-orthogonality` |
| skewness | how far that line misses the middle of the face, as `checkMesh` has it | 4 | 3.5 | `--skewness` |
| orthogonal quality | the smallest cosine between a face's normal and the lines to it and through it from the cell; one is the best | 0.1 | 0.15 | `--orthogonal-quality` |
| volume ratio | the larger of two neighbours over the smaller | 100 | 50 | `--volume-ratio` |
| face flatness | the net area of a face over that of its surface: one is flat, a face that winds up and down has less | 0.5 | 0.8 | `--flatness` |

The first two come first: at the tip of a wedge or in a crease there may be no room for all five, and a few cells stay under the
last three. `checkMesh` does not fail a mesh for the last three.

**`cartesianMesh`, `cartesian2DMesh`, `tetMesh` and `pMesh` end with the same lines.** They take a tenth of a second for half a million
cells. When something misses a target and you ran the mesher yourself, it asks:

```
Keep this mesh? [Enter] keep it, [i] improve it, [w] where the worst places are:
```

After `i` the five lines come again, and so does the question, now with `b` for the mesh before. A round is kept only if it made the
mesh better, and takes two minutes at most (`--minutes`). The mesh is on the disk before the first question, and without an answer
within a minute it stays as it is. There is no question in a script, a log, a pipe or an MPI run, nor for a two-dimensional
mesh; `--yes` for `fill`, and `STOKESMESH_ASK=no` for all of them, turn it off at a terminal too. `--tries 3` does the same rounds
without asking, for `fill` and for `improve` after any mesher.

`improve` aims at the same, for a mesh from any mesher, and `quality --json` has
the counts under `targets`.

## Hexahedra from the walls

```bash
stokesmesh surface-remesh part.stl -o surface.stl --length 0.01 --quads
stokesmesh fill . --surface surface.stl --with hexahedra --walls wall --layers 6 --first 0.002 --ratio 1.3
```

`--quads` lines the triangles up with the part's edges, so that nearly all go together in pairs as squares, and has one
length everywhere. `fill` grows a hexahedron from each square, and two prisms where a corner would bend it. Without
`--layers` there are three rows as high as the squares are wide.

It is not a replacement for `cartesianMesh`, which cuts its hexahedra from a grid. Six layers, the same cell size, on Linux:

| | Hexahedra of all cells | Volume off by | `checkMesh` |
|---|---|---|---|
| Pipe, `fill --with hexahedra` | 34 % | -0.4 % | passes |
| Pipe, `cartesianMesh` | 99 % | -0.3 % | passes |
| Elbow, `fill --with hexahedra` | 39 % | -0.01 % | passes |
| Elbow, `cartesianMesh`, then `improve` | 91 % | -1.2 % | 3 faces the wrong way round |

Take it where cells should stand square on curved walls and the part's shape has to be kept. Not for several bodies: the
body behind a wall cannot have the same squares.

## Other layers on each wall

`--layers`, `--first` and `--ratio` are for all the `--walls`. `--layers-on walls count first ratio`, as often as you like,
gives some walls their own; those named there need not be among the `--walls`:

```bash
stokesmesh fill . --surface surface.stl --with polyhedra --layers-on wing,tail 20 1e-5 1.2 --layers-on ground 4 2e-3 1.2
```

Where two such walls meet, both have the fewest of the two there. From point to point the number grows by one, and the heights
go over from one wall's to the other's, until each wall has its own. A wall with 16 layers more than its neighbour has all of
them from the seventeenth point on. A layer that ends is a wedge beside a whole cell: with very thin layers the faces between
those two can be slanted, so let the numbers differ by no more than you need.

## Narrow faces

The edge of a thin part is often a narrow flat face between two sharp edges. With one length everywhere it gets one
triangle from edge to edge, and the flow that meets it has a single value for all of it: the pressure on it can
come out too high. `--across 3` for `surface-remesh` and `fill-bodies` finds such faces by
itself, measures straight across them, and makes the triangles there short enough for three side by side. The length grows
away from them by `--growth`. `--shortest` holds. With `fill-bodies` only the walls between bodies count. To see whether three
are enough, compare with a mesh that has five.

## Walls close together

A flat triangle cuts off a little of a curved wall. Where another wall is closer than that, as a shaft in its bearing, the
two would pass through each other. `surface-remesh` makes the triangles of both shorter there by itself, where they run side by side, until they cut off no
more than a quarter of the gap. `--clearance 0.1` keeps closer to the curve, `--clearance 0` leaves the length alone, and `--shortest`
still holds.

That gives a valid mesh with one cell across the gap, much wider than it is thick. For the flow in a thin film, structured
cells are better and quicker. A gap between two round walls, in the middle or off it, is one command:

```bash
stokesmesh blocks . --surface gap.stl --size 0.008 --along 0.05 --first 2e-4 --walls shaft,bearing
```

## Smaller cells where you want them

`--finer place size`, as often as you like, for the wake behind a body or a gap to look into:

```bash
P="--finer cone:0.6,0,0,4.4,0,0,0.5,0.9 0.16 --finer near:body,0.4 0.16"
stokesmesh surface-remesh a.stl -o surface.stl --length 0.8 --on body 0.12 $P
stokesmesh fill . --surface surface.stl --with poly-hexcore --largest 0.8 $P
```

| Place | |
|---|---|
| `box:x0,y0,z0,x1,y1,z1` | between two corners |
| `ball:x,y,z,r` | round a point |
| `cylinder:x0,y0,z0,x1,y1,z1,r` | round the line between two points |
| `cone:x0,y0,z0,x1,y1,z1,r0,r1` | the same with a radius at each end |
| `near:solid,distance` | up to this far from a solid |

Cells there are no larger than `size`, and grow with the distance from it at `--growth`. The largest cube is made a doubling
of the smallest size, so cubes come out at that size and not at half of it. Give `surface-remesh` the same places: where they
reach the surface, its triangles set how small the cells next to it can be. With layers, the layers keep their own heights.
`fill-bodies` takes the option too, for the surface and all the bodies at once.

## One passage of many

A blade passage, or any other part that repeats, is meshed once, and its two sides become a periodic pair. For that they need
the same faces, and `--same-sides` gives them those, whether one side is the other turned about an axis or moved along a line:

```bash
S="--same-sides periodic_1,periodic_2"
stokesmesh surface-remesh passage.stl -o surface.stl --length 0.003 --on blade 0.001 $S
stokesmesh fill . --surface surface.stl --with poly-hexcore --walls hub,shroud,blade --layers 5 --first 3e-5 $S
stokesmesh pair-sides . --patches periodic_1,periodic_2
```

The second side becomes a copy of the first, and whatever happens to one happens to the other in the same step: every edge
that is split, every point that moves, and the layers that end on them. Sides may be curved and lean, and need not have the
same triangles to begin with, but their outlines have to agree. How one lies to the other is found from those. They may not
touch, so not for a wedge that reaches its axis, and not with `--with hexahedra`. `improve` and `multiply` keep a pair a pair.

`tutorials/rotor37` has such a passage. Its surface has gaps of up to 0.1 mm, which `surface-clean` closes first:

```bash
stokesmesh surface-clean constant/triSurface/Rotor37_cfmesh.stl -o clean.stl --merge 1.2e-4 --holes 3e-4
stokesmesh surface-remesh clean.stl -o surface.stl --length 0.0015 --bend 12 --shortest 0.0002 \
    --on blade_1 0.0005 --on blade_2 0.0005 --on blade_3 0.0005 --on blade_4 0.0005 $S
stokesmesh fill . --surface surface.stl --with hexcore --walls hub,shroud,blade_1,blade_2,blade_3,blade_4 \
    --layers 5 --first 3e-5 $S
```

Both of these pass `checkMesh` as a periodic pair, on four cores of an Intel N95. The surface mesh takes another 26 s:

| Rotor 37 | Cells | Time | Largest angle | Largest skewness |
|---|---|---|---|---|
| `--with hexcore` | 1.82 million | 12 s | 65.6 | 3.50 |
| `--with poly-hexcore` | 0.77 million | 27 s | 81.9 | 3.50 |

Make the triangles smaller than the blade is thick at its edges. With 1.5 mm on the blades, polyhedra kept one or two bad faces
at the trailing edge.

## Where polyhedra do not fit

A polyhedron takes in all that is round one point of the surface. At a spike, a thin edge or a crease of a detailed shape it can
come out turned over. `fill` looks for that. Such points get no polyhedron: the tetrahedra there stay, and the prisms in the layers
below them, joined face to face with the polyhedra beside them. The log says how many points that is:

```
3952 points without a polyhedron: tetrahedra and prisms round them
```

On a smooth part there are none. On OpenFOAM's motorbike it is one in seven points of its surface, and the mesh passes `checkMesh`.

## A large box of air or water

For the flow round a body far from any wall, name the box's sides:

```bash
stokesmesh fill . --surface surface.stl --with poly-hexcore --walls body --layers 8 --first 1e-4 --square inlet,outlet,sides
```

The cubes then go right up to the box, instead of ending a few rows before it, and only the space round the body is filled
with anything else. The box has to be square to the axes, whole (a body may stand on one of its sides, but not touch an edge of it)
and have one name at most on each of its six sides. Its own triangles are not used, so they may be as large as you like. The
cubes are stretched by a few per cent where that makes a whole number of them fit. When the body is too near a side, the box
is filled the usual way and the output says so.

A ball in a box of 16 x 8 x 8 times its width, cells on the ball an eighth of those far out, on four cores of an Intel N95,
the surface mesh included ([`tests/scale.py`](../tests/scale.py)). All pass `checkMesh`:

| | Cells | Time | Memory | Largest angle | Average |
|---|---|---|---|---|---|
| `fill --with hexcore --square` | 3.87 million | 24 s | 2.5 GB | 65 | 7.5 |
| `fill --with poly-hexcore --square` | 3.96 million | 36 s | 2.7 GB | 58 | 3.9 |
| `cartesianMesh` | 3.89 million | 137 s | 3.6 GB | 22 | 2.8 |

Gmsh's own memory is not in it. `cartesianMesh` keeps the squarer cells beside the body.

## A mesh put into another

Mesh a body once, in a small volume of its own, and put it into a mesh of everything round it:

```bash
stokesmesh insert tunnel --mesh wing --outer outside --turn 0,1,0 5 --by 1.2,0,0.1 -o tunnel_5deg
stokesmesh insert tunnel_5deg --mesh wing --outer outside --by 3,0,0           # and a second one behind it
```

The tunnel's cells there are taken out with some room round them (`--room`, in cells), and the gap up to `outside` is filled
with tetrahedra. All other cells of both meshes stay as they are, the body's layers among them. This is what overset meshes are
used for, for solvers that have no interpolation between meshes: the result is one mesh whose faces all match. `outside` has to
be the whole outside of the body's volume, and it needs a cell or two of the tunnel's mesh between it and every wall. Make the two
about equally fine where they meet. `--zone` names the body's cells. Nothing moves while a solver runs: for another place, put the
body in again.

## Several bodies

Bodies that touch are filled together, each into its own region, and the walls between them have the same faces on both
sides:

```bash
stokesmesh fill-bodies . --regions water,pipe --length 0.01 --with polyhedra --walls water_to_pipe --layers 5 --first 2e-4
```

- **Input.** Each body's closed surface is `constant/geometry/body_<name>.stl`. Where it touches another one its solid is
  named `<name>_to_<other>`. The two bodies' own triangles need not agree there; the outlines have to, to a tenth of
  `--length`. In the options a solid is meant on every body that has it; `body/solid` means one.
- **How.** The surfaces are joined first, with one sheet where two bodies touch, and made even as one. Every body is filled
  from that.
- **Layers** grow inside the bodies that have one of the `--walls`, from either side of a shared wall or from both. Beside a
  shared wall that has none they run out, because its triangles belong to the neighbour too. `--walls-except` takes bodies
  as well: `--walls-except inlet,outlet,metal` gives layers to all walls of the fluids and none to the inside of the metal.
- **Output.** `constant/<name>/polyMesh` for each, with `mappedWall` between them, and the whole mesh in
  `constant/polyMesh` to look at. `stokesmesh check . --regions-apart` checks that one with the shared walls as walls:
  the angle between a thin layer and the large solid cell behind it means nothing to a solver that couples the two.
- **For Fluent** `stokesmesh export . --fluent mesh.msh` writes the whole mesh as one, with the same points and faces on both sides
  of a shared wall. Every body is a cell zone of its own name, fluid or solid (`--solids a,b` says which, otherwise those called
  solid or metal are). A shared wall keeps its name, and Fluent makes it a coupled wall when it reads the file. A patch on several
  bodies becomes `patch-body` for each. Fluent takes lengths as metres: scale the mesh there if yours are in something else,
  with `/mesh/scale 0.001 0.001 0.001` for mm, and look at the extents in `/mesh/check`.

## The mesh check

`stokesmesh check` first says what `checkMesh` says, and then goes on:

```
Checking what flow solvers ask for...
    Volumes from the solver's centres OK.
    Face handedness OK.
    Face flatness 0.612 at the least OK.
    No face twice OK.
    Wall distance 1.2031e-04 at the least OK.
    Minimum orthogonal quality = 1.03214e-01, cell 48211 in water at (0.012000 0.003100 0.000400)
    Maximum cell squish index = 8.96786e-01
    Maximum aspect ratio = 6.12044e+01, cell 1377 in water at (0.000100 0.004000 0.002000)
    Smallest volume over that of a neighbour = 2.11310e-02, cell 902 in water at (0.007000 0.001200 0.003300)
```

| Line | What fails it, or what it is |
|---|---|
| Volumes | a cell without a volume, or a negative one, by the centres a solver uses |
| Face handedness | a face that a cell on one of its sides sees from behind |
| Face flatness | nothing: faces under 0.5 are counted |
| No face twice | two faces inside the mesh with the same corners |
| Wall distance | a cell whose middle is not in front of its wall |
| Orthogonal quality, squish | the smallest cosine as in the table above, and one minus that. Tetrahedra, pyramids and prisms are rated by their corners too, but not among polyhedra |
| Aspect ratio | of a cell, the farthest over the nearest of its corners and of its faces' planes, from its middle |

A solver takes the middle of a face by the whole areas of its triangles, and those that are folded over count against the
others. `checkMesh` takes it by the part of each that looks the way the face does. On a flat face the two are the same. On one
that winds up and down they are not, so a mesh can pass `checkMesh` and be refused by a solver. A cell's middle is found from the
mean of its points, not from that of its faces. On two meshes of a made-up part, fins between two plates in 183,000 polyhedra,
the lowest quality is Fluent 2025 R2's to all six digits it prints. Nobody else has checked that yet. `--checkmesh-only` leaves this part out.

## Which one

Polyhedra, unless something speaks against them. In a slow flow through a pipe they gave the friction to 0.1 % at 7,500 and at
41,000 cells. Tetrahedra gave 9 to 11 % too much at every size, and those of Gmsh's usual method 4.5 %: OpenFOAM's gradients
are not exact on cells whose neighbours lie off to one side, and finer cells do not help.

## How fast

A pipe with eight layers on four cores of an Intel N95, the surface mesh included. All of these pass `checkMesh`:

| | Cells | Time |
|---|---|---|
| `fill --with tetrahedra` | 2.32 million | 20 s |
| `fill --with hexcore` | 0.99 million | 16 s |
| `fill --with polyhedra` | 0.59 million | 21 s |
| `fill --with poly-hexcore` | 0.44 million | 17 s |
| `tetMesh` | 3.76 million | 91 s |
| `pMesh` | 0.68 million | 34 s |
| `cartesianMesh` | 0.41 million | 16 s |

## What it cannot do yet

- No thin walls inside a body: `stokesmesh baffles` can add them afterwards.
- A surface that touches itself along an edge can be filled, but not with layers.
- Lattices with walls a few cells thick can keep a few badly shaped cells.

## Where the methods come from

HXT, Gmsh's parallel mesher: Marot, Pellerin and Remacle, 2019. Layers: Garimella and Shephard, 2000. Curved polygons:
Boubekeur and Alexa, 2008.
