# Settings StokesMesh adds to `meshDict`

Everything cfMesh's own user guide describes still works, and [MESHDICT.md](MESHDICT.md) lists all of it. This page has what is new. Each setting has a test in
[tests/run_features.py](../tests/run_features.py) that measures it in a finished mesh.

## Layers

In `boundaryLayers`, for all patches, or in `patchBoundaryLayers { "name" { ... } }` for some of them.

| Setting | What it does |
|---|---|
| `firstLayerThickness 0.0001;` | Height of the cell at the wall |
| `firstLayerAspectRatio 50;` | The same, as the wall cell's width over its height |
| `totalThickness 0.004;` | Height of all layers together |
| `thicknessRatio 1.2;` | Growth from one layer to the next. Worked out when the first height and the total are both given |
| `nOuterLayers 3;` `outerThicknessRatio 1.6;` | Another growth for the outer layers; `automatic` fills the row of cells they are cut from |
| `keepFirstLayerThickness yes;` | Where the layers do not fit, leave the outer ones out instead of squeezing them all |
| `exactFirstLayerThickness yes;` | Keep the first height everywhere it can be kept, see below |
| `maxLayerStep 1;` | By how many layers neighbouring wall cells may differ |
| `layerExitAngle 50;` | No layers where two walls meet at a narrower angle, in degrees |

They count for one patch in `patchBoundaryLayers`, or for all walls straight in `boundaryLayers`.

These need one process with threads; they are refused when meshing over MPI. They are read by the default layer method
only, not by `legacyEnhanced` or `constraintPlanner`.

### The first height exactly

The layers are cut from one row of cells, about half a cell high. `maxFirstLayerThickness` is only an upper limit, and
`firstLayerThickness` is squeezed where the row is too low. With `exactFirstLayerThickness yes;` beside
`firstLayerThickness` or `firstLayerAspectRatio`

1. the row is made as high as all layers together, and the cells above it move over, as far as they stay good;
2. where that is not enough the layers grow less, down to equal heights;
3. where that is not enough either the outer ones are left out. Two always stay, squeezed if they have to be.

The log says at how many wall points the row was too low before and after. Layers together higher than about one cell seldom fit
everywhere: ask for fewer, or for larger cells at the wall. Where walls meet at a sharp edge the height next to the edge
is less exact.

### Where layers do not fit

The layers are cut from one row of cells on the wall. In a crack, behind a thin edge or on a rough scanned surface that row can be
squeezed so much that slices of it would fold or fail `checkMesh`. The meshers look for that after cutting, put the row back whole
at those places and cut again:

```
Layers folded or badly skewed at 913 faces: again, with whole cells there
One whole cell instead of layers at 1115 of 77346 faces of the boundary
```

Nothing has to be set for it. On most parts there are none. On a car wrapped from its CAD model it was 2 % of the walls.
`stokesmesh layers-seen .` shows how much of each wall has layers. Smaller cells there bring them back. When meshing over MPI the
layers stay as they were cut.

### Smoothing the layers

cfMesh evens out the layers' thickness (`optimiseLayer 1;`), then undoes all of it if the worst skewness of the mesh
rose at all, even from 0.97 to 0.98. Say in `optimisationParameters { ... }` how much you accept:

| Setting | What it does |
|---|---|
| `allowedSkewness 2;` | Keep the smoothing while no face is more skewed than this. Unset: no rise is accepted |
| `allowedNonOrthogonality 65;` | The same for the largest angle, in degrees. Unset: not looked at |

With them `relThicknessTol` (how much the thickness may change over a distance) and `featureSizeFactor` (how much of a
narrow place the layers may take) have an effect on most parts. The mesh is checked before the layers are cut, so look
at the finished one too. The log says `Boundary layer optimisation accepted` or `rejected`.

### Walls with different numbers of layers

Where two walls meet smoothly, cfMesh gives both the larger number. `allowDiscontinuity yes;` on each wall keeps each
its own. A wall without layers that goes on smoothly from one with layers gets one row of whole cells, so that the
layers can end there.

## Parts that touch themselves

Two pieces that touch along an edge or at a corner are joined by the cells there. `checkForGluedMesh yes;` with
`keepCellsIntersectingBoundary yes;` opens the place instead.

## Cell sizes from the shape

```
automaticSizing
{
    minCellSize          0.001;   // required: no cell gets smaller
    curvatureAngle       15;      // degrees the wall may turn per cell
    cellsAcrossGaps      4;       // cells between facing walls
    cellsBetweenParts    6;       // the same between separate closed parts
    largestGap           0.05;    // wider gaps are left alone
    stickyDistance       1e-5;    // narrower ones count as closed
    cellsPerTriangleEdge 1;       // follow the size of the surface's triangles
    cellsBetweenLevels   2;       // rows of each size before the next
    sizesFrom            "file";  // a list of (x y z size), for instance from a solution

    patches
    {
        "fin.*" { cellsAcrossGaps 8; }
        inlet   { fixedSize yes; }    // only sizes set by hand count here
    }
}
```

Cell sizes halve from `maxCellSize`, so a cell can be up to twice as small as asked for.

## Cell sizes in a place

`objectRefinements` also takes a box whose ends differ in size, and `surfaceMeshRefinement` can fill a closed surface:

```
objectRefinements
{
    wake { type taperedBox; cellSize 0.01; p0 (0 0 0); p1 (1 0 0); side (0 1 0); size0 (0.1 0.1); size1 (0.4 0.3); }
}
surfaceMeshRefinement
{
    zone { surfaceFile "zone.stl"; cellSize 0.01; refineInside yes; }
}
```

## Thinner cells next to a plane

```
anisotropicSources
{
    slab
    {
        type            gradedPlane;
        origin          (0 0 0);
        normal          (0 0 1);
        scalingFactor   0.25;     // thickness next to the plane, over full size
        scalingDistance 0.02;     // how far that thickness is kept
        gradingDistance 0.1;      // over which it returns to full size
        bothSides       yes;
    }
}
```

## Swept meshes

A body whose outline is the same all the way through, straight or tilted, can be meshed in the plane and carried along:

```bash
stokesmesh sweep-prepare constant/part.stl -o constant/ribbon.stl --size 0.05     # finds the direction
cartesian2DMesh                                                                   # surfaceFile "constant/ribbon.stl";
stokesmesh sweep-finish . --surface constant/part.stl --layers 40 --ratio 1.1 --both-ends
```

`--thin` sweeps the short way, for a few layers through a plate. Layers on the sides go into `meshDict` as usual. A corner
inside one patch is cut off unless it is marked: run `surfaceFeatureEdges` on the ribbon and mesh the `.fms` file.

**In two dimensions:** `sweep-prepare ... --direction 0,0,1` and `sweep-finish ... --layers 1 --flat frontAndBack` give one cell
through the body between `empty` sides. Several bodies between the same two planes can be meshed this way and coupled.

## Structured blocks

```bash
stokesmesh blocks . --surface constant/part.stl --size 0.002 --first 0.0001 --ratio 1.2 --walls walls,plate
```

All hexahedra, straight from the surface and without a `meshDict`. Four kinds of body are taken:

- **every face square to three directions**, turned or not: ducts, enclosures, heat sinks. The shape is met exactly. A block
  inside becomes a zone of regular cells with `--zones filter=constant/filter.stl`, as many as wanted;
- **one outline carried all the way through**: with four corners, straight or bent; round or oval, which gets a square core in a
  ring; or a ring between two outlines, whose hole may be off the middle;
- **outlines one inside another along an axis**: stepped shafts, orifice plates, flanges, a pipe or duct that opens into a
  wider one. The smallest is round or has four corners. A stack of round plates is one such body, with each plate a zone;
  the plates then have the same faces where they touch;
- **round pipes that meet**: a straight round pipe with one or more round branches, such as a tee, a lateral, a cross or a
  header. Each has a square core, and one ring of cells with the layers goes from the pipe on into its branches. A branch
  may be as wide as the pipe and lean by up to 45 degrees. Refused are axes that do not meet, branches that are not at
  right angles round the pipe, one too near an end or another, and two opposite ones wider than 0.86 of the pipe or of
  very different widths. A blend where they meet is refused too: the swept and free types take all of these.

`--first` is the height of the first cell at the walls and `--ratio` how the next ones grow, up to `--size`. `--along` is the
longest cell along a carried body. Anything else is refused with the reason, and the swept or free types take it.

## Several bodies at the same time

```bash
stokesmesh bodies . --body water cartesianMesh --body block tetMesh --cores 8 --mark 30 --improve 65 3.5
stokesmesh couple . --regions water,block
```

Each body is meshed in a folder of its own from `system/<name>/meshDict` and `constant/geometry/body_<name>.stl`, as many at
once as there are cores, and the cores left over are threads for each. The dictionary's `surfaceFile` is
`constant/geometry/domain.stl`, or `domain.fms` with `--mark`, which marks edges sharper than that many degrees. Every
program's output is in `log.<name>_<program>`. If one body fails the others are still made, and the reason is printed.

## Sharp edges

```bash
surfaceFeatureEdges part.stl part.fms -angle 30                        # every edge sharper than 30 degrees
surfaceFeatureEdges part.stl part.fms -angle 30 -shortest 0.004        # but no group of joined edges shorter than this
surfaceFeatureEdges part.stl part.fms -angle 30 -smooth casting,blade  # nor any inside these patches
```

A scanned or cast surface has places as sharp as a corner that are none, and cells forced onto them are poor: ten bumps on
a flat face took the worst non-orthogonality of a tetrahedral mesh from 42 to 86 degrees. Edges between two patches always
stay.

## Lines of your own

```bash
surfaceFeatureEdges part.stl part.fms -angle 30 -lines weld.txt
```

Cells end on sharp edges and on borders between patches. For a weld, a trip wire or the edge of a coating on a smooth surface,
draw the line: a point `x y z` in every row, an empty row between two lines, notes after a `#`. The triangles are cut along it
and the new edges are marked, so `cartesianMesh`, `tetMesh` and `pMesh` put points all along it. The patch stays one patch.

- A line has to divide the patch: from edge to edge, or closed, with its first point again at the end. The output names every
  end that stops in the middle, where cells do not follow.
- Points may lie a little off the surface, up to a hundredth of the part's size. Round a pipe, draw eight points or more.

## Tiny details

```bash
stokesmesh surface-pinch part.stl -o part.stl --size 0.0002
```

Closes up edges, steps and slivers smaller than the size and leaves the rest where it is; nothing moves further than the size.
A move after which the surface would pass through itself or wrinkle is not made, so a few small edges can stay; it says how many.

Before `fill`, use it twice: on the part, and on what `surface-remesh` made of it, with a quarter of its `--length`. On a made-up
heat exchanger block with steps of 0.008 to 0.12 mm and a `--length` of 0.4 mm, 17 to 22 inside-out faces became none, and
`fill` took 22 to 50 s instead of 4 to 7 minutes.
Gaps between separate pieces are for `surface-wrap`.

## A leaky part in a large room

```bash
stokesmesh surface-wrap all.stl -o wrap.stl --size 0.6 --on motorBike 0.01 --inside 3,3,0.43
stokesmesh surface-remesh wrap.stl -o even.stl --length 0.6 --on motorBike 0.02 --shortest 0.01
stokesmesh surface-pinch even.stl -o even.stl --size 0.003
```

`all.stl` holds the vehicle, however open or overlapping its parts, and the box round it. `--on` wraps the one finely and
leaves the box coarse; `--growth` says how fast the size grows in between. The result is closed and does not cross itself.
Solids that the wrap does not follow are named: they lie inside another part, or `--gap` closed the way to them.

A baffle drawn as a single sheet has the same fluid on both sides, and a wrap passes it by. Give it a thickness of two to three
times the size there:

```bash
stokesmesh surface-wrap vessel.stl -o wrap.stl --size 0.004 --on baffles 0.002 --sheet baffles 0.005 --inside 0.15,0.1,0.5
```

## Cells along a tilted face

```bash
stokesmesh surface-align part.stl -o aligned.stl --patch floor      # mesh aligned.stl instead of part.stl
stokesmesh align-back . --surface aligned.stl                       # and turn the mesh to where the part was
```

`cartesianMesh` cuts its cells from a grid along x, y and z, so a tilted part is cut at a slant. This turns the part so that a
flat patch and its longest side lie along the grid. Boxes and other sizes given by coordinates in `meshDict` are not turned.

## Fitting to the surface

```cpp
surfaceFitting
{
    passes       3;    // smoothed moves towards the surface before the last one onto it
    step         0.5;  // share of the way in each of them
    largestMove  0.3;  // and no further than this share of a cell
    smoothing    5;    // rounds of smoothing once on the surface
}
```

For the 3D meshers; `cartesian2DMesh` reads `passes` and `step`. Every entry may be left out. The usual settings are good for
most parts: on a dented test part these changed the worst angles by less than a degree.

## The way layers are made

`boundaryLayerArchitecture`, **inside `boundaryLayers`**; anywhere else in `meshDict` it is ignored.

- `classicCfMesh`: cfMesh's own layers, the default.
- `legacyEnhanced`: cfMesh-OpenFOAM13's, for blade passages. Used by itself as soon as `boundaryLayers` has an entry that
  only this way reads, as in the Rotor 37 tutorial.
- `constraintPlanner`: that fork's experimental one.

## Corners

`cornerSnapping exact;` (the default) puts a mesh point on every corner. `damped` moves them part of the way, as
cfMesh-OpenFOAM13 did.

## Is it the whole part?

The log ends with the part of the surface's volume that the mesh fills, and warns below 90 % or above 110 %. A passage
narrower than a cell can cut a part in two, and only the larger piece is kept. `cellsAcrossGaps 2;` or
`keepCellsIntersectingBoundary 1;` prevent that.

Below 99 % it also says at how many points of the surface the mesh stops short by more than a cell, and where the
furthest is. The tip of a narrow wedge is the usual place. `keepCellsIntersectingBoundary yes;` fills it: the test
wedge goes from 97.5 % to 100.0 %, with the same good cells. In a lattice with passages one cell wide it brings the
volume from 91.9 % to 99.6 %, but with more skewed faces; there `cellsAcrossGaps 5;` followed by `stokesmesh improve`
passes `checkMesh`. Only `cartesianMesh` knows this setting.

## Making a good mesh better

```bash
stokesmesh improve <case> --whole                 # angles, skewness, bent faces and jumps in size, all of them
stokesmesh improve <case> --small 0.2 --whole     # tiny edges and cells taken out first
```

`improve` alone stops as soon as every face is within the limits. With `--whole` it goes on and moves every point to where
the four measures together are lowest, and prints the mean, the 99th percentile and the worst before and after. Worst
values do not rise, layers and walls stay as they are, and the volume is the same. `--weights` says how much the angle,
skewness, bent faces and jumps in size count, in that order. Cubes that jump in size have a small mean angle already, and
smoothing the jumps raises it by a degree or so; `--weights 1,1,1,0.3` keeps it low there. `--walls-too` lets layers change and points slide along walls.

It does most for polyhedra: without layers the mean angle went from 12.0 to 7.6 degrees and the bent faces to less than
half in 9 seconds, for 5,600 cells on four cores. On tetrahedra it is a tenth. A laminar flow through a pipe and an elbow
took as many iterations as before, or one or two fewer.

`--small` is for transient runs, where the smallest cell sets the time step. An edge goes when it is shorter than that share
of those next to it, and a cell when it is narrower than that share of its neighbours, as long as no face gets worse than the
limits for it. It is not for meshes with named sets of cells.

## Faces `checkMesh` will complain about

The log counts the faces the wrong way round and those with a skewness above 4, and says where the worst is and which
wall it is next to. In this order:

1. `stokesmesh improve <case>` settles most of them.
2. Look at the layers. Where layers end in the middle of a smooth wall, because the next patch has none, give both the
   same, or ask for fewer. The ship hull tutorial had such a strip.
3. Smaller cells at that place, in `objectRefinements`.
