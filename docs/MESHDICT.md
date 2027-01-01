# `system/meshDict`, setting by setting

`cartesianMesh`, `tetMesh`, `pMesh` and `cartesian2DMesh` read one file, `system/meshDict`. This page lists what goes in it.
Settings that StokesMesh adds to cfMesh are only named here and explained in [SETTINGS.md](SETTINGS.md). For the commands of
`stokesmesh`, which do not use this file, see [COMMANDS.md](COMMANDS.md).

The shortest file that works, after the usual `FoamFile` header:

```
surfaceFile  "part.fms";      // closed; from the case folder
maxCellSize  0.02;            // metres, or the unit of the surface
```

One with what most cases need:

```
surfaceFile       "part.fms";
maxCellSize       0.02;
boundaryCellSize  0.01;

localRefinement                     // smaller cells on some patches
{
    "blade.*" { cellSize 0.002; refinementThickness 0.01; }
}

objectRefinements                   // and in some places
{
    wake { type box; cellSize 0.005; centre (0.5 0 0); lengthX 1; lengthY 0.3; lengthZ 0.3; }
}

boundaryLayers
{
    patchBoundaryLayers
    {
        "blade.*" { nLayers 8; thicknessRatio 1.2; firstLayerThickness 1e-5; allowDiscontinuity yes; }
    }
}

renameBoundary                      // types for the solver
{
    defaultType patch;
    newPatchNames
    {
        "blade.*" { newName blades; type wall; }
    }
}
```

Names in quotes are patterns: `"blade.*"` is every patch whose name starts with `blade`. Without quotes it is that one patch.

## The surface and the size of cells

| Setting | Takes | What it does |
|---|---|---|
| `surfaceFile` | file | The closed surface, `.fms`, `.stl` or `.ftr`. Needed. Sharp edges are kept only if they are marked: make an `.fms` with `surfaceFeatureEdges` |
| `maxCellSize` | length | The largest cell. Needed |
| `boundaryCellSize` | length | Cells on every wall |
| `boundaryCellSizeRefinementThickness` | length | How far from the walls that size goes |
| `minCellSize` | length | Splits cells by itself until the shape is resolved, down to this. `automaticSizing` is the finer tool |
| `localRefinement` | patches | Cells on some patches, see below |
| `objectRefinements` | places | Cells in a box, ball, cone or along a line, see below |
| `surfaceMeshRefinement` | surfaces | Cells where another surface runs, see below |
| `edgeMeshRefinement` | edges | Cells along the edges in a file, see below |
| `automaticSizing` | block | Cells by curvature, across gaps, between parts: [Cell sizes from the shape](SETTINGS.md#cell-sizes-from-the-shape) |
| `anisotropicSources` | places | Cells thinner in one direction: [Thinner cells next to a plane](SETTINGS.md#thinner-cells-next-to-a-plane) |

Cell sizes are `maxCellSize` halved any number of times, so a cell can be up to twice as small as you ask, never larger.

Inside `localRefinement`, `surfaceMeshRefinement` and `edgeMeshRefinement` each entry has:

| Setting | Takes | What it does |
|---|---|---|
| `cellSize` | length | The size there |
| `additionalRefinementLevels` | whole number | Or: how many times `maxCellSize` is halved |
| `refinementThickness` | length | How far from the patch, surface or edges it goes |
| `surfaceFile` | file | The surface, in `surfaceMeshRefinement` |
| `refineInside` | yes or no | There too: fill the closed surface with these cells |
| `edgeFile` | file | The edges (`.eMesh`), in `edgeMeshRefinement` |

Entries of `objectRefinements` have `cellSize` or `additionalRefinementLevels`, and a `type` with its shape:

| `type` | Shape |
|---|---|
| `box` | `centre`, `lengthX`, `lengthY`, `lengthZ` |
| `sphere` | `centre`, `radius` |
| `cone` | `p0`, `radius0`, `p1`, `radius1`; the same radius twice makes a cylinder |
| `line` | `p0`, `p1` |
| `taperedBox` | `p0`, `p1`, `side`, `size0`, `size1`: a box whose ends differ in size |

## Layers

In `boundaryLayers { ... }` for all patches, or in `patchBoundaryLayers { "name" { ... } }` inside it for some.

| Setting | Takes | What it does |
|---|---|---|
| `nLayers` | whole number | How many |
| `thicknessRatio` | number | Each over the one before, from the wall |
| `maxFirstLayerThickness` | length | The first is no higher than this |
| `allowDiscontinuity` | yes or no | The patch keeps its own number where it meets another |
| `optimiseLayer` | 0 or 1 | Even out their thickness |
| `untangleLayers` | 0 or 1 | 0 leaves layers alone when the last faults are repaired |
| `optimisationParameters` | block | How: `nSmoothNormals`, `maxNumIterations`, `featureSizeFactor`, `reCalculateNormals`, `relThicknessTol` |
| `firstLayerThickness`, `firstLayerAspectRatio`, `totalThickness`, `nOuterLayers`, `keepFirstLayerThickness`, `exactFirstLayerThickness`, `maxLayerStep`, `layerExitAngle` | | New here: [Layers](SETTINGS.md#layers) |

## Names and types of patches

`renameBoundary { ... }` has:

| Setting | Takes | What it does |
|---|---|---|
| `defaultName` | name | For every patch that is not listed; they become one |
| `defaultType` | type | And their type |
| `newPatchNames` | patches | For each: `newName`, which is needed, and `type` (`wall`, `patch`, `symmetry`, `empty`). Patches with the same new name become one |

A finished mesh takes `stokesmesh rename-patch`, `patch-type` and `merge-patches` as well.

## Which cells are kept

| Setting | Takes | What it does |
|---|---|---|
| `keepCellsIntersectingBoundary` | yes or no | Keep the cells that the surface runs through, for thin places; the default is no |
| `checkForGluedMesh` | yes or no | With it: open places where the kept cells close a gap |
| `keepCellsIntersectingPatches` | patches | Keep them at these patches only |
| `removeCellsIntersectingPatches` | patches | With `keepCellsIntersectingBoundary`: not at these |
| `nonManifoldMeshing` | yes or no | For surfaces with walls inside the fluid, or several regions |
| `enforceGeometryConstraints` | yes or no | Stop where the last faults could be repaired only by leaving the surface, instead of leaving it a little |
| `decomposePolyhedraIntoTetsAndPyrs` | yes or no | `cartesianMesh`: no polyhedra where cell sizes change, for programs that cannot read them |

## Stopping half way

```
workflowControls { stopAfter edgeExtraction; }              // write the mesh as it is then
workflowControls { restartFromLatestStep yes; }             // and go on from there
```

The steps are `templateGeneration`, `surfaceTopology`, `surfaceProjection`, `patchAssignment`, `edgeExtraction`,
`meshOptimisation`, `boundaryLayerGeneration` and `boundaryLayerRefinement`.

## The programs

All take `-case <folder>` and, on several processes, `-parallel`. Threads are set by `OMP_NUM_THREADS`; without it they use
all cores. The same number of threads gives the same mesh every time; another number gives another mesh, as good.

On Linux, threads that wait for the others soon go to sleep, so other programs on the computer do not hold up a mesh. Set
`OMP_WAIT_POLICY` or `GOMP_SPINCOUNT` to choose how they wait yourself.

| Program | What it does |
|---|---|
| `cartesianMesh` | Hexahedra, with polyhedra where sizes change and at the surface |
| `tetMesh` | Tetrahedra |
| `pMesh` | Polyhedra |
| `cartesian2DMesh` | One cell thick, from a ribbon standing along z; `extrudeEdgesInto2DSurface` makes one from edges |
| `preparePar` | Before meshing on several processes: makes the `processor` folders, as many as `system/decomposeParDict` says |
| `generateBoundaryLayers` | Adds the layers of `meshDict` to a mesh that has none |
| `improveMeshQuality` | cfMesh's own repair. `stokesmesh improve` usually does more in less time |
| `improveSymmetryPlanes` | Puts the points of symmetry planes exactly in their plane |

And for surfaces:

| Program | What it does |
|---|---|
| `surfaceFeatureEdges in.stl out.fms -angle 30` | Marks sharp edges, so that cells end on them. Also `-smooth`, `-shortest`, `-lines`: [Sharp edges](SETTINGS.md#sharp-edges) |
| `surfaceToFMS in.stl` | `.fms`, without marking edges |
| `FMSToSurface in.fms out.stl` | And back; `-exportSubsets`, `-exportFeatureEdges` |
| `FMSToVTK in.fms out` | For ParaView, with its patches and edges |
| `checkSurfaceMesh in.stl` | cfMesh's own check. `stokesmesh surface-check` answers as JSON |
| `surfaceGenerateBoundingBox in.stl out.stl` and six distances | A box round the part, for flow outside it |
| `mergeSurfacePatches in.stl newName -patchNames "(a b)"` | Several patches as one |
| `patchesToSubsets`, `subsetToPatch`, `importSurfaceAsSubset`, `copySurfaceParts`, `removeSurfaceFacets` | Parts of a surface by name |
| `scaleSurfaceMesh in.stl out.stl 0.001`, `scaleMesh 0.001` | Millimetres to metres, for a surface or a mesh |

Each prints its arguments with `-help`.

The source reads more names than these. They belong to experiments with single geometries, may change or go, and are best left
out. [CFMESH-OPENFOAM13.md](CFMESH-OPENFOAM13.md) describes the layer methods they come from.
