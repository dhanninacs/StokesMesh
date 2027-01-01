# Your first mesh

From an STL file to a checked mesh in about ten minutes. The part is a pipe with an orifice, in millimetres, from this
repository; the commands are the same for your own.

## Install

**Windows:** install [FoamWin](https://github.com/dhanninacs/foamWin/releases/latest) and open its shell from the Start menu.
Everything is in it. **Linux:** with OpenFOAM 14, [Rust](https://rustup.rs) installed, and [Gmsh](https://gmsh.info) if you like:

```bash
git clone https://github.com/dhanninacs/StokesMesh && cd StokesMesh
source /opt/openfoam14/etc/bashrc
./Allwmake
```

`stokesmesh --help` then lists the commands.

## The part

```bash
mkdir orifice
cd orifice
curl -L -o part.stl https://raw.githubusercontent.com/dhanninacs/StokesMesh/main/tutorials/cartesianMesh/singleOrifice/singleOrifice.stl
```

An STL for a mesh is the skin of the *fluid*, closed, with a name for every part of it: `solid inlet ... endsolid inlet`, then
`solid wall ...`, all in one file. Each solid becomes a patch. CAD programs export one file for each selection; put them behind
each other in one text file, and check that every one has its name in the `solid` line.

## 1. Look at the surface

```bash
stokesmesh surface-check part.stl
```

You want `"closed": true` and no `crossings`. If not, see [When something goes wrong](TROUBLESHOOTING.md).

## 2. Make the triangles even

```bash
stokesmesh surface-remesh part.stl -o surface.stl --length 1 --on orificeRegion_S13 0.3 --on orificeRegion_S14 0.3 --on orificeRegion_S15 0.3
```

`--length` is the size of the cells at the walls, and each `--on` a smaller one for one solid. CAD's long thin triangles are
fine as a start: the shape and its sharp edges stay.

How small? About ten cells across the pipe to begin with, and three or more across the narrowest place.

## 3. Fill it

```bash
stokesmesh fill . --surface surface.stl --with poly-hexcore --walls fixedWalls_S16,fixedWalls_S17,fixedWalls_S18,fixedWalls_S19,orificeRegion_S13,orificeRegion_S14,orificeRegion_S15 --layers 5 --first 0.03 --ratio 1.2
```

This writes `constant/polyMesh`: 40,000 cells in a few seconds. `--walls` are the solids that layers grow on; the inlet and the
outlet are left out. `--first` is the height of the cell at the wall. For a wall function aim at y+ between 30 and 300, and at
1 without one.

`--with` chooses the cells. `poly-hexcore` is a good first choice; [Filling from a surface mesh](FILLING.md) has the others.

## 4. Check it

```bash
stokesmesh check .          # what OpenFOAM's checkMesh checks
stokesmesh advise .         # what is worth changing, where, and what to try
stokesmesh layers-seen .    # the layers each wall really has
```

The first ends with `Mesh OK.` For this part `advise` names a few cells beside much larger ones and suggests a smaller
`--growth`. That costs accuracy, not validity: you could go on.

## 5. Metres, and names for the solver

```bash
stokesmesh move . --scale 0.001
stokesmesh merge-patches . orificeRegion_S13,orificeRegion_S14,orificeRegion_S15 --into orifice
```

OpenFOAM counts in metres, so scale before you solve. The second puts three patches together under one name.

To see the mesh, make an empty file `part.foam` in the folder and open it in [ParaView](https://www.paraview.org).

`stokesmesh` needs no more than the folder. OpenFOAM's own programs, `checkMesh` and the solvers, also want
`system/controlDict`, `fvSchemes` and `fvSolution`: copy the `system` folder of a tutorial close to your case, for
example `incompressibleFluid/pitzDailySteady`.

## The other way: from a grid

`cartesianMesh`, `tetMesh` and `pMesh` need no even surface mesh. They read one file, `system/meshDict`, lay a grid over the part
and fit it. Take `cartesianMesh` when most cells should be hexahedra:

```bash
surfaceFeatureEdges part.stl part.fms -angle 30
cartesianMesh
```

It ends with the number of cells and how they stand against what flow solvers ask for. If some miss it, it asks whether to
keep the mesh or improve it: `i`, or later `stokesmesh improve . --tries 3`.

[system/meshDict, setting by setting](MESHDICT.md) has a dictionary to start from.

## Is it fine enough?

A mesh that passes every check can still be too coarse for your answer. Make a second one with 0.7 of each length, solve
both, and compare the number you care about. When it no longer moves, stop.
