<h1 align="center">StokesMesh</h1>

<p align="center">
  <b>Automatic meshing for OpenFOAM&nbsp;14, on Windows and Linux.</b><br>
  An open-source fork of cfMesh. It comes with FoamWin and works with your existing <code>meshDict</code> files.
</p>

<p align="center">
  <a href="https://stokescfd.com/"><b>stokescfd.com</b></a> ·
  <a href="https://github.com/dhanninacs/foamWin/releases/latest">Download with FoamWin</a> ·
  <a href="CREDITS.md">Credits</a> ·
  <a href="docs/CFMESH-OPENFOAM13.md">Boundary-layer notes</a>
</p>

<p align="center">
  <a href="https://buymeacoffee.com/csdhan"><img src="https://img.shields.io/badge/Buy%20me%20a%20coffee-FFDD00?style=for-the-badge&logo=buymeacoffee&logoColor=black" alt="Buy me a coffee"></a>
</p>

- **Four meshers.** `cartesianMesh` (mostly hexahedra), `tetMesh`, `pMesh` (polyhedra) and `cartesian2DMesh`.
- **Boundary layers.** Count, growth and a cap on the first height, for each wall.
- **Refinement.** By patch, box, sphere, cone, line, surface or edge, and by curvature and closeness once `minCellSize` is set.
- **Same names as cfMesh.** Programs and dictionaries are unchanged, so scripts keep working.

## Start

**Windows:** install [FoamWin](https://github.com/dhanninacs/foamWin/releases/latest), which includes the meshers.
Its current release is built from the same source as commit `cd6b55f` here.

**Linux:** with OpenFOAM 14 installed in `/opt/openfoam14`:

```bash
source /opt/openfoam14/etc/bashrc
./Allwmake
```

Then, in a case with a closed surface and a `system/meshDict` like those in [tutorials](tutorials):

```bash
surfaceFeatureEdges part.stl part.fms -angle 30   # keeps sharp edges; use part.fms as surfaceFile
cartesianMesh
checkMesh
```

## What differs from cfMesh-OpenFOAM13

- **Shape.** Corners and edges of the part are kept. A block with sharp edges lost 0.8 % of its volume before and less
  than 0.001 % now, at 10 cells per side.
- **Meshes that pass.** Cells squashed flat against a wall are taken out, patches from an STL are no longer typed
  `empty`, and `cartesian2DMesh` works again.
- **Layers.** One method for all three volume meshers. The log says how many layers each wall received.
- **Speed.** 25 s instead of 62 s for a block of about 350,000 cells, on four cores of an Intel N95.
- **The same mesh every time.** Two runs of the same case give the same points and faces.

`cornerSnapping damped;` and `boundaryLayerArchitecture legacyEnhanced;` (or `constraintPlanner`) bring back what that
fork did for blade passages. [tests](tests) has the parts these figures come from.

## Known faults

- Narrow wedges stop a few cells short of the tip.
- Thin curved passages, as in lattices, need at least four cells across. Coarser meshes there lose volume, and can keep
  one or two badly skewed faces.
- `pMesh` can miss a corner by part of a cell.

## What comes next

Those faults first. No single step takes more than about an eighth of the time any more, so moving parts of it to a GPU
would gain little; a much faster mesher needs a new core. That is planned in Rust, and is not in this repository yet.

## Licence

GPLv3: see [COPYING](COPYING). [CREDITS.md](CREDITS.md) names the people whose work this is built on.

<sub>Not made, approved or endorsed by Creative Fields, the OpenFOAM Foundation or OpenCFD Limited, and not CF-MESH+. OPENFOAM® is a registered trade mark of OpenCFD Limited.</sub>
