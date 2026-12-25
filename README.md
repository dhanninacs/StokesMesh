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

## Known faults

- `tetMesh` can't grow working boundary layers, and can stop on lattice shapes.
- `pMesh` can leave a broken mesh on lattice shapes.
- Corners where sharp edges meet can be missed by up to about one cell, even with the edges marked.
- `cartesianMesh` reports 100% layer coverage when no layers were asked for, and leaves debug files in the case.

## What comes next

Those faults first. Then faster meshing: checking only what changed, with the heaviest steps rewritten in Rust and run on
a GPU where that helps. None of that is in this repository yet.

## Licence

GPLv3: see [COPYING](COPYING). [CREDITS.md](CREDITS.md) names the people whose work this is built on.

<sub>Not made, approved or endorsed by Creative Fields, the OpenFOAM Foundation or OpenCFD Limited, and not CF-MESH+. OPENFOAM® is a registered trade mark of OpenCFD Limited.</sub>
