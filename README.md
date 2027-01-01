<h1 align="center">StokesMesh</h1>

<p align="center">
  <b>Automatic meshing for OpenFOAM&nbsp;14, on Windows and Linux.</b><br>
  An open-source fork of cfMesh. It comes with FoamWin and works with your existing <code>meshDict</code> files.
</p>

<p align="center">
  <a href="https://stokescfd.com/"><b>stokescfd.com</b></a> ·
  <a href="https://github.com/dhanninacs/foamWin/releases/latest">Download with FoamWin</a> ·
  <a href="CREDITS.md">Credits</a> ·
  <a href="https://stokescfd.com/wiki/">Wiki</a> ·
  <a href="docs/START.md">Your first mesh</a> ·
  <a href="docs/COMMANDS.md">Every command</a> ·
  <a href="docs/MESHDICT.md">Every setting</a> ·
  <a href="docs/TROUBLESHOOTING.md">When something goes wrong</a>
</p>

<p align="center">
  <a href="https://buymeacoffee.com/csdhan"><img src="https://img.shields.io/badge/Buy%20me%20a%20coffee-FFDD00?style=for-the-badge&logo=buymeacoffee&logoColor=black" alt="Buy me a coffee"></a>
</p>

- **Four meshers.** `cartesianMesh` (mostly hexahedra), `tetMesh`, `pMesh` (polyhedra) and `cartesian2DMesh`.
- **Boundary layers.** By count, first height, total thickness or aspect ratio, for each wall, and dropped or squeezed
  where they do not fit.
- **Cell sizes.** By curvature, by the cells wanted across a gap, by patch, box, sphere, cone, line, surface or edge.
- **Swept meshes.** Hexahedra carried through ducts, pipes and plates.
- **From a surface mesh.** `stokesmesh fill` keeps the triangles you give it and fills the space with tetrahedra, cubes
  and tetrahedra, polyhedra, or cubes and polyhedra, on all cores, with layers on the walls. Bodies that
  touch share the faces between them. See [Filling from a surface mesh](docs/FILLING.md).
- **`stokesmesh`.** A tool for finished meshes and STL surfaces: improve, convert, repeat, mirror, extrude,
  cut along a plane, thin plates, periodic sides, wrap, remesh, export.
- **Steered by programs.** `stokesmesh commands --json` says what there is to change, `stokesmesh advise --json` what is
  wrong, where, and what to try. See [For agents and scripts](docs/FOR-AGENTS.md).
- **A mesh check for solvers.** `stokesmesh check` makes the checks `checkMesh` makes without options, in the same words, on
  all cores: seconds for a mesh of twenty million cells. Then it goes on with what a flow solver's own check looks at, as
  Fluent's does, and says where the worst places are. See [The mesh check](docs/FILLING.md#the-mesh-check).
- **Bodies that share their faces.** `stokesmesh share` meshes a flow and its solids as one and cuts them apart, so both
  sides of a wall have the same faces. Each body is a region and a cell zone of its own name, and layers grow in the flow.
- **Bodies meshed one at a time.** `stokesmesh couple` joins a flow and its solids, whether or not their faces match.
- **Same names as cfMesh.** Programs and dictionaries are unchanged, so scripts keep working.

## Start

**Windows:** install [FoamWin](https://github.com/dhanninacs/foamWin/releases/latest), which includes the meshers.
Its current release is built from the same source as commit `cd6b55f` here.

**Linux:** with OpenFOAM 14 installed in `/opt/openfoam14`:

```bash
source /opt/openfoam14/etc/bashrc
./Allwmake
```

With [Rust](https://rustup.rs) installed, `Allwmake` also builds [stokesmesh](rust). Its `fill` uses [Gmsh](https://gmsh.info) where it is installed, and a way of its own otherwise.

Then, in a case with a closed surface and a `system/meshDict` like those in [tutorials](tutorials):

```bash
surfaceFeatureEdges part.stl part.fms -angle 30   # keeps sharp edges; use part.fms as surfaceFile
cartesianMesh
stokesmesh check .                                # checkMesh's checks and a solver's, on all cores
stokesmesh improve .                              # moves points where the mesh is bad, nowhere else
checkMesh
```

[docs/SETTINGS.md](docs/SETTINGS.md) lists what is new in `meshDict`. [docs/SCALING.md](docs/SCALING.md) has
times and memory up to 50 million cells, and how to get past a billion piece by piece.
[docs/COMPARISONS.md](docs/COMPARISONS.md) sets StokesMesh beside cfMesh and `snappyHexMesh`, with pictures.
[docs/BENCHMARKS.md](docs/BENCHMARKS.md) has the shapes both are usually shown with: a motorbike, cars, ships, pipes.

## What differs from cfMesh-OpenFOAM13

- **Shape.** Corners and edges of the part are kept. A block with sharp edges lost 0.8 % of its volume before and less
  than 0.001 % now, at 10 cells per side.
- **Meshes that pass.** Cells squashed flat against a wall are taken out, patches from an STL are no longer typed
  `empty`, and `cartesian2DMesh` works again.
- **Layers.** One method for all three volume meshers. The log says how many layers each wall received.
- **Speed.** 25 s instead of 62 s for a block of about 350,000 cells, on four cores of an Intel N95.
- **The same mesh every time.** Two runs of the same case give the same points and faces.
- **A warning when the mesh is not the whole part.** A passage narrower than a cell can cut a part in two, and only the
  larger piece is kept.

`cornerSnapping damped;` in `meshDict`, and `boundaryLayerArchitecture legacyEnhanced;` (or `constraintPlanner`) inside
its `boundaryLayers`, bring back what that fork did for blade passages. [tests](tests) has the parts these figures come from.

## Known faults

- Narrow wedges stop a few cells short of the tip, unless `keepCellsIntersectingBoundary yes;` is set. The log says where.
- Thin curved passages, as in lattices, need at least four cells across. Coarser meshes there lose volume, and can keep
  one or two badly skewed faces, which `stokesmesh improve` settles. The log says so too.
- The new layer and cell size settings need one process with threads. They are refused when meshing over MPI.
- `pMesh` can miss a corner by part of a cell.
- The Rotor 37 tutorial does not pass `checkMesh` with `cartesianMesh`, and did not with cfMesh-OpenFOAM13 either.
  `stokesmesh improve` leaves one bad face of 5.8 million. Filled from its surface mesh it passes, with its sides as a
  periodic pair: see [One passage of many](docs/FILLING.md#one-passage-of-many).

## What comes next

Those faults. No single step of the mesher takes more than about an eighth
of the time any more, so moving parts of it to a GPU would gain little; a much faster one needs a new core.

## Licence

GPLv3: see [COPYING](COPYING). [CREDITS.md](CREDITS.md) names the people whose work this is built on.

<sub>Not made, approved or endorsed by Creative Fields, the OpenFOAM Foundation or OpenCFD Limited, and not CF-MESH+. OPENFOAM® is a registered trade mark of OpenCFD Limited.</sub>
