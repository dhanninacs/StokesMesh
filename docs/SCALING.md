# Up to 50 million cells, and past a billion

How long the meshers take, and how much memory, measured with [`tests/scale.py`](../tests/scale.py) on an Intel i9-13900 (24 cores,
32 threads) with 128 GB. No layers in any of them.

## By size, on all 32 threads

| Mesher | Cells | Time | Memory |
|---|---|---|---|
| `cartesianMesh`, round a ball in an open flow | 0.81 million | 15 s | 1.0 GB |
| | 4.64 million | 42 s | 4.7 GB |
| | 11.1 million | 109 s | 11.0 GB |
| | 22.5 million | 178 s | 19.8 GB |
| | 52.5 million | 441 s | 46.2 GB |
| `tetMesh`, in a pipe | 1.00 million | 5 s | 0.8 GB |
| | 4.95 million | 13 s | 3.1 GB |
| | 9.95 million | 25 s | 6.0 GB |
| | 24.8 million | 56 s | 13.9 GB |
| | 49.8 million | 110 s | 27.7 GB |
| `stokesmesh blocks`, a square duct | 1.00 million | 0.5 s | 0.4 GB |
| | 5.06 million | 2.4 s | 2.1 GB |
| | 10.0 million | 4.3 s | 4.4 GB |
| | 24.8 million | 12 s | 11.4 GB |
| | 49.8 million | 23 s | 23.2 GB |

Every size passes the mesh check, and nothing broke on the way. Memory for each cell stays about the same: allow 1 GB for a million
cells with `cartesianMesh`, 0.6 GB with `tetMesh` and 0.5 GB with `blocks`.

`cartesianMesh` and `tetMesh` ran on Linux (WSL), `blocks` on Windows; its memory is from an earlier run at nearly the same sizes.

## By number of threads

| Threads | `cartesianMesh`, 3.85 million cells | `tetMesh`, 5.00 million cells |
|---|---|---|
| 1 | 83 s | 24 s |
| 4 | 45 s | 14 s |
| 8 | 38 s | 12 s |
| 16 | 38 s | 12 s |
| 32 | 38 s | 14 s |

More than 8 threads bring nothing: much of the work still runs on one. The points of a mesh can differ a little with the number of threads.

These two tables are from before the work of 28 December 2026 below, which has not been timed on that computer.

## Where the time goes in `cartesianMesh`

An open flow round a ball without layers, 1.12 million cells, on an Intel N95 (4 cores):

| Stage | 1 thread | 4 threads |
|---|---|---|
| Cells of the grid | 5.8 s | 3.1 s |
| Surface and edges | 10.6 s | 5.5 s |
| Smoothing the surface | 7.0 s | 3.4 s |
| Improving the cells, with the checks of each step | 20.7 s | 9.4 s |
| Checks between the stages | 8.9 s | 4.3 s |
| The rest, with writing | 2.2 s | 2.2 s |
| **Total** | **55.2 s** | **27.9 s** |

Until 28 December 2026 this took 66 s and 39 s: the checks and the smoothing of the surface used one core, and each face was
measured six times for one check. The mesh is the same to the last byte.

The grid still carries every far cube through all stages. For a small body in a large box, `stokesmesh fill --with hexcore` or
`poly-hexcore` with `--square` is several times faster: at 3.9 million cells, 24 s and 36 s, where `cartesianMesh` took 137 s before
this work.

## Past what fits in memory

`stokesmesh multiply` splits every cell of a finished mesh at its corners: a cube into eight, a tetrahedron into four the first time
and eight after that, a polyhedron into one cube for each corner. A decomposed mesh is split one piece at a time, and the
pieces still fit, so only one of them has to be in memory:

```
decomposePar
stokesmesh multiply . --levels 3 --check        # in place, piece by piece; -o other to keep the first one
mpirun -n 512 foamRun -parallel
```

A bend with three layers on its walls, on a laptop with 4 cores and 12 GB, other work going on beside it:

| | |
|---|---|
| Meshed by `fill --with tetrahedra` | 57,104 cells |
| Split twice in one piece, then cut by `decomposePar` | 2,131,600 cells in 512 pieces |
| Split three times more, piece by piece | **1,091,379,200 cells** |
| Time for that, with every piece checked | 25 minutes |
| Most memory at any time | 1.25 GB |
| Volume | the same as before, to nine figures |

Every piece passes the mesh check, and all 3,080 boundaries between pieces match face by face. The pieces were checked and
not kept (`--dry`): together they would take about 120 GB. **No solver has run on a mesh of that size here.** What was run is a smaller
bend split in four pieces, 284,264 cells: `checkMesh -parallel` passes it, and `foamRun -parallel` gives after 60 iterations the same pressure drop to six
figures as on the mesh split whole.

- **3.3 billion faces are more than 32-bit labels count.** OpenFOAM has to be built with `WM_LABEL_SIZE=64` for it, and `multiply`
  told `--labels 64`. Up to about 700 million cells the usual build will do.
- **The shape stays that of the first mesh**, facets and all: give curves enough cells before splitting.
- **Layers are split too**, so the first one is half as high after each time.
- **Cells that are not convex**, polyhedra in tight places above all, are looked after: points round them move until their faces are
  right. A few can stay wrong: 3 faces among 55 million in a bend of polyhedra and cubes split three times, 1 among 547,000 where
  two very coarse meshes were joined and split once. `--check` counts them. Tetrahedra and prisms had none.
- Fields and `reconstructPar` need the addresses of the first decomposition, which a split mesh no longer has. Start fields that are
  the same everywhere are fine; look at the results with the pieces as they are.

The method is known as mesh multiplication (Houzeaux, de la Cruz, Owen and Vázquez, *Parallel uniform mesh multiplication applied to a
Navier-Stokes solver*, Computers & Fluids 80, 2013).

## Checking them

OpenFOAM's `checkMesh` takes much longer than the meshing from a few million cells on: about an hour and a half at 52 million
cells of `cartesianMesh`, and at 50 million tetrahedra it was not done after six hours. `stokesmesh check` does the same checks on all
cores and takes 9 s for those tetrahedra. The `checkMesh` times were taken with other jobs running, so alone it is somewhat faster.
