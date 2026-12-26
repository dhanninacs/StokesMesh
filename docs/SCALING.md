# Up to 50 million cells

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

## Checking them

OpenFOAM's `checkMesh` takes much longer than the meshing from a few million cells on: about an hour and a half at 52 million
cells of `cartesianMesh`, and at 50 million tetrahedra it was not done after six hours. `stokesmesh check` does the same checks on all
cores and takes 9 s for those tetrahedra. The `checkMesh` times were taken with other jobs running, so alone it is somewhat faster.
