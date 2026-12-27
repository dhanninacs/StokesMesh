# Compared with cfMesh and snappyHexMesh

Two parts meshed with every volume mesher at hand, each asked for the same cell sizes and layers. Each comparison is also a page
where you can look inside two meshes side by side and zoom in: download the file and open it in a browser. GitHub
itself shows only its code.

| Part | Page |
|---|---|
| CPU cooler with narrow gaps | [comparisons/cpu-cooler.html](comparisons/cpu-cooler.html) |
| Marine propeller with sharp edges, **older version** | [comparisons/propeller.html](comparisons/propeller.html) |

**How far to trust them.** Both were measured on 27 December 2026, on up to 8 cores of an Intel i9-13900. They are one part and
one set of sizes each. cfMesh is the cfMesh-OpenFOAM13 fork, not the original release. The settings for cfMesh and
snappyHexMesh are ordinary ones, and someone who knows them well may get more from them. The mesh check is
`stokesmesh check`, which follows `checkMesh`. Nobody else has checked the numbers yet.

## CPU cooler

A made-up round cooler, 72 mm across, with 44 curved fins 1 mm thick and gaps of about 0.9 mm at the core.
Asked for: 0.3 mm cells on the metal, 1.2 mm far away, and 5 layers from 0.04 mm, each 1.2 times the last, 0.30 mm in all.

<p align="center"><img src="images/Cooler_1.png" alt="The CPU cooler: a solid core with 44 curved fins" width="45%"></p>

| Method | Mesh check | Cells, million | Time | Metal with all 5 layers | Same, in the gaps | Layers' thickness |
|---|---|---:|---:|---:|---:|---:|
| StokesMesh `cartesianMesh`, exact first layer | passes | 3.95 | 111 s | 95.7 % | 88.9 % | 0.30 mm |
| StokesMesh `fill --with poly-hexcore` | passes | 3.46 | 111 s | 99.5 % | 99.3 % | 0.30 mm |
| StokesMesh `fill --with polyhedra` | passes | 3.32 | 85 s | 99.5 % | 99.3 % | 0.30 mm |
| StokesMesh `fill --with hexcore` | passes | 8.59 | 66 s | 99.2 % | 98.0 % | 0.30 mm |
| StokesMesh `fill --with tetrahedra` | passes | 9.82 | 47 s | 99.2 % | 98.0 % | 0.30 mm |
| `snappyHexMesh`, usual settings | passes | 2.88 | 310 s | 70.8 % | 62.2 % | 0.30 mm |
| `snappyHexMesh`, easier settings for layers | passes | 2.93 | 224 s | 73.6 % | 64.6 % | 0.30 mm |
| cfMesh `cartesianMesh` | fails, 17 faces inside out | 3.95 | 277 to 306 s | 98.3 % | 99.0 % | 0.22 mm |
| cfMesh `tetMesh` | fails, 297 faces inside out | 31.3 | about 1,390 s | not measured | not measured | not measured |
| cfMesh `pMesh` | no mesh after 25 minutes | | | | | |

"In the gaps" is the metal within 20 mm of the middle.

- `snappyHexMesh` and StokesMesh's `cartesianMesh` ran under Linux, the rest under Windows. The StokesMesh times are from one run each.
- `snappyHexMesh` needed `SCOTCH_PTHREAD_NUMBER=1` here. Without it all its processes shared one core, and it took about 1,225 s.
- cfMesh's `cartesianMesh` was run four times: three meshes failed the check with slightly different faults, and one run stopped
  with an error. Its `tetMesh` was timed beside other work.
- The two kinds of polyhedra pass since [pull request 49](https://github.com/dhanninacs/StokesMesh/pull/49), which this cooler led to.

![The end of two gaps, 10 mm above the board, in three of the meshes](images/Cooler_2.png)

*The same cut through the end of the gaps. snappyHexMesh's layers stop before the core, cfMesh's pinch together, and StokesMesh's go round.*

![The same cut in the four fills](images/Cooler_3.png)

*The four ways to `fill`, in the same place.*

### Air flow

Air from above at 2 m/s, solved the same way on four of the meshes. Heat is relative; pressure is the loss from top to side.

| Mesh | Heat carried away | Pressure loss, m²/s² |
|---|---:|---:|
| StokesMesh `cartesianMesh` | 1.452 | 5.08 |
| StokesMesh `poly-hexcore` | 1.455 | 5.09 |
| cfMesh `cartesianMesh` | 1.451 | 5.11 |
| `snappyHexMesh`, usual settings | 1.378 | 5.00 |

On `snappyHexMesh`'s mesh the air carries away 5 % less heat. The missing layers are the likely reason, but that is not proved:
a much finer mesh would have to show which answer is right. The run on `hexcore` had not settled after 200 steps and is left
out. **The physical values and settings of the flow are unverified**: no second person has checked them, and there is no
measurement of a real cooler to compare with.

## Propeller

> **From an older version of StokesMesh.** Measured before [pull request 42](https://github.com/dhanninacs/StokesMesh/pull/42)
> changed `cartesianMesh`, `tetMesh` and `pMesh`, and before later repairs to `improve`. It has not been measured again.

The propeller in this repository, with 4 mm cells on it, 128 mm far away, and 8 layers from 0.2 mm, each 1.2 times the last. It
has an edge of 0.3 mm where each blade meets the hub, which `surface-pinch` closed first; without that, both
polyhedral fills fail.

| Method | Mesh check | After `improve --join` | Cells, million | Time | Wall with all 8 layers | First layer | Largest miss at the edges |
|---|---|---|---:|---:|---:|---:|---:|
| StokesMesh `fill --with hexcore` | passes | not needed | 2.01 | 6 s | over 99.9 % | 0.20 mm | 1.7 mm |
| StokesMesh `fill --with tetrahedra` | passes | not needed | 4.64 | 8 s | over 99.9 % | 0.20 mm | 1.7 mm |
| StokesMesh `fill --with poly-hexcore` | passes | not needed | 0.93 | 12 s | over 99.9 % | 0.20 mm | 1.7 mm |
| StokesMesh `fill --with polyhedra` | passes | not needed | 1.15 | 17 s | over 99.9 % | 0.20 mm | 1.7 mm |
| StokesMesh `cartesianMesh` | fails, 2 faces inside out | passes | 1.02 | 18 s | 99.7 % | 0.16 mm | 3.4 mm |
| StokesMesh `tetMesh` | fails, 35 inside out | fails, 21 skewed faces | 7.43 | 126 s | over 99.9 % | 0.08 mm | 11.3 mm |
| StokesMesh `pMesh` | fails, 2,387 inside out | fails, 1 inside out | 2.31 | 196 s | over 99.9 % | 0.09 mm | 8.6 mm |
| cfMesh `cartesianMesh` | fails, 5 inside out | passes | 1.02 | 51 s | 99.7 % | 0.16 mm | 3.4 mm |
| cfMesh `tetMesh` | fails, 163 inside out | fails, 5 inside out | 7.42 | 176 s | over 99.9 % | 0.09 mm | 11.6 mm |
| cfMesh `pMesh` | fails, 1,827 inside out | fails, 3 inside out | 2.31 | 538 s | over 99.9 % | 0.09 mm | 9.0 mm |

- The fills also need a surface mesh, about 13 s once for all four, which is not in the times.
- "Largest miss" is how far the mesh stays from the furthest point of the real surface, always at a sharp edge.
- For the grid methods 0.2 mm was an upper limit on the first layer, so thinner was allowed.
- The fills were timed three times, with the middle one shown, and the others once. No flow was solved on these meshes.

![The surface mesh near a blade tip, made by each of the ten methods](images/Propeller_edges.png)

*Near a blade tip. The fills start from a mesh of the surface and keep its outline; the others cut the part out of a grid.*
