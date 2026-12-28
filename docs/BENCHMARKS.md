# Benchmarks

The shapes that cfMesh and snappyHexMesh are shown with, meshed by StokesMesh. No official set exists; these are the ones their own
tutorials ship. `tests/run_benchmarks.py` made this page and `docs/benchmarks/`, which has every number behind it.

The last row of each shape is for scale: StokesMesh's `cartesianMesh`, `tetMesh` or `pMesh` with the settings cfMesh's tutorial
has, or OpenFOAM 14's `snappyHexMesh` with the settings of its own. It is no race. Those settings ask for other cells and other
layers, and `snappyHexMesh` ran on one core here, the others on all four; other settings could make its meshes better.

*Layers* is how much of the walls' faces has them; where little is missing it is at spikes and in narrow gaps. Times and memory are
of the volume mesh alone; what Gmsh holds while it fills the last gap is not in them.

Angle is the non-orthogonality in degrees. A mesh of hexahedra has a lower average than one of tetrahedra or polyhedra, and that
is so here: where the average matters most take `cartesianMesh`.

With a star, `stokesmesh improve` ran after the mesher, as its log or the guides say to, and is in the time.

| Shape | Mesh | Cells | Seconds | GB | Angle, mean | worst | Skew | Layers | `checkMesh` |
|---|---|--:|--:|--:|--:|--:|--:|--:|---|
| **asmo** | hexcore | 163,371 | 3.9 | 0.10 | 18.8 | 65 | 2.8 | 99 % | passes |
|  | poly-hexcore | 67,992 | 9.3 | 0.12 | 14.5 | 65 | 2.7 | 98 % | passes |
|  | cartesianMesh | 73,280 | 7.7 | 0.09 | 10.4 | 72 | 3.4 | 100 % | passes |
|  | cartesianMesh, tutorial's | 52,164 | 7.1 | 0.09 | 7.6 | 58 | 1.9 |  | passes |
| **bunny** | hexcore | 165,982 | 4.1 | 0.11 | 16.9 | 78 | 3.5 | 100 % | passes |
|  | poly-hexcore | 72,829 | 11.1 | 0.11 | 13.4 | 66 | 3.5 | 100 % | passes |
|  | cartesianMesh | 76,055 | 5.2 | 0.10 | 9.5 | 58 | 2.5 | 100 % | passes |
|  | cartesianMesh, tutorial's | 208,003 | 14.6 | 0.24 | 4.8 | 34 | 1.1 |  | passes |
| **elbow** | hexcore | 82,297 | 2.4 | 0.06 | 18.1 | 78 | 2.3 | 100 % | passes |
|  | poly-hexcore | 37,407 | 3.1 | 0.06 | 15.8 | 65 | 2.7 | 100 % | passes |
|  | cartesianMesh | 56,216 | 4.5 | 0.07 | 9.7 | 82 | 2.5 | 100 % | passes |
|  | cartesianMesh, tutorial's | 106,079 | 7.9 | 0.12 | 11.0 | 82 | 2.5 |  | passes |
| **intakePort** | hexcore | 209,222 | 3.3 | 0.13 | 18.5 | 65 | 3.0 | 100 % | passes |
|  | poly-hexcore | 86,870 | 11.7 | 0.14 | 14.0 | 65 | 2.7 | 100 % | passes |
|  | cartesianMesh | 131,637 | 10.8 | 0.16 | 9.5 | 70 | 2.6 | 100 % | passes |
|  | cartesianMesh, tutorial's | 194,022 | 23 | 0.27 | 6.7 | 61 | 1.8 |  | passes |
| **singleOrifice** | hexcore | 84,149 | 1.2 | 0.06 | 17.5 | 65 | 2.1 | 100 % | passes |
|  | poly-hexcore | 36,805 | 1.5 | 0.06 | 12.7 | 65 | 2.2 | 100 % | passes |
|  | cartesianMesh | 46,920 | 3.1 | 0.07 | 10.1 | 49 | 1.3 | 100 % | passes |
|  | cartesianMesh, tutorial's | 76,538 | 9.1 | 0.09 | 15.8 | 82 | 2.4 |  | passes |
| **multipleOrifices** | hexcore | 386,103 | 4.3 | 0.35 | 17.5 | 65 | 2.6 | 100 % | passes |
|  | poly-hexcore | 166,307 | 13 | 0.35 | 14.3 | 65 | 2.4 | 100 % | passes |
|  | cartesianMesh | 404,842 | 28.2 | 0.37 | 10.7 | 79 | 3.8 | 100 % | passes |
|  | cartesianMesh, tutorial's | 239,664 | 23.6 | 0.25 | 11.1 | 77 | 2.7 |  | passes |
| **saw** | hexcore | 220,958 | 7.3 | 0.14 | 17.1 | 73 | 3.4 | 100 % | passes |
|  | poly-hexcore | 92,710 | 16.2 | 0.15 | 13.4 | 76 | 3.4 | 100 % | passes |
|  | cartesianMesh\* | 100,783 | 8 | 0.12 | 8.8 | 63 | 3.5 | 100 % | passes |
|  | cartesianMesh, tutorial's\* | 629,085 | 60.9 | 0.60 | 5.3 | 61 | 3.4 |  | passes |
| **sBend** | hexcore | 117,557 | 1.6 | 0.10 | 16.4 | 64 | 1.3 | 100 % | passes |
|  | poly-hexcore | 46,971 | 3 | 0.10 | 11.6 | 65 | 1.8 | 100 % | passes |
|  | cartesianMesh | 51,118 | 2.8 | 0.07 | 8.3 | 44 | 1.3 | 100 % | passes |
|  | cartesianMesh, tutorial's | 66,776 | 6.8 | 0.05 | 10.5 | 63 | 1.0 |  | passes |
| **ship5415** | hexcore | 449,910 | 6.5 | 0.26 | 20.0 | 74 | 3.1 | 100 % | passes |
|  | poly-hexcore | 176,947 | 26 | 0.37 | 14.5 | 72 | 3.3 | 100 % | passes |
|  | cartesianMesh\* | 328,372 | 38.9 | 0.40 | 7.7 | 65 | 3.5 | 100 % | passes |
|  | cartesianMesh, tutorial's | 36,180 | 17.8 | 0.09 | 13.2 | 77 | 3.4 |  | passes |
| **cutCube** | hexcore | 83,032 | 2 | 0.06 | 19.9 | 65 | 3.4 | 100 % | passes |
|  | poly-hexcore | 43,365 | 13.9 | 0.07 | 19.9 | 65 | 3.5 | 100 % | passes |
|  | cartesianMesh | 36,728 | 1.5 | 0.06 | 5.8 | 60 | 2.5 | 99 % | passes |
|  | tetMesh, tutorial's | 165,036 | 4.4 | 0.13 | 15.8 | 84 | 1.5 |  | passes |
| **socket** | hexcore | 69,868 | 1.1 | 0.05 | 22.6 | 65 | 1.0 |  | passes |
|  | poly-hexcore | 20,267 | 1.8 | 0.05 | 14.7 | 65 | 3.4 |  | passes |
|  | cartesianMesh | 12,169 | 5.2 | 0.05 | 10.6 | 48 | 2.9 |  | passes |
|  | tetMesh, tutorial's | 328,928 | 15 | 0.24 | 17.4 | 71 | 2.0 |  | passes |
| **flange** | hexcore | 169,293 | 2 | 0.10 | 22.5 | 65 | 1.0 |  | passes |
|  | poly-hexcore | 48,475 | 4.6 | 0.11 | 14.2 | 65 | 3.5 |  | passes |
|  | cartesianMesh | 34,406 | 5.5 | 0.07 | 10.7 | 49 | 3.1 |  | passes |
|  | `snappyHexMesh`, 1 core | 19,188 | 11 | 0.19 | 10.8 | 51 | 3.6 |  | passes |
| **motorBike** | hexcore | 580,771 | 22.6 | 0.89 | 22.8 | 82 | 3.4 | 94 % | passes |
|  | poly-hexcore | 310,809 | 88.7 | 0.91 | 22.3 | 84 | 3.7 | 91 % | passes |
|  | cartesianMesh\* | 223,624 | 479.9 | 1.19 | 17.2 | 75 | 3.7 | 100 % | passes |
|  | `snappyHexMesh`, 1 core | 3,213,298 | 1238 | 5.77 | 10.1 | 65 | 6.3 |  | **fails**: 118 skewed |
| **drivaer** | hexcore | 638,059 | 51.8 | 1.48 | 23.1 | 78 | 3.7 | 92 % | passes |
|  | poly-hexcore | 376,215 | 168.1 | 1.49 | 24.8 | 78 | 3.5 | 89 % | passes |
|  | cartesianMesh\* | 445,022 | 485.7 | 1.27 | 13.2 | 83 | 3.5 | 99 % | passes |
|  | `snappyHexMesh`, 1 core | 440,242 | 238.8 | 1.65 | 8.6 | 65 | 6.8 |  | **fails**: 1 turned over, 2 skewed |
| **DTCHull** | hexcore | 493,997 | 7.7 | 0.29 | 19.0 | 65 | 2.3 | 100 % | passes |
|  | poly-hexcore | 217,418 | 18.7 | 0.31 | 13.3 | 65 | 3.5 | 100 % | passes |
|  | cartesianMesh | 231,521 | 18.7 | 0.37 | 7.1 | 60 | 3.7 | 100 % | passes |
|  | `snappyHexMesh`, 1 core | 851,217 | 409.4 | 2.26 | 6.4 | 70 | 4.4 |  | **fails**: 1 skewed |
| **propeller** | hexcore | 339,144 | 10.7 | 0.20 | 20.9 | 65 | 3.1 | 99 % | passes |
|  | poly-hexcore | 166,004 | 22.1 | 0.24 | 17.0 | 65 | 3.3 | 99 % | passes |
|  | cartesianMesh | 148,021 | 26.9 | 0.26 | 12.4 | 87 | 3.8 | 99 % | passes |
|  | `snappyHexMesh`, 1 core | 525,586 | 267 | 1.68 | 8.2 | 65 | 12.9 |  | **fails**: 4 turned over, 8 skewed |
| **cyclone** | hexcore | 145,290 | 2.4 | 0.09 | 17.5 | 65 | 2.9 | 100 % | passes |
|  | poly-hexcore | 62,816 | 9.2 | 0.10 | 14.8 | 65 | 3.0 | 100 % | passes |
|  | cartesianMesh | 67,829 | 3.5 | 0.08 | 7.8 | 57 | 3.2 | 95 % | passes |
|  | `snappyHexMesh`, 1 core | 30,819 | 8.8 | 0.20 | 4.8 | 40 | 3.8 |  | passes |
| **mixerVessel** | hexcore | 438,461 | 8.9 | 0.44 | 21.7 | 65 | 3.3 | 100 % | passes |
|  | poly-hexcore | 196,136 | 29.4 | 0.45 | 19.7 | 68 | 3.5 | 100 % | passes |
|  | cartesianMesh | 240,255 | 34.7 | 0.65 | 11.0 | 85 | 3.4 | 100 % | passes |
|  | `snappyHexMesh`, 1 core | 1,006,267 | 317.3 | 3.18 | 5.0 | 65 | 5.2 |  | **fails**: 12 skewed |
| **buildings** | hexcore | 213,287 | 10.5 | 0.13 | 24.9 | 75 | 3.5 | 99 % | passes |
|  | poly-hexcore | 125,791 | 43.9 | 0.18 | 27.2 | 76 | 3.5 | 98 % | passes |
|  | cartesianMesh | 139,024 | 18.6 | 0.19 | 11.8 | 87 | 3.9 | 100 % | passes |
|  | `snappyHexMesh`, 1 core | 185,237 | 50.2 | 0.74 | 8.1 | 45 | 3.5 |  | passes |
| **terrain** | hexcore | 93,207 | 1.3 | 0.06 | 17.2 | 64 | 1.0 | 100 % | passes |
|  | poly-hexcore | 38,491 | 1.5 | 0.06 | 10.8 | 59 | 1.7 | 100 % | passes |
|  | cartesianMesh | 32,709 | 2.7 | 0.07 | 7.4 | 48 | 1.3 | 100 % | passes |
|  | `snappyHexMesh`, 1 core | 120,246 | 16.7 | 0.54 | 9.2 | 41 | 0.5 |  | passes |

## The surfaces first

What each shape came with, and what it took to get an even surface mesh from it.

| Shape | What it is | Triangles | Open edges | Crossings | Mended | Even triangles | Seconds |
|---|---|--:|--:|--:|---|--:|--:|
| asmo | half a simplified car in a wind tunnel | 15,656 | 0 | 0 |  | 23,566 | 3 |
| bunny | the Stanford bunny, filled | 77,010 | 0 | 0 |  | 18,908 | 1.5 |
| elbow | a pipe elbow with a narrow ring | 5,150 | 0 | 0 |  | 10,014 | 0.9 |
| intakePort | an engine's intake port with two valves | 120,322 | 0 | 0 |  | 29,832 | 3.6 |
| singleOrifice | a pipe with one orifice | 2,804 | 0 | 0 |  | 9,514 | 0.9 |
| multipleOrifices | six tubes, each with an orifice of its own | 11,888 | 0 | 0 |  | 44,256 | 12.8 |
| saw | half a cyclone's scroll with its outlet pipe | 13,576 | 0 | 0 |  | 30,776 | 1.6 |
| sBend | a curved pipe on a symmetry plane | 1,700 | 0 | 0 |  | 19,022 | 0.9 |
| ship5415 | the DTMB 5415 warship; its surface has open edges and crossings | 36,282 | 244 | 466 | wrapped | 38,680 | 23 |
| cutCube | a cube with a corner cut out | 48 | 0 | 0 |  | 9,870 | 0.3 |
| socket | a socket | 1,696 | 0 | 0 |  | 19,682 | 0.9 |
| flange | a flange with a bolt circle | 6,468 | 0 | 0 |  | 40,536 | 1.9 |
| motorBike | motorbike and rider: open, overlapping parts | 331,665 | 49 | 66 | wrapped | 61,276 | 64.9 |
| drivaer | the DrivAer fastback car on its wheels | 417,126 | 0 | 0 | wrapped | 69,228 | 174.1 |
| DTCHull | the Duisburg container ship | 116,074 | 0 | 0 | wrapped | 42,960 | 42.2 |
| propeller | a ship's propeller in a cylinder; the shaft leaves through its end | 37,436 | 952 | 1036 | wrapped | 24,666 | 37.3 |
| cyclone | a dust cyclone, open at its inlet and outlets | 670 | 54 | 0 | holes closed | 16,004 | 0.9 |
| mixerVessel | a stirred vessel: shaft, turbines, sparger and thin baffles run through each other | 9,880 | 240 | 1184 | wrapped | 41,990 | 74.1 |
| buildings | a block of buildings, standing on the ground | 399,938 | 0 | 2 | wrapped | 22,802 | 17.1 |
| terrain | hills at map coordinates of millions of metres | 21,198 | 412 | 175 | wrapped | 10,282 | 4.7 |

Measured on: Windows AMD64, 4 threads, 13 GB.
