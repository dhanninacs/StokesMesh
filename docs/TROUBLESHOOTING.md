# When something goes wrong

Ask the mesh first: `stokesmesh advise .` names what is wrong, where, and what to try. For a surface,
`stokesmesh surface-check part.stl` and `stokesmesh surface-details part.stl` do the same. This page is for the messages and for what
those three do not know.

## The surface

| You see | It means | Do |
|---|---|---|
| `"closed": false`, `open_edges` | Holes or cracks. Often two files that do not quite meet | Small ones: `surface-clean part.stl -o a.stl --merge 0.01 --holes 0.5`. Large or many: `surface-wrap` |
| `crossings` above 0 | Parts run through each other | `surface-wrap part.stl -o a.stl --size l`, with `l` about half of your cells |
| `The surface encloses nothing` | Triangles face any which way | `surface-orient part.stl -o a.stl` |
| `The inside is open to the outside` | The wrap ran out through a hole | `surface-leak` shows where. Cover it with `--gap`, a little wider than the hole |
| A wall without thickness is left out | The wrap keeps only what encloses something | `--sheet name thickness` gives it one |
| Only the outside is kept, or only the inside | The wrap took the larger space | `--inside x,y,z`, a point in the fluid |
| `The narrowest triangle has 0.8 degrees` | A tiny step or sliver of the drawing | `surface-pinch surface.stl -o surface.stl --size l`, with the `l` it names |
| Solids lost their names | The STL was exported as one, or as binary | Export every face group with a name, as text, and put the files behind each other |

## `fill`

| You see | It means | Do |
|---|---|---|
| `The surface mesh is not closed` | As above | Mend the surface, then `surface-remesh` again |
| `Triangles of the surface mesh pass through each other` | A gap is narrower than the triangles beside it | A smaller `--length` there with `--on`, or `surface-pinch` if the gap means nothing |
| `Layers need --first above zero` | | `--first h` with every `--layers` |
| `layers cannot grow there` | Walls meet in a point or fold | Leave the smallest solid there out of the layers with `--bare` |
| `Gmsh did not fill the volume` | Almost always a crossing or a sliver | `surface-check` the surface mesh; `surface-pinch` it; smaller `--length` there |
| `filled our own way instead` | Gmsh is missing or failed, and the mesh was made without it | Nothing, if the check is well. For Gmsh: FoamWin has it; on Linux `apt install gmsh`, version 4.12 or later |
| `no way found to fill what is round (x y z)` | Long slivers or a gap much narrower than its triangles at that place | `surface-remesh` the surface, with a smaller `--length` there |
| Far more cells than you thought | The size at the walls goes too far inside | A larger `--growth`, or `--largest`; `poly-hexcore` instead of `tetrahedra` |
| It takes very long, or no memory is left | | It takes about 1 GB for a million cells. With less, use longer edges, then [split the cells piece by piece](SCALING.md) |

## `cartesianMesh`, `tetMesh`, `pMesh`

They say at the end what the mesh is missing, and what helps.

| You see | It means | Do |
|---|---|---|
| Sharp edges are cut off | They were not marked | `surfaceFeatureEdges part.stl part.fms -angle 30`, and `surfaceFile "part.fms";` |
| A part of the volume is missing | A passage is narrower than a cell | A smaller size there, in `localRefinement` or `objectRefinements`, or `keepCellsIntersectingBoundary yes;` |
| A patch without a face | It is smaller than the cells on it | A smaller `cellSize` for that patch |
| Fewer layers than asked for | No room, or a sharp corner | See [Layers](SETTINGS.md#layers): `keepFirstLayerThickness`, `layerExitAngle` |
| `One whole cell instead of layers at` some faces | The layers would have folded there | Nothing, or smaller cells there. See [Where layers do not fit](SETTINGS.md#where-layers-do-not-fit) |
| Refused when meshing over MPI | The newer layer and size settings need one process with threads | Run without `-parallel`, then `decomposePar` |
| `does not contain a newName keyword` | | Each entry of `newPatchNames` needs a `newName` |

## The finished mesh

| `check` or `checkMesh` says | Do |
|---|---|
| `incorrectly oriented` faces, or cells of negative volume | `stokesmesh improve .` What is left: `improve . --join`, or `refill . --around x,y,z --radius r` with the place `advise` names |
| `highly skew faces` | `improve .`; if they stay, `surface-pinch` the surface mesh and fill again |
| `severely non-orthogonal` | Not an error: up to about 80 degrees most solvers cope with `limited corrected 0.33`. `improve . --non-orthogonality 65` lowers it |
| `concave`, `small determinant`, `low weight` cells | `checkMesh -allGeometry` only; mostly harmless |
| `high aspect ratio` | Usual in thin layers. Harmful only away from walls |

## The solver does not like a mesh that passes

- Look at the scale: `checkMesh` prints the box round the mesh, in metres.
- `stokesmesh advise .` also names what costs accuracy or time: jumps in size, and cells much closer to one side.
- Begin with first-order schemes (`bounded Gauss upwind`) for a few hundred steps, then change to second order.
- See whether the inlet and the outlet are of type `patch` and the walls `wall`: `stokesmesh patch-type . wall wall`.

## Nothing here helps

Open an [issue](https://github.com/dhanninacs/StokesMesh/issues) with the command, everything it printed, and the STL if you may
share it. `stokesmesh check . > check.txt` and `stokesmesh advise . --json > advise.json` say more than a picture.
