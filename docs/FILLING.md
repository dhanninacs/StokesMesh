# Filling from a surface mesh

`cartesianMesh`, `tetMesh` and `pMesh` start from a grid and fit it to the part. `stokesmesh fill` goes the other way: you
make a surface mesh, look at it, and the volume is filled from exactly that.

```bash
stokesmesh surface-remesh part.stl -o surface.stl --length 0.01 --on blade 0.004   # even triangles, finer on one solid
stokesmesh surface-check surface.stl                                              # closed? crossings, folds, worst triangle
stokesmesh fill . --surface surface.stl --with poly-hexcore --walls wall,blade --layers 8 --first 1e-4 --ratio 1.2
checkMesh
```

It needs [Gmsh](https://gmsh.info) 4.12 or later on the PATH (`apt install gmsh`), or in a folder `gmsh` further up from
`stokesmesh` itself, where FoamWin has it. It runs as a program of its own. Solids of the STL become patches. Those in `--walls` are of type `wall`, those
in `--symmetry` of type `symmetry`. `--only-surface` writes the surface mesh as a mesh of one cell, to look at in ParaView.

| `--with` | Cells |
|---|---|
| `tetrahedra` | tetrahedra, prisms in the layers |
| `hexcore` | cubes inside, tetrahedra between them and the surface |
| `polyhedra` | polyhedra, polygons on the surface: about a quarter as many cells as tetrahedra |
| `poly-hexcore` | cubes inside, polyhedra between them and the surface |

- **Layers.** `--layers n --first h1` with `--ratio r` or `--thickness t`. They slide along the solids that are not walls,
  so an inlet does not have to be flat. Where there is no room they get thinner, and in the tip of a wedge they run out.
- **Cubes.** `--largest` is their size far from the walls, `--growth` how fast they get there, `--rows` how many other cells
  lie between them and the walls.
- **The surface.** Tetrahedra and `hexcore` have your triangles on the outside, one for one. Polygons have their corners on
  the curve through them.
- **Repairs.** Points are moved where cells are over the limits of `checkMesh`. `--as-made` leaves that out.

## Which one

Polyhedra, unless something speaks against them. In a slow flow through a pipe they gave the friction to 0.1 % at 7,500 and at
41,000 cells. Tetrahedra gave 9 to 11 % too much at every size, and those of Gmsh's usual method 4.5 %: OpenFOAM's gradients
are not exact on cells whose neighbours lie off to one side, and finer cells do not help.

## How fast

A pipe with eight layers on four cores of an Intel N95, the surface mesh included. All of these pass `checkMesh`:

| | Cells | Time |
|---|---|---|
| `fill --with tetrahedra` | 2.32 million | 20 s |
| `fill --with hexcore` | 0.99 million | 16 s |
| `fill --with polyhedra` | 0.59 million | 21 s |
| `fill --with poly-hexcore` | 0.44 million | 17 s |
| `tetMesh` | 3.76 million | 91 s |
| `pMesh` | 0.68 million | 34 s |
| `cartesianMesh` | 0.41 million | 16 s |

## What it cannot do yet

- One body at a time: no walls inside the volume.
- A surface that touches itself along an edge can be filled, but not with layers.
- Lattices with walls a few cells thick can keep a few badly shaped cells.

## Where the methods come from

HXT, Gmsh's parallel mesher: Marot, Pellerin and Remacle, 2019. Layers: Garimella and Shephard, 2000. Curved polygons:
Boubekeur and Alexa, 2008.
