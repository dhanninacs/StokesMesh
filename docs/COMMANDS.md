# Every command of `stokesmesh`

<!-- Made by the program: stokesmesh commands --markdown > docs/COMMANDS.md -->

```bash
stokesmesh <command> <case> [options] [-o <other case>]
stokesmesh commands fill          # this page for one command, in the terminal
stokesmesh --help                 # all of them, briefly
```

- `<case>` is an OpenFOAM case; `.` is the folder you are in. Commands that start with `surface-` take an STL file instead,
  and write another with `-o`.
- Without `-o` the case's own mesh is replaced.
- A vector is `x,y,z` and a list `a,b,c`, both without spaces. One that starts with a minus sign needs nothing special: `--by -1,0,0`.
- Lengths are in the units of the mesh or the STL file.
- A command that fails says why and ends with an exit code other than 0. `check` counts faults and still ends with 0, as
  `checkMesh` does.
- A place for `--finer` is one of `box:x0,y0,z0,x1,y1,z1`, `ball:x,y,z,r`, `cylinder:x0,y0,z0,x1,y1,z1,r`,
  `cone:x0,y0,z0,x1,y1,z1,r0,r1` or `near:solid,distance`.

On Windows, type these in the FoamWin shell. For `cartesianMesh`, `tetMesh` and `pMesh`, which read `system/meshDict`, see
[the settings](MESHDICT.md).

- **Looking:** [check](#check), [quality](#quality), [advise](#advise), [layers-seen](#layers-seen), [commands](#commands), [fit-check](#fit-check)
- **Making it better:** [improve](#improve), [morph](#morph), [refill](#refill), [merge-cells](#merge-cells), [move-point](#move-point), [merge-points](#merge-points)
- **Cells:** [convert](#convert), [keep](#keep)
- **From a surface mesh that stays as it is:** [fill](#fill), [fill-bodies](#fill-bodies)
- **Swept meshes:** [sweep-prepare](#sweep-prepare), [blocks](#blocks), [sweep-finish](#sweep-finish)
- **The whole mesh:** [move](#move), [multiply](#multiply), [repeat](#repeat), [reflect](#reflect), [join](#join), [insert](#insert), [extrude](#extrude)
- **Bodies meshed one at a time:** [region-start](#region-start), [region-store](#region-store), [bodies](#bodies), [couple](#couple)
- **Bodies meshed as one, then cut apart along the walls they share:** [share](#share), [layers-start](#layers-start), [layers-finish](#layers-finish)
- **Boundary:** [split-patch](#split-patch), [merge-patches](#merge-patches), [rename-patch](#rename-patch), [patch-type](#patch-type), [pair-sides](#pair-sides), [zone-from-plane](#zone-from-plane), [zone-from-patch](#zone-from-patch), [cut-plane](#cut-plane), [open-faces](#open-faces)
- **Surfaces:** [surface-check](#surface-check), [surface-details](#surface-details), [surface-clean](#surface-clean), [surface-orient](#surface-orient), [surface-wrap](#surface-wrap), [surface-leak](#surface-leak), [surface-remesh](#surface-remesh), [surface-pinch](#surface-pinch), [surface-align](#surface-align), [align-back](#align-back), [surface-thicken](#surface-thicken)
- **Files:** [export](#export)

## Looking

### check

What checkMesh checks and what a flow solver's own check looks at, on all cores.

```bash
stokesmesh check .
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--regions-apart` |  | off | faces between two regions are walls |
| `--checkmesh-only` |  | off | leave out what flow solvers ask for beyond checkMesh |
| `--non-orthogonality` | degrees | 70 | faces over it are counted |
| `--skewness` | number | 4 | faces over it fail |
| `--cores` | whole number | all | threads; the mesh is the same |
| `--times` |  | off | how long each part of the check took |

### quality

17 measures, their spread, where each is worst, and how many miss what flow solvers ask for.

```bash
stokesmesh quality . --worst 10 --json quality.json
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--worst` | whole number | 5 | places for each |
| `--json` | file | printed | where it goes |

### advise

What is wrong with a mesh, where, and what to try; read it after every mesh.

```bash
stokesmesh advise . --json
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--json` |  | lines to read | as JSON |

### layers-seen

How many layers each wall has, how high the first is, and on how much of the wall.

```bash
stokesmesh layers-seen .
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--json` |  | lines to read | as JSON |

### commands

Every command and option, what each does and an example.

```bash
stokesmesh commands fill
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--json` |  | lines to read | as JSON, for programs |
| `--markdown` |  | lines to read | as the page docs/COMMANDS.md |

### fit-check

Whether the mesh follows the part's sharp edges, and where it does not.

```bash
stokesmesh fit-check . --surface part.stl --within 0.1
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--surface` | file | needed | the STL file |
| `--angle` | degrees | 30 | edges that turn by more are kept sharp; larger keeps fewer |
| `--within` | number | 0.1 | as near as this counts, as a share of the cell there |
| `--stop` |  | off | end with an error if an edge is missed, for scripts |

## Making it better

### improve

Points moved until no face is over the limits.

```bash
stokesmesh improve . --whole --rounds 5
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--non-orthogonality` | degrees | 65 | faces over it are repaired; checkMesh warns at 70 |
| `--skewness` | number | 3.5 | faces over it are repaired; checkMesh fails at 4 |
| `--tries` | whole number | none | while cells miss what flow solvers ask for, up to so many more rounds, each kept only if it helps |
| `--minutes` | number | 2 | the longest one such round may take; it stops with what it has by then |
| `--ask` |  | off | ask at the terminal after each round: keep it, improve it, or go back; the meshers do this when they are done |
| `--passes` | whole number | 20 | rounds; it stops by itself when nothing helps any more |
| `--hold-boundary` |  | off | points on the walls stay where they are |
| `--join` |  | off | cells that stay turned over or skewed go into a neighbour or are divided |
| `--whole` |  | off | not only the faults: angles, skewness, bent faces and jumps in size all get smaller |
| `--weights` | four numbers | 1,1,1,1 | with --whole, what each of these counts for: angle, skewness, bent faces, jumps in size |
| `--rounds` | whole number | 5 | with --whole, how often every point has its turn |
| `--small` | share | off | first take out edges and cells smaller than this share of those next to them, 0.2 say |
| `--walls-too` |  | off | with --whole and --small, layers may change too, and with --whole points slide along the walls |
| `--orthogonal-quality` | number | 0.15 | cells under it are repaired; flow solvers ask for 0.1 |
| `--volume-ratio` | number | 50 | neighbours whose volumes differ more are repaired; flow solvers ask for 100 at most |
| `--flatness` | number | 0.8 | net area of a face over that of its surface; faces that wind up and down further than this are repaired, 0 leaves them |
| `--pyramid` | number | 0.01 | the smallest pyramid from a cell's middle to a face, as a share of the cell |
| `--cores` | whole number | all | threads; the mesh is the same |

### morph

A whole patch moved, turned or scaled, and the cells around it with it: a new shape without a new mesh.

```bash
stokesmesh morph . --patch flap --turn 0,1,0 5 --about 0.8,0,0
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--patch` | name | needed | the patch that moves |
| `--by` | x,y,z | none | how far; a few cells at a time keeps the quality |
| `--scale` | number or x,y,z | 1 | larger or smaller, from --about |
| `--turn` | axis degrees | not turned | turned about this axis, 0,0,1 say, through --about |
| `--about` | x,y,z | 0,0,0 | the point that stays where it is |
| `--hold` | a,b | patches not touching it | patches that stay where they are |

### refill

One bad pocket taken out and filled again.

```bash
stokesmesh refill . --around 0.12,0.03,0 --radius 0.004
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--around` | x,y,z | needed | its middle: a place that advise names |
| `--radius` | length | needed | three or four cells |

### merge-cells

One bad cell made part of its best neighbour.

```bash
stokesmesh merge-cells . --near 0.12,0.03,0
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--near` | x,y,z | a list of numbers | its place, as advise and quality give it |

### move-point

One point moved; refused where a face would turn the wrong way.

```bash
stokesmesh move-point . --near 0.12,0.03,0 --by 0,0,1e-4
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--near` | x,y,z | a number | the place of the point |
| `--by` | x,y,z | none | how far |
| `--to` | x,y,z | none | or the new place |

### merge-points

A point brought together with the closest one it has an edge to: a short edge goes.

```bash
stokesmesh merge-points . --near 0.12,0.03,0
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--near` | x,y,z | two numbers | the place of the point |

## Cells

### convert

Cells turned into other shapes; say which with one of these.

```bash
stokesmesh convert . --hex-core --walls wall --rows 3
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--standard-shapes` |  | off | polyhedra are divided until only tetrahedra, pyramids, prisms and hexahedra are left, for solvers without polyhedra |
| `--hex-core` |  | off | hexahedra inside, tetrahedra near the --walls |
| `--walls` | a,b | needed with --hex-core | the walls |
| `--rows` | whole number | 3 | with --hex-core, rows of tetrahedra beside the walls |
| `--layers` | whole number | 0 | with --hex-core, layers that stay as they are |
| `--tetrahedra` |  | off | tetrahedra only |
| `--all-hex` |  | off | every cell divided into hexahedra: many more, and more skewed |

### keep

Part of the mesh, the rest gone.

```bash
stokesmesh keep . --box 0,0,0 0.5,1,1 -o ../half
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--cell-zone` | name | none | the cells of this zone |
| `--box` | low high | none | or those with their middle in the box between these two corners |
| `--patch` | name | cut | the patch for the faces laid open |

## From a surface mesh that stays as it is

Gmsh fills the space; it has to be on the PATH.

### fill

The volume from the surface mesh, which stays as it is.

```bash
stokesmesh fill . --surface even.stl --with poly-hexcore --walls wall,blade --layers 8 --first 1e-4
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--with` | tetrahedra \| hexcore \| polyhedra \| poly-hexcore \| hexahedra | tetrahedra | the cells: polyhedra and poly-hexcore are the most accurate at walls and the fewest |
| `--walls` | a,b | none | solids that are walls; layers grow from these |
| `--walls-except` | a,b | none | instead of --walls: every solid is a wall but these, the inlets and outlets; with fill-bodies also whole bodies, which get no layers |
| `--strict` |  | off | stop, and make no mesh, where the layers of a wall would run out beside a solid that goes on just as flat |
| `--layers` | whole number | 0 | thin cells on the walls |
| `--first` | length | needed with --layers | height of the first layer |
| `--ratio` | number | 1.2 | each layer over the one before; above 1.3 costs accuracy |
| `--thickness` | length | from --ratio | height of all layers together |
| `--layers-on` | a,b n h1 ratio | none | other layers on these walls, repeated: how many, height of the first, ratio |
| `--bare` | a,b | none | walls without layers |
| `--largest` | length | 4 triangles | the largest cube inside |
| `--growth` | number | 0.3 | how fast cubes grow away from the walls; smaller makes more cells |
| `--rows` | number | 2 | other cells between the walls and the cubes; more is smoother |
| `--finer` | place size, repeated | none | cells no larger than size in a box, ball, cylinder or cone, or near a solid: a wake behind a body. Give surface-remesh the same |
| `--square` | a,b | none | solids that make a box square to the axes round everything; cubes fill up to its sides, but for the ground round a body that stands on one |
| `--same-sides` | a,b | none | sides made alike by surface-remesh stay so, layers and all; then pair-sides --patches a,b |
| `--as-made` |  | off | leave the repairs out |
| `--tries` | whole number | none | while cells miss what flow solvers ask for, up to so many more rounds, each kept only if it helps |
| `--minutes` | number | 2 | the longest one such round may take; it stops with what it has by then |
| `--yes` |  | off | keep the mesh without asking; in a script or a log there is no question anyway |
| `--non-orthogonality` | degrees | 65 | faces over it are repaired; checkMesh warns at 70 |
| `--skewness` | number | 3.5 | faces over it are repaired; checkMesh fails at 4 |
| `--cores` | whole number | all | threads; the mesh is the same |
| `--surface` | file | needed | the STL file |
| `--symmetry` | a,b | none | solids that become symmetry planes |
| `--only-surface` |  | off | write the surface mesh alone, to look at in ParaView |
| `--cover` | name | cover | the name for openings that surface-wrap covered; they become a wall |
| `--orthogonal-quality` | number | 0.15 | cells under it are repaired; flow solvers ask for 0.1 |
| `--volume-ratio` | number | 50 | neighbours whose volumes differ more are repaired; flow solvers ask for 100 at most |
| `--flatness` | number | 0.8 | net area of a face over that of its surface; faces that wind up and down further than this are repaired, 0 leaves them |
| `--pyramid` | number | 0.01 | the smallest pyramid from a cell's middle to a face, as a share of the cell |
| `--filler` | way | automatic | what makes the tetrahedra: gmsh, own (needs no Gmsh), or automatic: Gmsh, and our own where it is missing or fails |
| `--gmsh` | program | gmsh | where Gmsh is, if not on the PATH or in a folder gmsh beside this program |

### fill-bodies

Several bodies that touch, with the same faces on both sides of the walls between them. Takes the options of surface-remesh and of fill as well; a solid of one body only is body/solid.

```bash
stokesmesh fill-bodies . --regions water,metal --length 0.01 --with poly-hexcore --walls water/metal --layers 5 --first 2e-4
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--regions` | a,b,c | needed | the bodies, from constant/geometry/body_&lt;name>.stl |
| `--length` | length | needed | edges of the triangles |
| `--on` | solid length | none | another length on one solid; repeat for more |

## Swept meshes

In between, cartesian2DMesh runs.

### sweep-prepare

First step of a swept mesh: finds the direction and writes the outline as a ribbon for cartesian2DMesh.

```bash
stokesmesh sweep-prepare duct.stl -o ribbon.stl --size 0.005
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--size` | length | needed | edges along the outline |
| `--direction` | x,y,z | found | the way to sweep |
| `--thin` |  | off | along the shortest side, for a plate |

### blocks

Structured hexahedra, for a body square to three directions or one outline carried through.

```bash
stokesmesh blocks . --surface duct.stl --size 0.01 --first 5e-4 --walls wall
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--surface` | file | needed | the STL file |
| `--size` | length | needed | the cells |
| `--first` | length | even cells | height of the first cell at the walls |
| `--ratio` | number | 1.2 | each cell over the one before, from the walls |
| `--along` | length | --size | cells along the length |
| `--walls` | a,b | none | solids that are walls |
| `--symmetry` | a,b | none | solids that become symmetry planes |
| `--zones` | name=b.stl,... | none | a cell zone inside each of these closed surfaces |
| `--most` | whole number | 50000000 | stop if there would be more cells than this |

### sweep-finish

Last step of a swept mesh: the 2D mesh carried through the body.

```bash
stokesmesh sweep-finish . --surface duct.stl --layers 40 --walls wall
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--surface` | file | needed | the STL file |
| `--layers` | whole number | needed, or --size | cells along the sweep |
| `--size` | length | needed, or --layers | how long they are |
| `--ratio` | number | 1 | each over the one before |
| `--both-ends` |  | off | with --ratio, short at both ends |
| `--walls` | a,b | none | solids that are walls |
| `--flat` | name | off | with --layers 1, both ends as one empty patch, for a run in 2D |

## The whole mesh

### move

The whole mesh scaled, turned, mirrored and moved, in that order.

```bash
stokesmesh move . --scale 0.001
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--scale` | number or x,y,z | 1 | 0.001 for millimetres to metres |
| `--turn` | axis degrees | not turned | turned about this axis, 0,0,1 say, through --about |
| `--mirror` | x,y,z | none | mirrored on the plane with this normal, through --about |
| `--about` | x,y,z | 0,0,0 | the point that stays where it is |
| `--by` | x,y,z | not moved | how far |

### multiply

Every cell split at its corners, a cube into eight: a very large mesh, or a finer one to compare with.

```bash
stokesmesh multiply . -o ../fine --levels 1 --check
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--levels` | whole number | 1 | how many times over; each makes about eight times the cells |
| `--check` |  | off | check every piece, and that the pieces of a decomposed mesh fit |
| `--dry` |  | off | make and check, and write nothing |
| `--as-made` |  | off | without the repairs where the first mesh's cells are not convex |
| `--ascii` |  | off | text instead of OpenFOAM's binary format, three times the size |
| `--labels` | 32 or 64 | 32 | how long whole numbers are in the binary format: as OpenFOAM was built |

### repeat

Copies of the mesh side by side, joined where they touch.

```bash
stokesmesh repeat . --count 6 --turn 0,0,1 60
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--count` | whole number | needed | how many, with the first |
| `--by` | x,y,z | none | from one to the next |
| `--turn` | axis degrees | none | or turned from one to the next, through --about |
| `--about` | x,y,z | 0,0,0 | the point that stays where it is |
| `--tolerance` | length | a tenth of the shortest edge | points nearer than this are one |

### reflect

The mesh and its mirror image as one.

```bash
stokesmesh reflect . --normal 0,1,0
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--normal` | x,y,z | needed | of the plane of symmetry |
| `--about` | x,y,z | 0,0,0 | the point that stays where it is |
| `--tolerance` | length | a tenth of the shortest edge | points nearer than this are one |

### join

This mesh and others as one, where their faces match.

```bash
stokesmesh join . ../second ../third -o ../whole
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--tolerance` | length | a tenth of the shortest edge | points nearer than this are one |

### insert

A body meshed by itself put into another mesh, as often and wherever you like, without meshing it again.

```bash
stokesmesh insert . --mesh ../valve --outer shell --by 0.4,0,0 --turn 0,0,1 30 --zone valve
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--mesh` | case | needed | the body's own mesh, with a small volume round it |
| `--outer` | a | needed | the patch that is the whole outside of that volume; it goes away |
| `--by` | x,y,z | not moved | where it goes |
| `--turn` | axis degrees | not turned | turned about this axis, 0,0,1 say, through --about |
| `--zone` | name | none | a cell zone of the body's cells |
| `--room` | number | 1 | the gap between the two, in cells |
| `--region` |  | off | --mesh is a region of this case |
| `--about` | x,y,z | 0,0,0 | the point that stays where it is |
| `--as-made` |  | off | leave the repairs out |
| `--non-orthogonality` | degrees | 65 | faces over it are repaired; checkMesh warns at 70 |
| `--skewness` | number | 3.5 | faces over it are repaired; checkMesh fails at 4 |
| `--orthogonal-quality` | number | 0.15 | cells under it are repaired; flow solvers ask for 0.1 |
| `--volume-ratio` | number | 50 | neighbours whose volumes differ more are repaired; flow solvers ask for 100 at most |
| `--flatness` | number | 0.8 | net area of a face over that of its surface; faces that wind up and down further than this are repaired, 0 leaves them |
| `--pyramid` | number | 0.01 | the smallest pyramid from a cell's middle to a face, as a share of the cell |
| `--filler` | way | automatic | what makes the tetrahedra: gmsh, own (needs no Gmsh), or automatic: Gmsh, and our own where it is missing or fails |
| `--gmsh` | program | gmsh | where Gmsh is, if not on the PATH or in a folder gmsh beside this program |

### extrude

New cells on top of a patch: a longer inlet, a plate on a wall.

```bash
stokesmesh extrude . --patch outlet --thickness 0.5 --layers 20 --ratio 1.1
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--patch` | name | needed | the patch, which ends up on the far side |
| `--thickness` | length | needed | of all the new cells together |
| `--layers` | whole number | 1 | how many cells |
| `--ratio` | number | 1 | each over the one before |
| `--along` | x,y,z | square to the patch | one direction for all of it |

## Bodies meshed one at a time

### region-start

For bodies meshed one at a time: a body's meshDict becomes the case's.

```bash
stokesmesh region-start . --name metal
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--name` | name | needed | system/&lt;name>/meshDict becomes system/meshDict |

### region-store

The mesh just made put away as a body's.

```bash
stokesmesh region-store . --name metal
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--name` | name | needed | constant/polyMesh becomes constant/&lt;name>/polyMesh |

### bodies

Several bodies meshed at the same time, instead of region-start, a mesher and region-store for each.

```bash
stokesmesh bodies . --body water cartesianMesh --body metal tetMesh --improve 65 3.5
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--body` | name mesher | needed | a body, and the program that meshes it; repeat for more |
| `--cores` | whole number | 1 | cores for each of them |
| `--mark` | degrees | off | mark sharp edges first, with surfaceFeatureEdges |
| `--improve` | degrees skewness | off | then improve each mesh to these limits |

### couple

Bodies meshed one at a time joined, whether or not their faces match.

```bash
stokesmesh couple . --regions water,metal
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--regions` | a,b,c | needed | the bodies; they meet at patches named a_to_b and b_to_a |

## Bodies meshed as one, then cut apart along the walls they share

### share

One mesh of a flow and its solids cut apart along the walls between them, with the same faces on both sides.

```bash
stokesmesh share . --regions water,metal
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--regions` | a,b,c | needed | the bodies, from constant/geometry/body_&lt;name>.stl; the last needs none |
| `--angle` | degrees | 30 | edges that turn by more are kept sharp; larger keeps fewer |
| `--non-orthogonality` | degrees | 65 | faces over it are repaired; checkMesh warns at 70 |
| `--skewness` | number | 3.5 | faces over it are repaired; checkMesh fails at 4 |
| `--orthogonal-quality` | number | 0.15 | cells under it are repaired; flow solvers ask for 0.1 |
| `--volume-ratio` | number | 50 | neighbours whose volumes differ more are repaired; flow solvers ask for 100 at most |
| `--flatness` | number | 0.8 | net area of a face over that of its surface; faces that wind up and down further than this are repaired, 0 leaves them |
| `--pyramid` | number | 0.01 | the smallest pyramid from a cell's middle to a face, as a share of the cell |

### layers-start

A body's mesh taken out, for generateBoundaryLayers to grow layers in.

```bash
stokesmesh layers-start . --name water
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--name` | name | needed | the body |

### layers-finish

And put back with its layers; the walls it shares stay as they were. Then couple again.

```bash
stokesmesh layers-finish . --name water
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--name` | name | needed | the body |
| `--non-orthogonality` | degrees | 65 | faces over it are repaired; checkMesh warns at 70 |
| `--skewness` | number | 3.5 | faces over it are repaired; checkMesh fails at 4 |
| `--orthogonal-quality` | number | 0.15 | cells under it are repaired; flow solvers ask for 0.1 |
| `--volume-ratio` | number | 50 | neighbours whose volumes differ more are repaired; flow solvers ask for 100 at most |
| `--flatness` | number | 0.8 | net area of a face over that of its surface; faces that wind up and down further than this are repaired, 0 leaves them |
| `--pyramid` | number | 0.01 | the smallest pyramid from a cell's middle to a face, as a share of the cell |

## Boundary

### split-patch

Part of a patch given another name, or a patch divided at its edges.

```bash
stokesmesh split-patch . --patch wall --box 0,0,0 0.1,1,1 --name heater
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--box` | low high | none | faces with their middle in it go to --name, a new patch or one that is there |
| `--angle` | degrees | none | divided where faces turn by more than this |
| `--patch` | name | needed | the patch |
| `--name` | name | needed with --box | the patch that they go to |

### merge-patches

Several patches made one.

```bash
stokesmesh merge-patches . wall1,wall2,wall3 --into walls
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--into` | name | needed | its name |

### rename-patch

Another name for a patch.

```bash
stokesmesh rename-patch . patch0 inlet
```

### patch-type

Another type for a patch: wall, patch, symmetry, empty.

```bash
stokesmesh patch-type . blade wall
```

### pair-sides

Two sides made a periodic pair (cyclic): what leaves by one comes in by the other.

```bash
stokesmesh pair-sides . --patches side_a,side_b
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--patches` | a,b | needed | the two; one has to be the other turned or moved |

### zone-from-plane

The faces that lie in a plane as a face zone, for a fan or a porous jump.

```bash
stokesmesh zone-from-plane . --name fan --point 0.5,0,0 --normal 1,0,0
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--name` | name | needed | the zone |
| `--point` | x,y,z | needed | on the plane |
| `--normal` | x,y,z | needed | of the plane |
| `--box` | low high | everywhere | only what has its middle in the box between these two corners |

### zone-from-patch

The faces of a patch as a face zone.

```bash
stokesmesh zone-from-patch . --patch outlet --name outletFaces
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--patch` | name | needed | the patch |
| `--name` | name | needed | the zone |

### cut-plane

Cells cut in two by a plane, so that faces lie on it.

```bash
stokesmesh cut-plane . --point 0.5,0,0 --normal 1,0,0 --name middle
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--point` | x,y,z | needed | on the plane |
| `--normal` | x,y,z | needed | of the plane |
| `--box` | low high | everywhere | only what has its middle in the box between these two corners |
| `--name` | name | plane | the face zone they go to |
| `--wall` | patch | none | or a wall of no thickness in this patch |

### open-faces

A face zone made a wall of no thickness.

```bash
stokesmesh open-faces . --zone baffle --patches front,back
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--zone` | name | needed | the face zone |
| `--patches` | a,b | the zone's name | the patches for its two sides |
| `--type` | type | wall | of these patches |
| `--apart` |  | off | the two sides get points of their own, but for where the wall ends inside the mesh |

## Surfaces

STL files instead of a case.

### surface-check

Whether a surface can be meshed: closed, no crossings, no folds, no slivers.

```bash
stokesmesh surface-check part.stl
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--json` | file | printed | where the result goes |

### surface-details

What is small, sharp or loose on a surface, how large and where, and what takes it away.

```bash
stokesmesh surface-details part.stl --size 0.001 --json small.json
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--size` | length | a hundredth of the part | edges, walls and gaps below it are listed |
| `--angle` | degrees | 20 | edges sharper than this are listed |
| `--most` | whole number | 20 | places of each kind |
| `--json` | file | printed | where the result goes |

### surface-clean

Points merged, doubled triangles dropped, small holes closed and small pieces gone, each by size.

```bash
stokesmesh surface-clean part.stl -o clean.stl --merge 1e-5 --holes 0.02 --pieces 0.005
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--merge` | length | off | points nearer than this become one: closes cracks between faces |
| `--holes` | length | off | openings up to this wide are closed; inlets are wider |
| `--pieces` | length | off | pieces up to this large go: bolts, burrs, leftovers |
| `--outer-only` |  | off | pieces inside others go, for flow round the outside |

### surface-orient

All triangles facing the right way.

```bash
stokesmesh surface-orient part.stl -o part.stl
```

### surface-wrap

A closed surface round a leaky or overlapping one.

```bash
stokesmesh surface-wrap all.stl -o wrap.stl --size 0.6 --on car 0.01 --inside 3,3,0.4
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--size` | length | needed | triangles of the new surface; smaller follows the part closer |
| `--on` | solid length | none | a smaller size round one solid, as a vehicle in a wind tunnel; repeat for more |
| `--growth` | number | 0.3 | how fast the size grows away from those solids |
| `--sheet` | solid length | none | this thickness for a solid without any, as a baffle; 2 to 3 times the size there; repeat for more |
| `--gap` | length | 0 | openings up to this wide are covered |
| `--inside` | x,y,z | outside | wrap from this place inside |
| `--box` | low high | everywhere | only gaps in the box between these two corners are covered |

### surface-leak

The widest way out of a surface that should be closed, and how wide it is.

```bash
stokesmesh surface-leak part.stl --size 0.005 --inside 0,0,0.1
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--size` | length | needed | of the grid it looks on; narrower leaks are not seen |
| `--inside` | x,y,z | needed | a place that should be shut in |
| `--gap` | length | 20 times --size | the widest that is measured |
| `--json` | file | printed | where the result goes |

### surface-remesh

Even triangles, the surface mesh that fill starts from.

```bash
stokesmesh surface-remesh part.stl -o even.stl --length 0.01 --on blade 0.004
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--length` | length | needed | edges of the triangles: half of it makes 4 times the triangles, about 8 times the cells |
| `--on` | solid length | none | another length on one solid; repeat for more |
| `--finer` | place size, repeated | none | cells no larger than size in a box, ball, cylinder or cone, or near a solid: a wake behind a body. Give surface-remesh the same |
| `--growth` | number | 0.3 | how fast lengths grow away from a finer solid; smaller is smoother and makes more cells |
| `--bend` | degrees | off | triangles get shorter where the surface turns by more than this along one |
| `--shortest` | length | a tenth of --length | no edge is made shorter by --bend, --clearance or --across |
| `--across` | number | off | at least so many triangles across a narrow flat face between two sharp edges, such as the edge of a thin part; 3 or 4 where flow meets it |
| `--clearance` | number | 0.25 | how much of the room between two close walls a flat triangle on a curved one may cut off: triangles there get shorter until it is so; 0 leaves them long |
| `--same-sides` | a,b | none | the two sides of one passage of many, each the other turned or moved: the same triangles on both, for a periodic pair |
| `--quads` |  | off | triangles in pairs as squares, for fill --with hexahedra; one length everywhere |
| `--angle` | degrees | 30 | edges that turn by more are kept sharp; larger keeps fewer |
| `--passes` | whole number | 6 | rounds of evening out |

### surface-pinch

Tiny steps, edges and slivers of the CAD model closed up.

```bash
stokesmesh surface-pinch even.stl -o even.stl --size 0.0005
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--size` | length | needed | the largest detail that goes |
| `--angle` | degrees | 30 | edges that turn by more are kept sharp; larger keeps fewer |

### surface-align

Turned so that a flat patch faces along an axis: cells of cartesianMesh then lie along it.

```bash
stokesmesh surface-align part.stl -o aligned.stl --patch floor
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--patch` | name | needed | the flat patch |

### align-back

The mesh of a surface from surface-align turned to where the part was.

```bash
stokesmesh align-back . --surface aligned.stl
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--surface` | file | needed | what surface-align wrote |

### surface-thicken

A sheet made a plate, half to each side.

```bash
stokesmesh surface-thicken sheet.stl -o plate.stl --thickness 0.002
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--thickness` | length | needed | how thick |

## Files

### export

The mesh for other programs.

```bash
stokesmesh export . --fluent mesh.msh
```

| Option | Takes | Without it | What it does |
|---|---|---|---|
| `--su2` | file | off | for SU2 |
| `--fluent` | file | off | as an ASCII .msh file: every cell zone by its name, and coupled walls round the solid ones |
| `--solids` | a,b | those called solid or metal | cell zones that are solid, for --fluent and --cgns |
| `--cgns` | file | off | as CGNS, for ParaView and others: every cell zone by its name |
