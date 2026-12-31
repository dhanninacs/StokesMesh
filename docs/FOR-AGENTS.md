# For agents and scripts

`stokesmesh` can be steered by a program: it says what there is to change, and after each mesh what is wrong, where, and what
to try. Everything is files and arguments. The question that the meshers end with is for people: it comes only where input and
output are a terminal, goes away by itself after a minute, and never with `STOKESMESH_ASK=no`.

```bash
stokesmesh commands --json          # every command; those of the loop below with each option, what it takes and what it does
stokesmesh commands fill            # one of them, to read
stokesmesh advise . --json          # what is wrong with the mesh in this case, the worst first
stokesmesh layers-seen . --json     # how many layers each wall really has, how high, and on how much of it
```

`advise` gives `sound` (whether `checkMesh` would pass) and `problems`: `what`, how many, the `worst` value and its `limit`,
`at` which point, `near` which patch, and what to `try`, the most likely first. An empty list means go on. `walls` has the
layers as they are in the mesh, whichever mesher made them: the share of the wall they cover (`covered`), the usual, fewest
and most, the height of the `first` and of all together (`total`), and a place without any (`bare_at`). It is measured, not
what was asked for.

Every command and option with an example is in [COMMANDS.md](COMMANDS.md), and every `meshDict` setting in [MESHDICT.md](MESHDICT.md).

## The loop

1. **Look at the surface.** `surface-check a.stl --json s.json`. Not closed or crossing: `surface-wrap`, with
   `--on part l` for a part in a large room and `--sheet baffle t` for a wall drawn without a thickness. Slivers (`under_ten_degrees`): `surface-pinch`.
2. **Make the surface mesh.** `surface-remesh a.stl -o s.stl --length l`, with `--on wall l2` where cells have to be small.
   If it says that a triangle is very narrow, `surface-pinch s.stl -o s.stl --size l/4`: such triangles are what makes cells
   come out inside out.
3. **Fill it.** `fill . --surface s.stl --with polyhedra --walls a,b --layers 8 --first h1`. Or use `cartesianMesh`, `tetMesh`
   or `pMesh` with a `meshDict` (see [SETTINGS.md](SETTINGS.md)).
4. **Better it.** `improve . --tries 3 --minutes 1` goes on while cells miss what flow solvers ask for and it helps, and never
   leaves a worse mesh. `quality . --json q.json` has the counts under `targets`; `fill` takes `--tries` itself.
5. **Ask.** `advise . --json`. For a problem, take the first thing to try, and mesh or mend again.
6. **Stop** when it is `sound` and what is left does not matter to you, or after a few rounds without a change.

## What to change for what

| You see | Change |
|---|---|
| Too many cells | a longer `--length`; `--with poly-hexcore`; a larger `--growth` |
| A narrow place with one cell across | `--on` with a third of its width on the walls there |
| A film: a gap far thinner than its walls are wide | `blocks` for that part, with `--first` ([FILLING.md](FILLING.md)); `fill` leaves one flat cell across it |
| Too coarse in a wake, a jet or a gap | `--finer place size` for both `surface-remesh` and `fill`: a box, ball, cylinder or cone, or `near:` a solid ([FILLING.md](FILLING.md)) |
| Curves with corners | `--bend 15 --shortest l/5` |
| Thin parts with square edges in the flow | `--across 3` |
| A much larger or finer mesh than fits in memory | `multiply` after `decomposePar`: every cell of each piece split in eight, one piece at a time ([SCALING.md](SCALING.md)) |
| The same body somewhere else | `insert`: its own mesh put into the background at another place or angle |
| `pair-sides` says the sides do not have the same faces | `--same-sides a,b` for both `surface-remesh` and `fill` ([FILLING.md](FILLING.md)) |
| Skewed or inside-out faces at one spot | `surface-pinch` before `surface-remesh`, and after it with a quarter of its `--length`; then `refill --around` that spot |
| A dirty surface: holes, specks, cracks | `surface-details` says what is there, how large and where; `surface-clean --merge --holes --pieces` takes it away by size. Keep `--holes` below the inlets' width |
| One bad cell left | `merge-cells --near` its place, or `merge-points --near` for a short edge; `check` again after each |
| The same part, slightly different | `morph` moves, turns or scales one patch; the cells follow |
| Slanted faces in corners | fewer `--layers`, or a smaller `--thickness` |
| A jump from the layers to the cells above | `--ratio`, or a larger `--first` |
| Cells should end along a line on a smooth wall | `surfaceFeatureEdges part.stl part.fms -angle 30 -lines file` |
| One wall needs thinner layers than another | `--layers-on wall count first ratio`, repeated |
| Wrong y+ | `--first` in proportion: half the height, half the y+ |

**Change one thing at a time**, and keep the numbers of each round: the way back is often the best way on.

A mesh that passes is not a mesh that is fine enough. Make a second one with 0.7 of `--length` and see whether your answer
moves.
