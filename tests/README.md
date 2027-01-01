# Tests

Parts defined by formulas, so their exact volume and corners are known.

```bash
source /opt/openfoam14/etc/bashrc
python3 tests/make_parts.py parts
python3 tests/run_parts.py parts work --against tests/expected.json
```

`run_parts.py` meshes each part and prints the time, the number of cells, `checkMesh`'s verdict, the volume lost and the
corners that have no mesh point on them. With `--against` it fails when a case no longer finishes, starts failing
`checkMesh`, misses more corners or loses more volume than the one recorded in `expected.json`.

| Part | What it tests |
|---|---|
| `ell` | Straight sharp edges, outer and inner corners, turned away from the cells |
| `dented` | A flat face with ten points standing out: edges as sharp as corners that are none |
| `ell_one_wall` | The same as a single patch, with the edges marked by `surfaceFeatureEdges` |
| `wedge` | Narrow angles |
| `pipe` | A curved wall meeting two flat ends |
| `gyroid` | Thin curved passages, as in a lattice heat exchanger |

```bash
python3 tests/run_features.py parts features            # every feature, or name some
cargo test --release --manifest-path rust/Cargo.toml    # the stokesmesh tool
```

```bash
python3 tests/run_benchmarks.py work --against docs/benchmarks    # the shapes other meshers are shown with; --list names them
```

`run_benchmarks.py` meshes the tutorials' shapes in several ways, all asked for the same lengths and layers, and fails when one
that passed `checkMesh` no longer does or its size changed by more than 15 %. `--save docs/benchmarks` records new figures.

`run_features.py` has one small case per feature and measures the result in the finished mesh: the height of the first
layer, the cells across a gap, the volume of a swept body.

```bash
python3 tests/run_repeat.py parts repeat
```

`run_repeat.py` meshes a part several times while `delays.c` holds random threads back, as another program on the same
computer would. It fails when two of the meshes differ, or when a mesher's waiting threads hold the processor for long.

```bash
python3 tests/run_parallel.py parts parallel
```

`run_parallel.py` meshes over MPI on up to eight processes, however few cores there are. It fails when a run hangs, or when
its mesh is not as good as the one that a single process makes.

## The point optimiser

```bash
wmake tests/volumeOptimizer && testVolumeOptimizer
```

It moves ten thousand points with the library's `volumeOptimizer` and with the same method written plainly. The points must
end at the same place to the last bit, in less than two thirds of the time.

## The mesh check against checkMesh

```bash
cargo build --release --manifest-path rust/Cargo.toml
python3 tests/run_check.py checks --stokesmesh rust/target/release/stokesmesh
```

`run_check.py` gives `stokesmesh check` and `checkMesh` the same meshes, sound ones and ones broken on purpose, and compares
the reports line by line. `--also` adds cases of your own.

`run_kinds.py` does the same with 29 kinds of mesh of any size, and times both programs: blocks, long ducts, thin wall layers,
two dimensions, wedges, periodic and sliding patches, zones, baffles, a region of its own, many pieces, many patches, cells
refined in place, tetrahedra, polyhedra, prisms, cfMesh's and snappyHexMesh's meshes with layers, compressed files, cells in
random order, and some of these with their points moved until checks fail.

```bash
python3 tests/run_kinds.py kinds --cells 3000 200000 --stokesmesh rust/target/release/stokesmesh
```

What differs by design:

- The openness of the boundary is reported. OpenFOAM 14 means to, but passes the limit where the mesh check expects
  something else, so its line never appears. It does not count as a failed check here either.
- Zones of points are not counted, sets of bad cells are not written, and `-allTopology` and `-allGeometry` have no
  counterpart. Use `checkMesh` for those, and for a mesh split over processors.
- Points whose coordinates are not numbers are a failed check.

## The layer methods compared

`classicCfMesh`, cfMesh's own method, is the default. Of the three it kept the sharp-edged block's shape exactly and took
a third to a tenth of the time. On the coarse lattice it left one badly skewed face, which `stokesmesh improve` settles.
The other two, `legacyEnhanced` and `constraintPlanner`, were tuned for blade passages, which these parts do not cover.

Set `STOKESMESH_DIAGNOSTICS=1` to have the meshers write their own debug files into the case.

## Large meshes

`scale.py` times the meshers from a quarter of a million to 50 million cells and writes down the peak memory, on Windows or
Linux, once OpenFOAM's environment is set:

```bash
python3 scale.py work                                               # everything, on all cores
python3 scale.py work --millions 1 5 10 --threads 1 4 8 --meshers cartesianMesh
```

It leaves out a size that would need more than 80 % of the computer's memory, judged by the sizes before it, and keeps
only the logs. The table is in `work/scale.csv` after every mesh, so it can be stopped at any time.
