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

`run_features.py` has one small case per feature and measures the result in the finished mesh: the height of the first
layer, the cells across a gap, the volume of a swept body.

## The layer methods compared

`classicCfMesh`, cfMesh's own method, is the default. Of the three it kept the sharp-edged block's shape exactly and took
a third to a tenth of the time. On the coarse lattice it left one badly skewed face, which `stokesmesh improve` settles.
The other two, `legacyEnhanced` and `constraintPlanner`, were tuned for blade passages, which these parts do not cover.

Set `STOKESMESH_DIAGNOSTICS=1` to have the meshers write their own debug files into the case.
