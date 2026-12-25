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
| `ell_one_wall` | The same as a single patch, with the edges marked by `surfaceFeatureEdges` |
| `wedge` | Narrow angles |
| `pipe` | A curved wall meeting two flat ends |
| `gyroid` | Thin curved passages, as in a lattice heat exchanger |

Set `STOKESMESH_DIAGNOSTICS=1` to have the meshers write their own debug files into the case.
