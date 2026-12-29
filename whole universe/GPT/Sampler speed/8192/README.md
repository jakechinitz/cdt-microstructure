# Native sampler at 8,192 pieces

27 December 2026. The enlarged fast and reference binaries passed the tests below. The four live 4,096 chains keep their original files and schedule. No 8,192 production chain has been started.

## Matching runs

Each row covers the same 100 sweeps in both builds. The even trials started fresh and reloaded the checkpoint after sweep 10. The humped trials loaded archived 4,096 states and changed the target to 8,192. Their final sweep includes a saved binary frame.

| Layers | Start | Final pieces | Largest sampled volume | Largest sampled vertex order | Result |
|---|---|---:|---:|---:|---|
| 10 | Even | 8,210 | 8,242 | 331 | Both blocks match |
| 10 | Humped | 8,190 | 8,200 | 562 | Match |
| 20 | Even | 8,216 | 8,232 | 357 | Both blocks match |
| 20 | Humped | 8,196 | 8,200 | 630 | Match |

All six block comparisons were byte-identical for the checkpoint except for elapsed time at bytes 144 through 151. This includes the random generator, counters and geometry. All volume, geometry, distance, winding and binary frame files matched exactly. The existing stuttering reader recovered both final humped frames, with all vertices and signs matching the corresponding checkpoint rows and the same peak order as the volume logs.

Separate 4,096 replays against original production outputs passed at 10 layers (13,700 to 13,800) and 20 layers (15,300 to 15,400). Each comparison expanded only the archived checkpoint layout and excluded the same elapsed-time field.

These short checks test implementation agreement. They give no estimate of equilibration, stuttering or large-scale geometry.

## Storage and compatibility

The hard storage bound is 12,288 pieces. The frame array, traversal buffers, label audit and checkpoint layout use that bound. The triangle table has 262,144 slots, the fast face table has 524,288, and compile-time checks cover their worst-case occupancy. The vertex pool stays at 30,000. Local move limits including the 1,024-piece neighborhood guard remain in force. Revisit their impact if high-order vertices become common.

Use run.py to import a same-period legacy checkpoint. It adds zeroed slots after the old 6,000 records and preserves the trailing fields. New 10- and 20-layer checkpoints occupy 1,349,104 and 1,349,144 bytes, respectively. The 4,096 production controller still uses the older layout. Keep the directories separate.

## Recheck saved results

Run these from this directory with Python assertions enabled. Both commands reuse the completed outputs. The first requires NumPy and the existing Stutter directory. The second runs a replay if its saved verification record is absent.

```powershell
python -B audit.py suite_1798384989281650200
python -B legacy.py legacy_1798385306697223900
```

build.py records the source and executable hashes in each build directory. To repeat the full comparison in a fresh suite run `python -B -u verify.py`. For a single new 8,192 block use `python -B run.py NEW_DIRECTORY --layers 20 --sweeps 800 --even-seed 85431` or replace the seed option with `--checkpoint PATH_TO_STATE`. Use a fresh directory for each block. A block ends with next.state and verified.json after validation.
