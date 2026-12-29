# Faster native sampler, 27 December 2026

The four current native chains stayed on their original executables. Benchmarks used one extra idle-priority process at a time and competed with production for CPU. The new executables can read the current Windows checkpoints. No changes to the model parameters, action, proposal frequencies, acceptance ratios, random generator, measurement schedule or period rule.

## Timed comparisons

Each row starts from a frozen production checkpoint and runs the original and optimized builds for the same 100 sweeps. First executable alternates between rows. Seconds include startup, checkpoint load and serialization, so use these figures as a short-run estimate. The wall measurements are especially sensitive to unrelated activity and Windows scheduling.

| Start and period | Original CPU | Fast CPU | CPU ratio | Original elapsed | Fast elapsed |
|---|---:|---:|---:|---:|---:|
| Even 10 | 8.750 | 4.062 | 2.15 | 19.36 | 13.59 |
| Humped 10 | 8.312 | 4.547 | 1.83 | 21.28 | 15.44 |
| Even 20 | 7.734 | 3.906 | 1.98 | 16.43 | 12.06 |
| Humped 20 | 8.828 | 4.125 | 2.14 | 27.99 | 11.76 |
| Total | 33.625 | 16.641 | 2.02 | 85.06 | 52.85 |

All four comparisons matched on checkpoint bytes except the eight elapsed-time bytes at offset 144. This includes geometry, free-vertex order, counters and random states. The volume, geometry, distance, and winding files and saved binary frames matched byte for byte. Two additional comparisons used archived outputs, the final 620 sweeps of the humped 2,048 production chain and the 100-sweep restart of the humped 4,096 twenty-interval pilot. These comparisons matched too. They are replay tests rather than independent physics samples. They do not prove equality for every possible trajectory.

## Where the work went

The first short instrumented replay attributed about 29% of measured exclusive cycles to time-arrow blocks and 25% to causal cones. Cycle counters here include possible preemption. Timing comparisons above use uninstrumented builds and Windows process CPU time.

- Store the two time-direction groups as bit masks per simplex. The existing signs check requires a complete bipartite set of temporal edges between non-neutral groups. Deleting the centre of a time-arrow block leaves the two opposite groups, with no unions when either group is empty. Recompute cached groups after simplex slot reuse and changes to labels, including rollback.
- For a vertex cone, each incident simplex contributes a clique within each colour. Bit sets collect these adjacencies and deduplicate mixed edges for the Euler check. A mixed tetrahedron has three mixed faces for a 1+3 split and four for 2+2. Use the original cone implementation for large groups, pending labels, and higher-dimensional faces. The bit width introduces no cut on vertex order.
- Look up incident simplices by scanning the smallest star in its original order. Save simplex IDs across a deletion batch. Sort small face keys with fixed compare-exchanges. A local face memo skips an exact duplicate only. A collision can trigger a redundant check.
- Size the face table for these small runs. There are at most 25 entries per live 4-simplex before sharing, below 262,144 at the 10,000-piece insertion guard. The existing driver still limits recorded frames to 6,000 simplices. The builds here target 2,048 or 4,096 only. Revisit all storage bounds before a size increase.

## Reproduction and handoff

From this directory run `python -B results.py` to recheck the six saved comparisons without sampling. Source snapshots and frozen inputs are in ref10, ref20 and frozen. Generated builds are in fast10 and fast20. lab.py and optimize.py generate them using the local Zig compiler with -O3 -march=native. The executables are specific to this PC. bench.py runs new pairs on the frozen snapshots. replay.py checks two archived restarts. events.jsonl records elapsed time and CPU time. Profiling builds p0, p1 and p2 are diagnostic only.

For a separate continuation block, advance.py selects the period from checkpoint size, requires an explicit target and writes only to a fresh directory. It verifies the interval totals, first harmonic, geometry counts, native weight and measurement cadence. Example from the frozen input, using a new output path each time

~~~powershell
python -B advance.py frozen/even4096x10.state private-replay-001 --target 4096 --sweeps 800
~~~

Keep the same chunk boundaries for comparisons. The runner does not enrol the replay in the live manifests. To deploy in production, use the tested executables at a verified checkpoint boundary with the corresponding existing controller and native settings. Preserve the live 10-layer fresh-start arguments for its original seed. Use the 20-layer controller for its 20-layer checkpoint. The 100,000-sweep limits, worker queue and current binaries were left untouched. No independent four-worker speed estimate yet.
