# The sampler retains its starting time circle
26 December 2026 | Corrected universe screen

**Decision. The first geometry screen did not pass.** The chains disagree about shape even when they agree closely on volume. There is no equilibrium result on crumpling, dimension or de Sitter. The next useful target is a reversible change in the length of a loop winding around the time circle, with no change to the weight.

## What ran

I used the audited u_checked.c through screen.c. The corrected step() and acceptance weights were unchanged. All histories have topology S³ × S¹. The initial geometries have layers. The simulation imposes no subsequent layer map. The equal absolute lengths, local causal test, one channel per triangle, symmetry measure and choice of topology remain assumptions. The weight uses K₀ = ln 4, volume penalty .0005 and a common frozen K₄ = .8 chosen from the earlier smoke test. This last choice allows actual volumes to differ from targets. This is a controlled-volume Euclidean test. Sampler sweeps have no interpretation as physical time.

The first 15 runs used three starts at five target volumes. Each had 2,000 sweeps. Six continued for 12,000 more. Three additional 2,000-sweep controls matched the initial time circumference. A sweep has as many proposals as the target volume. The 18 trajectories total 199,680,000 proposals. The 48 midpoint and ending files all passed independent causal, arrow, wall and count checks. These checks complement the earlier restricted detailed-balance fixture. No separate replication of every full-ensemble proposal probability is claimed.

## Concentration decreases, but the starts disagree

Each entry is the average fraction of pieces incident on the single busiest vertex over the last 1,000 sweeps of the initial run. The spread starts triangulate a periodic product of two joined polygon cycles and a time circle. The small starts each use the boundary of a 4-simplex as initial space.

| Target pieces | Spread | Small, 3 intervals | Small, 6 intervals |
|---:|---:|---:|---:|
| 512 | 20.50% | 25.55% | 19.39% |
| 1,024 | 12.95% | 22.96% | 17.18% |
| 2,048 | 7.71% | 17.29% | 11.01% |
| 4,096 | 5.95% | 12.98% | 10.82% |
| 8,192 | 3.41% | 8.93% | 7.78% |

Only the spread start finished below the predeclared 5% screen at the largest size. It began at 1.95%. The mean realized piece counts there were 8,535, 8,285 and 8,293 respectively. The mean dual distances were 19.21, 11.74 and 13.00. Across five sizes a log-log fit of distance to realized volume gives effective dimensions 2.91, 4.50 (4.499 before rounding) and 5.14. Pooling yields 3.87, inside the 3.5 to 4.5 window. That average hides the disagreement. The spread start also varies its initial circumference with volume, so its slope depends on the initialization protocol.

At the 2,048 target after extending to 14,000 sweeps, even the last 6,000 sweeps tell different stories.

| Start | Mean pieces | Busiest vertex | Mean dual distance |
|---|---:|---:|---:|
| Spread | 2,173 | 9.64% | 11.07 |
| Small, 3 | 2,148 | 20.92% | 8.25 |
| Small, 6 | 2,167 | 12.35% | 9.43 |

The rank-normalized split diagnostic including folding is 1.08 for volume, 2.41 for vertex share and 2.54 for distance. The preliminary threshold was 1.10. The stricter independent geometry gates require more starts and convergence below 1.01 for a physical result. No de Sitter profile was fitted. The data are single trajectories per starting condition and size, with correlated observations. No equilibrium error bars are justified.

![Concentration and mean distance across sizes and through the long runs](fresh_screen.png)

## Why the starting time circle matters

In all 48 saved snapshots, the shortest edge loop winding an odd number of times around the circle retained its initial length. So did its shortest directed timelike counterpart. The small starts retained lengths 3 and 6. Spread starts retained 4, 8, 8, 8 and 16 in order of volume. The 8,192 spread endpoint even had zero clock-breaking triangles, despite the absence of a slice restriction. The small starts there had 2,098 and 1,339. Between-snapshot changes are unobserved.

winding.py derives the observable from the triangles and edges alone. Set a spanning tree to zero and solve the triangle parity equations over two elements. Exactly one free bit remains for each saved history. In the associated two-sheet cover, the shortest distance from a vertex to its other lift, minimized over vertices, measures the shortest odd loop. The directed version uses only forward arrows. validate_loops.py recovered all five known seed lengths after permuting vertex IDs and reversing the arrows. This is a topological length observable. It is not a calibrated cosmological clock.

A post hoc comparison at the same target and matching initial periods gave the following averages over sweeps 1,020 to 2,000. See matched_results.csv.

| Period | Mean distance, small / spread | Busiest share, small / spread | Mean pieces, small / spread |
|---:|---:|---:|---:|
| 3 | 8.57 / 8.22 | 17.29% / 9.88% | 2,143 / 2,399 |
| 6 | 10.38 / 9.70 | 11.01% / 8.96% | 2,154 / 2,320 |
| 8 | 11.67 / 11.06 | 15.81% / 7.71% | 2,113 / 2,310 |

Distance tracks the starting period closely in these pairs. Matching period alone leaves large differences in concentration and actual volume. The comparisons do not isolate a causal effect of circumference.

## An exact one-move obstruction on the saved histories

This argument concerns the **undirected shortest odd loop**. Each local move replaces a ball and identifies the two homology classes outside it.

1. Lengthening requires destroying every old shortest loop. A move that deletes edges removes either a single edge or edges incident on one vertex. For every vertex on one shortest loop, I deleted that vertex from the graph and found another shortest odd loop avoiding it, on each of 48 histories. Vertices outside the first loop already have a witness. No vertex lies on all shortest loops. Thus every move leaves at least one such old loop.
2. A subdivision cannot shorten the loop. Any two incident spokes through the new point can be replaced by at most two old edges via the subdivided face. A 3↔3 or relabelling keeps the graph. A removal reconstructing a face with three or more vertices restores no new edges. The only candidate shortcuts are 2→4 and undoing an edge subdivision.
3. For either shortcut x–y, an old two-step path x–m–y fixes the new edge's parity. A shorter odd loop requires an opposite-parity return path of length exactly g−2 where g is the old minimum. A shorter return would have beaten g already. one_move.py tests all candidate walls and possible removable edge midpoints in the double cover. This selects 13,375 flip sites and 150 inverse subdivisions across all 48 snapshots, counting repetitions across snapshots.
4. Every one of these 13,525 candidates would put two consecutive arrows x→v→y or y→v→x into one new simplex. The middle vertex would need both time signs. For flips this happens through all four wall vertices. For edge restorations a surviving link vertex supplies the witness. witness.py checks this directly. shortcut.py separately tries all three new edge labels and finds zero compatible assignments. The same simplex predicate accepts all 129,450 existing pieces across the snapshots.

Thus **no single legal proposal can change this length at these snapshots**. Intermediate geometries could admit such moves. This is neither an invariant proof for all histories nor a rejection of the underlying physics. A useful next experiment is a reversible sequence or block update with a verified change in this observable. Require a round trip, matched proposal probabilities, and mixing across initial periods at fixed couplings before increasing volume.

## Reproduction

Use a fresh directory retaining the archive's relative folder structure. Python uses NumPy, SciPy and Matplotlib. The build here used Zig cc on Windows. The driver uses the same included C file as the audit. Outputs use fresh names. Preserve existing outputs when repeating. See PLAN.md and matched_plan.md for the decisions made before the initial and secondary runs.

~~~sh
zig cc -O3 -march=native screen.c -o screen.exe
python -B launch.py 0 2000
python -B stats.py 0
python -B verify.py 0
python -B launch.py 1 12000 512 2048
python -B stats.py 1 512 2048
python -B verify.py 1
python -B matched.py
python -B winding.py 0
python -B winding.py 1
python -B validate_loops.py
python -B one_move.py
python -B shortcut.py
python -B witness.py
python -B figure.py
~~~

The b1 runs reload b0 endpoints with fresh random seeds. The initial sweep in each file records the starting state. Each observation averages dual distances to all other simplices from 32 independently sampled origins. The sampler and measurement random streams are separate. The detailed CSVs and signed geometries are included in the archive.
