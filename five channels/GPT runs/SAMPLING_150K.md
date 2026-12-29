# What is slow in the four r = 5 runs?

28 December 2026. Read-only analysis of archived geometries and measurements. The first 150,000 new sweeps of each run give 750 observations 200 sweeps apart. The 800 pilot sweeps are excluded. No simulations, criteria or schedules were changed. These are exploratory diagnostics.

## Main finding

The trajectories do not yet give a common estimate of stuttering. Local pieces change rapidly around a small number of persistent vertices. Some of the connections carried by many pieces have long memory too. The smooth and rough trajectories both exhibit this persistence. It does not identify the equilibrium phase or prove that the sampler cannot reach other configurations.

## Agreement over sweeps 50,000 to 150,000

The diagnostic is rank-normalized split R-hat, taking the larger of the ordinary and folded readings. Values near one mean the between-chain and within-chain spreads look similar. A high value signals disagreement or drift. It cannot distinguish a poor update algorithm from a physical barrier, and a low value can miss a state all four starts failed to visit. The ongoing k4 feedback is another reason to interpret this as a diagnostic of these histories only.

| Quantity | Smooth 1 | Smooth 2 | Rough 1 | Rough 2 | All four R-hat |
|---|---:|---:|---:|---:|---:|
| Mean pinned N41 | 64001 | 64002 | 64000 | 63999 | 1.000 |
| Mean N32 | 48176 | 48236 | 48237 | 48244 | 1.017 |
| Mean vertices | 10712 | 10713 | 10707 | 10705 | 1.074 |
| Largest vertex share | 2.91% | 2.82% | 2.76% | 3.29% | 1.397 |
| Mean local amplitude U | .076 | .105 | .159 | .202 | 1.847 |

The last row uses the Rule 71 instantaneous strongest eight-layer amplitude, averaged to give U. L is a cross-validated window statistic and has no individual checkpoint values. The 0.135 and 0.165 thresholds for L do not apply to this row. In the last 50,000 of these sweeps, the corresponding R-hat values for peak share and amplitude are 1.577 and 2.017. Even within the two rough runs amplitude has R-hat 1.293 over the longer interval. See mixing_check.py and mixing_check.json.

## One ancestor, two starting geometries, four random streams

Both old controls C15 and C40 started at A5c_sweep500000.json. C21, the parent of H4, also came from A5c. The layer 64 vertex with key 17452146 was already the largest in A5c, in both old controls, at the pilot endpoints and at 150,000 in all four new runs. It led layer 64 at all 16 archived observations from each pilot endpoint through 150,000. It sometimes lost the overall lead. For example, in Smooth 1 it led overall at only five of the 16 observations.

Only 21 IDs from A5c appear in all four 150,000-sweep endpoints, with three common original direct neighbours of that vertex. Eight or nine of the ten busiest vertices in each new endpoint belonged to A5c. The engine allocates increasing vertex keys. Comparisons across branches only establish shared identity for keys present before branching. Labels are a way to track a history, not physical observables.

| Run | Neighbours at pilot end | At 150k | Neighbours in both | Identical incident 4-simplices at both |
|---|---:|---:|---:|---:|
| Smooth 1 | 650 | 606 | 30 | 0 |
| Smooth 2 | 650 | 588 | 35 | 0 |
| Rough 1 | 1069 | 635 | 29 | 0 |
| Rough 2 | 1069 | 617 | 36 | 0 |

Each incident simplex was matched by its five vertex IDs, independent of the simplex identifier. These endpoint comparisons allow disappearance and recreation in between. They show substantial local rearrangement. See ancestor.py, ancestry.json, turnover.py and turn_*.json.

## The slow connections

For each trajectory, count unique edges incident to one of the ten highest-order vertices in its pilot. The following cut at 100 incident pieces is descriptive. The complete bins are in edge_memory.json.

| Run | All initial edges seen again | Initial edges of order ≥100 seen again | Of those initial heavy edges, both endpoints survive | Still at order ≥100 |
|---|---:|---:|---:|---:|
| Smooth 1 | 209/4821 | 74/96 | 80 | 42 |
| Smooth 2 | 223/4821 | 79/96 | 83 | 44 |
| Rough 1 | 231/5937 | 88/113 | 91 | 48 |
| Rough 2 | 228/5937 | 84/113 | 88 | 42 |

The aggregate is 325/418 (78%) for initially heavy edges and 891/21516 (4%) overall. These are trajectory-edge observations, with repeated starting edges across replicas. The two groups differ substantially in endpoint survival. Conditional on both endpoints surviving, 325/342 heavy connections and 891/1001 connections overall are again present. Dense neighbourhoods can also recreate an edge, so this does not establish permanent connections. The old rough 64k M64 retained 100/137 heavy edges at 150k, yet its final 200k recorded L = .103.

## What the code allows

The H move code uses 2↔4, 2↔8, 3↔3 and 4↔6. In C:/cdt_phase_test/engine/src/triangulation.cpp only apply_82 removes a vertex and it requires exactly eight incident 4-simplices. A surviving vertex loses at most four incident pieces in a single accepted move. In the 8→2 move each surviving base vertex goes from six local pieces to two, and each tip goes from four to one. The 6→4 move can take a vertex from six to two. The other kinds change a surviving vertex's order by at most three. A vertex of order 3,000 therefore needs at least 748 order-reducing moves before removal, even with no regrowth. This counts accepted moves, not sweeps. Each sweep makes roughly N4 attempts.

The 4→2 and 6→4 moves delete edges of order four and six respectively. Edges lost with an order-eight vertex have order four or six. A surviving edge changes order by at most two per move, by the local incidence counts. Reaching order six from 100 therefore needs at least 47 reductions. A large vertex or edge can redistribute its order without being deleted.

The proposal factors agree with the elementary site counts. Per choice of move, a 2→8 site has probability 2/(5 N4) and its reverse 1/(N0+1). The 2→4 and 4→2 sites have equal incidence coefficients 2/5 and 4/10, and 4→6 and 6→4 have coefficients 4/10 and 6/10. The 3→3 sites are symmetric. This checks the displayed Hastings ratios, not a proof of ergodicity. In engine_z/born.cpp a sweep chooses a state-dependent number of attempts and k4 is adjusted every 40 sweeps. Fixed-parameter detailed balance per proposal does not by itself certify an exact stationary law for that protocol.

## Recommended discriminating test

Finish the authorized runs and read the same final half for each. Before inferring a phase from persistent disagreement, test a genuinely independent construction at the same size and couplings. Use a web with no A5c ancestry, not a relabelled or shifted descendant, and verify its provenance. For a sampler comparison, use the same fixed volume penalty and common frozen k4 after calibration, a fixed proposal count between records, and compare the baseline with a second reversible sampler. One candidate is replica exchange with auxiliary distributions biasing instantaneous alternation, leaving one target replica exactly unbiased. Require actual round trips between low and high alternation, recovery of the target distribution on small reference cases, and agreement of both starts in the target replica. The residence frequencies and autocorrelation of the target replica matter more than vertex ID turnover. No additional runs are authorized by this note.

A change of volume alone cannot isolate the source of the disagreement. A genuine phase barrier can itself produce slow sampling. The present results support withholding an equilibrium claim, including a claim of failure based solely on memory of the start.
