# Grouping contact changes helps loop agreement but leaves volume unresolved

26 December 2026 | Native paired faces | Target 1,024 four-simplices

**Decision.** Hold the larger run. Four starts came closer on loop lengths with grouped proposals. They still disagree about geometry, especially how volume is distributed around a turn. The batches cost about 46% more total measured runtime than the earlier runs. They did not improve the rate of independent observations across the board. No de Sitter or equilibrium claim follows.

![Agreement and volume variation](agreement.png)

## Run comparison

See PLAN.md for the preflight and decision rules. These runs use the same four near-target starting webs and seeds as Free shortest loop, D = 10, free shortest winding L, the same paired-face extension, equal lengths and the same angular weight. With n vertices and M four-simplices, the log weight apart from symmetry counting remains

    n ln 4 − 0.8 M − 0.02 (M − 1024)².

The last two terms control volume. The proposal changes how often different histories are visited during a finite run. The physical sampling target is unchanged. Every run had 6,000 sweeps of 1,024 existing trials plus one batch every other sweep. The starts are matched, but draws diverge after the first batch.

The table compares rank-normalized split and folded R-hat over the late half, and the median across starts of estimated independent observations per measured second in that half. Lower R-hat is better. The screen required under 1.05 and at least 100 effective observations per chain. Estimates from short correlated runs are noisy. A constant series is conservatively assigned zero effective observations.

| Measurement | Original R-hat | Grouped R-hat | Original per second | Grouped per second |
|---|---:|---:|---:|---:|
| Shortest loop | 1.306 | 1.084 | 0.378 | 0.469 |
| Median loop through a vertex | 1.155 | 1.103 | 0.554 | 0.417 |
| Mean dual distance | 1.819 | 1.432 | 0.495 | 0.207 |
| Busiest vertex share | 2.196 | 1.720 | 0.223 | 0.275 |
| Largest part after spatial cuts | 1.117 | 1.208 | 0.462 | 0.128 |
| Number of vertices | 1.199 | 1.343 | 0.673 | 0.235 |

The lowest effective sample counts for L, median loop, distance, busiest share, largest part and vertex count were 7.8, 13.2, 5.5, 3.2, 0 and 6.1. One largest-part series was constant. M itself passed at R-hat 1.008 and minimum ESS 112.8. Total logged chain times were 195.53 and 286.51 seconds, including measurement and excluding analysis, with up to three concurrent processes.

| Start | Mean shortest loop | Busiest share | Mean largest part | Final largest part | Changed batches |
|---|---:|---:|---:|---:|---:|
| Thin | 6.57 | 14.9% | 100% | 100% | 94 |
| Spread | 6.76 | 15.9% | 99.6% | 100% | 138 |
| Contact A | 6.67 | 20.0% | 92.1% | 93.0% | 136 |
| Contact B | 6.54 | 17.6% | 90.9% | 100% | 115 |

Means use the last 150 stored frames per chain. Largest part is the largest connected dual component after cutting spatial missing-simplex boundaries. All four passed the 50% late mean and endpoint screens. The layered starts each entered contact once. No chain ever returned to a completely layered **sampled** state after entering contact, including in the event logs. No ten-sweep observation returned to L ≥ 10 after L dropped below ten. Short visits between these loop readings are possible. A contact is present when the allowed catalogue includes a simplex of type K12, K13 or K22. Many local contacts can resolve without the whole web becoming layered.

## What the new kernel does

Choose a pattern from PS and SP with probability one quarter each, PSP and SPS with one eighth each, and PPSS and SSPP with one eighth each. P pinches and S splits. At each stage enumerate all directed plans for that operation. Draw one uniformly and check the complete contact legality rules. Missing candidates, failed checks or the same retained center on consecutive steps reject the path. All intermediate configurations must be legal. Only the endpoint is considered for a Metropolis decision.

The reverse trace inverts the operations and visits them in reverse order. It has the same pattern probability. Vertex IDs are recycled in stack order. The repeated-center rejection is symmetric. If fᵢ is the forward plan count on the parent and bᵢ the inverse count on the child, the log acceptance ratio for a completed path is

    log W(final) − log W(initial) + Σᵢ ln(fᵢ / bᵢ).

The acceptance probability is the smaller of one and the exponential of this quantity. This balances individual paired paths, so multiple paths reaching the same endpoint add consistently. The proposal counts all locally planned candidates, including candidates later rejected by a legality check. There is no score on intermediate states. The argument relies on the earlier contact kernel and the existing relabelling convention. It makes no assertion of ergodicity.

| Batch size | Proposed | Completed | Accepted | Changed stored state |
|---|---:|---:|---:|---:|
| 2 | 6,020 | 1,201 | 376 | 376 |
| 3 | 2,979 | 262 | 21 | 21 |
| 4 | 3,001 | 554 | 339 | 86 |
| Total | 12,000 | 2,017 | 736 | 483 |

Of 736 acceptances, 253 four-step paths returned the same stored fingerprint. The other 483 changed the fingerprint, which includes labelled connectivity, signs and winding. This is an upper bound on distinct physical changes because relabellings can change the fingerprint. Only 21 accepted batches changed vertex count, since only the three-step patterns can do so. This limitation applies to the extra batches. Ordinary moves remain enabled. Two-step changes were most productive by this count.

## Independent checks

The first preflight failed exact rollback of stored winding coordinates. A split normally assigns the new point the lift of its retained partner. The inverse now restores the former lift by an integer vertex shift on all incident edges. This does not change any closed loop. Production followed the fix. With batches disabled, 100 sweeps reproduced the earlier geometry counters, CSV, packed frames, winding-length readings and event log byte for byte. The two updated preflight tests ran 300 batch proposals in total and explicitly reversed partial and complete paths, recounted candidates on reverse and replayed accepted changes, including nine changes of fingerprint. Production checks inverse availability at each substep and verifies fingerprints on rollback. Python recomputed logged odds and paired-path balance for every completed trace.

Wall period ten held in all 1,200 frames. Independent reconstruction checked 12,368 vertex loop lengths over 124 frames. Endpoint cone, orientation, incidence, shortest winding and independent neck checks passed. Neither earlier runs nor paper sources were changed.

## Exploratory check of the bulk geometry

The signed spatial wall crossings on the dual graph integrate modulo D. Set an arbitrary starting simplex to zero and accumulate these crossings along a spanning tree. The residuals around cycles are multiples of ten. Assign each four-simplex to its resulting phase and count its volume once. This yields ten bins without supplying a mesh slicing to the sampler. Let pⱼ be each bin's share. A rotation of the reference or reversal of orientation leaves the amplitude |Σ pⱼ exp(2πij/10)| unchanged. This first harmonic measures broad unevenness. Equal counts give zero. A single occupied bin gives one.

Every 100 sweeps I measured this on both sets of stored histories. The last 30 observations per start gave the following mean amplitudes.

| Start | Original | Grouped |
|---|---:|---:|
| Thin | 0.302 | 0.211 |
| Spread | 0.236 | 0.403 |
| Contact A | 0.527 | 0.400 |
| Contact B | 0.481 | 0.428 |

R-hat went from 2.37 to 2.23. The grouped largest-bin fraction gave 1.71 and the coefficient of variation across bins gave 2.21. These exploratory numbers identify a slow quantity closely related to the intended profile test. The bins have no demonstrated calibration as equal proper-time intervals. Sweeps are sampling time. A broad profile or its absence here cannot establish a cosmology.

**Next useful test.** At this size, improve exploration of volume distributions directly. One option is replica exchange with overlapping auxiliary restraints on the first harmonic, retaining a replica with the original weight. Require returns through the windows, agreement of independent starts in the unrestrained replica and a check against reweighted windows. No target profile should enter. Simply increasing the proportion of four-step contact changes is poorly motivated by the present data.

## Reproduction

The archive preserves the working sources, prior inputs and trajectories. Use a fresh sibling folder with the grouped scripts and batch.h under the same parent directory as the archived dependencies. Use Zig on Windows and Python with NumPy, SciPy, Clarabel and Matplotlib. Outputs use exclusive creation.

    python -B run.py path/to/zig.exe test
    python -B run.py main
    python -B assess.py check
    python -B assess.py
    python -B wall.py
    python -B plot.py

summary.csv, scores.csv, efficiency.csv and group_counts.csv give the main comparison. bins.csv and wall_summary.csv give the exploratory check. The batch logs include preflight and production odds. The previous trajectories are used by the comparison scripts only.
