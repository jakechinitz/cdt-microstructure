# Fresh web checks, 29 December 2026

The 32k queue reads both separate 16k endpoints. It does not clone web 2. The descendants share their respective parents' history. Counts of common numeric IDs across unrelated origins have no interpretation as shared lineage. The geometry, moves, weights and queue were left untouched.

## Snapshot likelihood

I refit conditional volume transfers in fit.py using 64-point Gauss-Legendre integration over all splits above 12. Each transfer holds the sum of a nonadjacent pair fixed. Two-step neighbors were also excluded. Each selected layer's neighbors average over 200. This is a conditional fit to the observed profiles, with no assumption that repeated observations are independent. I used sweeps 1 to 180,000 for web 1 and 30,001 to 180,000 for web 2, following Claude's delayed start for web 2. Approximate score-based standard errors use six and five contiguous batches of 30,000 sweeps. There are very few batches and persistent cores, so these errors are tentative.

| Fit without log term | Gamma | mu/Gamma |
|---|---:|---:|
| Web 1 | 53.65 ± 1.64 | 0.659 ± 0.047 |
| Web 2 | 51.48 ± 1.79 | 0.903 ± 0.072 |

Adding log volume shifts mu/Gamma to 1.09 and 1.34. Gamma changes by less than 0.3. The strongest agreement concerns the neighboring-layer term. A fit to snapshots can still reflect the subset of shapes visited. It cannot establish that the samples represent equilibrium. In particular these fits exclude low-neighbor regions and the reduced calculation extrapolates there.

## Does a single hump have to be supplied?

Claude's two_hump_pull_c.py initializes with a cosine cubed hump. I independently implemented the same continuous fixed-sum model in action_check.py, using the saved coefficients in Five channels/fit_local_action.json. I used 96 independent surrogate chains per starting shape and fit, with symmetric transfers and no imposed hump in the flat test. Each chain has 200,000 pair proposals. The estimates below average the final 50,000, taking one observation per 1,000 proposals. Errors are standard errors across the 96 chain averages and omit parameter uncertainty. Width measures the contiguous full width at half height above the frame minimum, around the highest peak. The single-arc diagnostic counts connected components above half the smoothed peak after subtracting the minimum and taking a three-layer moving average.

| Start | Web 2 fit width | Web 1 fit width |
|---|---:|---:|
| Single hump | 7.66 ± 0.06 | 8.38 ± 0.06 |
| Flat | 7.72 ± 0.06 | 8.32 ± 0.06 |
| Two humps | 7.60 ± 0.06 | 8.39 ± 0.06 |

With the web 2 fit, about 99% of sampled late profiles have one above-half-height arc. With the web 1 fit it is about 90–91%. This test can miss smaller satellite humps. It is separate from the full web's thin-stretch requirement. Model log columns are width, one-arc fraction, largest contiguous ten-layer share and participation length, followed by their standard errors. The parameter choice for the table is the fit without the log term. See model.log for the log-term control.

In the full web on measured sweeps 100,001 to 188,000, sampled every 200, mean width using V was 5.45 for web 1 and 8.35 for web 2. Four 22,000-sweep batch means were [5.73, 5.62, 4.96, 5.48] and [7.83, 7.63, 8.79, 9.14]. The corresponding differences in the two trajectories matter. An effective action calibrated on those same histories gives a consistency check. This does not establish a unique equilibrium or a probability for an 80,000-sweep delay in the full sampler. The surrogate proposal clock is unrelated to H sweeps.

## Point persistence and the weakening peak

trace.py --survival checks both chains every 4,000 sweeps up through 184,000. The first two columns of the table match Claude's inclusion of the last 40,000 discarded sweeps. The last two use only the fixed-k4 run from its initial state. Each entry is the fraction of the original group satisfying the condition, averaged over available starting checkpoints.

| Condition | 1 incl. calibration | 2 incl. calibration | 1 fixed | 2 fixed |
|---|---:|---:|---:|---:|
| Any point alive after 4k | 17.2% | 17.1% | 17.1% | 17.0% |
| Top 30 alive after 40k | 91.9% | 93.1% | 93.2% | 94.9% |
| Top 30 alive after 80k | 72.8% | 76.0% | 76.2% | 79.8% |
| Top 30 still in top 30 at 80k | 30.0% | 40.4% | 31.7% | 42.4% |

These lagged intervals overlap heavily. Only two complete disjoint 80k blocks fit. I give descriptive proportions and no spurious independent-point confidence intervals.

The read-only trace.py --watch records both lineages at every available 1,000-sweep checkpoint in tracked.jsonl. Reference sets include the original top 30 at measured 0, 100k, 150k and the 200k handoff. For web 1, A is layers 8 through 25 inclusive, B is its complement. The tracker follows both sectors even if the winner changes. Anchors store the actual IDs, then each observation records their orders, presence and overlap with the current global top 30. At 32k measure shared points against the corresponding 16k endpoint. Repeated handoff states occur at each phase boundary and must be counted once in time averages.

Between 100k and 188k, sector B fell from 63% to 21% of volume at the two individual checkpoints. Of its original 30 busiest points, 13 remained at 188k, zero were globally top 30, and summed order fell from 19,011 to 2,676. At 110k all 30 still existed and B was already down to about 46.5%. A point can lose influence without disappearing. This is consistent with slow rearrangement, but does not establish the direction of causation. The number of incident simplices and local volume are mechanically related. The claimed one-in-fifty probability has not been established for the web.

These are interim diagnostics and do not change the original marks. The observed single-hump and clearance requirements still apply to both histories.
