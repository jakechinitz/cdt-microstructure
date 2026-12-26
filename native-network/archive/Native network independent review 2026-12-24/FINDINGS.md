# Partial repair at three space bits

24 December 2026 · Eight matched history simulations · Variant B · 128 cells per slice, 12 slices

**At 3:1 both preparations gained six-loop closure on the initially scrambled A sites.** They supplied 72% and 62% of the overall gain, respectively. With a fixed seed, changing from 2 to 3 reversed the sign of the overall change in both comparisons. Neither 3:1 history showed consistent recovery of diamond's spatial distance profile. The original verdict remains **undecided** across all eight endpoints.

## What changed after 800 sweeps

Each row shows initial to final values. The two A cohorts are the equal-sized sets of site labels eligible and ineligible for preparation moves. Each closed walk visits equal numbers of A and B sites. The overall fraction therefore equals the average of the two A fractions. The final two columns use all 128 origins on each of the 12 slices. The five-hop count includes the starting cell. Diamond reaches 109. Error is the mean absolute deviation from diamond across origins and radii 1 through 8, as a percentage of slice size.

| Seed | Space bits | Whole, % | Scrambled A, % | Other A, % | Cells at five hops | Error, % |
|---|---:|---:|---:|---:|---:|---:|
| 24121 | 2 | 40.0 to 30.5 | 7.9 to 14.4 | 72.2 to 46.6 | 115.64 to 117.80 | 1.86 to 2.45 |
| 24121 | 3 | 40.0 to 61.6 | 7.9 to 38.7 | 72.2 to 84.4 | 115.64 to 115.50 | 1.86 to 1.83 |
| 24121 | 4 | 40.0 to 67.9 | 7.9 to 48.3 | 72.2 to 87.5 | 115.64 to 114.36 | 1.86 to 1.54 |
| 24121 | 5 | 40.0 to 69.1 | 7.9 to 50.0 | 72.2 to 88.3 | 115.64 to 113.82 | 1.86 to 1.38 |
| 24122 | 2 | 36.2 to 26.6 | 3.8 to 5.3 | 68.6 to 47.8 | 116.29 to 118.09 | 2.04 to 2.53 |
| 24122 | 3 | 36.2 to 49.2 | 3.8 to 19.9 | 68.6 to 78.5 | 116.29 to 116.50 | 2.04 to 2.11 |
| 24122 | 4 | 36.2 to 52.6 | 3.8 to 23.8 | 68.6 to 81.4 | 116.29 to 116.28 | 2.04 to 2.04 |
| 24122 | 5 | 36.2 to 50.3 | 3.8 to 19.6 | 68.6 to 81.1 | 116.29 to 116.47 | 2.04 to 2.08 |

The prepared group improved at every saved interval in both 3:1 runs. The two layers in that group ended at 44.5% and 32.9% for seed 24121, and 31.7% and 8.1% for seed 24122. The second case is a concrete example of a near-half global score with measurable repair on the initially scrambled side. This invalidates an inference from the aggregate alone. The older logs lack site data, so their specific histories cannot be reconstructed from the printed scores. Site identities follow the initial labels as connections change. These data cannot locate a moving geometric boundary.

At 3:1 the five-hop count changed by less than a quarter of one cell in each run. The average absolute distance-profile error fell very slightly in one and rose in the other. Reaching half of a slice takes about four steps in this small box. The global growth signal is weak. A six-loop share of 100% is itself compatible with the narrow tube described in [the static comparison](REVIEW.md).

## Interpretation and follow-up

Three bits supports more local repair than two over these 800 sweeps. Four bits also gave higher six-loop shares than three in both paired histories. The order of four and five depended on the seed. Two preparations cannot identify a critical weight, equilibrium population, three-dimensional limit or a microscopic derivation of the weights.

The most informative next comparison would keep 3:1 fixed and increase the linear size from four to six, with matched flat and mixed starts and the same spatial readouts. This gives the scrambled region a layer away from either initial boundary. Use several preparations and retain the time series. Separate convergence of starting histories from any interpretation of the phase. No larger jobs were started.

[View the eight trajectories](paired_histories.html) · [Plan](PILOT.md) · [Checks](verification.txt) · [Reproduction and equilibrium check](HOW_TO_READ.md)

The runs used a separate observed copy of net3.c. The short replay reproduced the original output and final state including generator words. Recounting matched all recorded spatial cycles and time weights. Existing simulations, paper files and decision rules were left untouched.
