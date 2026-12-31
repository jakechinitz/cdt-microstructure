# Width of the 32k pair

Settling sweeps 140,200–240,000 · 500 profiles per web at 200-sweep spacing.

**The fitted range describes a single volume profile.** A 100k-sweep average has a different distribution. All comparisons here are descriptive. Only the existing scorer supplies marks.

| Web | 16k vertex mean | × 2^(1/4) | 32k vertex mean | Growth factor | 32k volume mean | 32k volume snapshots, 5th–95th |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 8.01 | 9.53 | 12.48 | 1.557 | 12.49 | 11.27–13.53 |
| 2 | 7.83 | 9.31 | 8.66 | 1.107 | 8.70 | 7.39–9.77 |

Vertex count is the locked half-height width diagnostic. The surrogate uses spatial volume. Both subtract the minimum and interpolate the two half-height crossings around the maximum. The fitted cosine width used for gravity is a separate quantity.

## What happened within each web?

| Observable | First 20k | Second | Third | Fourth | Last 20k | SD across snapshots |
|---|---:|---:|---:|---:|---:|---:|
| Web 1, vertices | 12.00 | 12.80 | 12.89 | 12.21 | 12.49 | 0.71 |
| Web 1, volume | 12.01 | 12.83 | 12.91 | 12.21 | 12.48 | 0.69 |
| Web 2, vertices | 9.04 | 8.32 | 9.27 | 8.61 | 8.08 | 0.66 |
| Web 2, volume | 9.05 | 8.36 | 9.33 | 8.65 | 8.08 | 0.68 |

The vertex means differ by 3.81 layers. The average of the two means is 10.57. An average can conceal disagreement.

The 32k pair is settling. The old 16k gravity exclusions still apply.

## Replicating the fitted volume model

Both starts use 512 independent copies, 40 continuous layer volumes, fixed total 32,000 and a lower bound of 12 per layer. The supplied pooled coefficients are 0.03859505636 for the squared-difference term and 0.8748805843 for the cube-root term. The log term is zero. No known width is used in acceptance. The peaked initial condition uses Claude’s cosine profile. The flat start has equal volumes. The implementation uses new random streams.

| Initial profile | Attempted transfers per copy | Mean | SD | Snapshot 5th–95th |
|---|---:|---:|---:|---:|
| flat | 100,000 | 11.62 | 1.84 | 9.00–14.85 |
| peaked | 100,000 | 11.71 | 1.81 | 8.94–14.97 |
| flat | 200,000 | 11.69 | 1.83 | 8.74–14.87 |
| peaked | 200,000 | 11.73 | 1.94 | 8.88–15.17 |
| flat | 400,000 | 11.72 | 1.83 | 9.14–15.20 |
| peaked | 400,000 | 11.66 | 1.78 | 8.88–14.80 |
| flat | 800,000 | 11.65 | 1.91 | 8.69–15.12 |
| peaked | 800,000 | 11.72 | 1.74 | 9.14–14.65 |

Across the 1,024 endpoints the snapshot interval is 8.86–14.88. The last 400,000 proposals sampled every 800 attempts give 11.70 ± 1.85 (mean ± snapshot SD), 5th–95th 8.92–14.97.

The 500-observation means from the reduced chains span 11.12–12.31 at the same percentiles. This illustrates the effect of averaging. There is no calibrated mapping between a transfer and an ordinary web sweep. Neither interval supplies a pass band for the real mean. Samples in a given chain share history. Each real snapshot SD also includes any drift.

## Sensitivity and limits

An independent conditional fit on settling sweeps 120,400–240,000 integrates each transfer over its full allowed interval using Gauss–Legendre quadrature. The model is fitted to the histories it describes. It omits geometry at fixed volume. Neither the fitted spread nor the coefficient check independently predicts a physical value of gravity.

| Fits | Γ | μ/Γ |
|---|---:|---:|
| Web 1 | 26.81 | 0.570 |
| Web 2 | 26.38 | 1.110 |
| Pooled, 128 nodes | 26.65 | 0.870 |
| Pooled, 192 nodes | 26.65 | 0.870 |

For a historical check on the same vertex-width convention, the last 140k of the M64 and R64 logs scale to 10.32 and 9.94 layers using the fourth-root assumption. The H1–H4 values are 10.02, 10.23, 11.18, 9.44. These use sparse archived readings on 80 layers and different preparation. They are references only.

[Analysis plan](WIDTH_REPLICATION_PLAN.md) · [Surrogate code](width_surrogate.py) · [Profile checks](width_profiles.py) · [Data](WIDTH_SETTLING.json)
