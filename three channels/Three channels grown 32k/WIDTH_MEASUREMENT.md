# Width of the 32k pair

Measurement sweeps 100,200–200,000 · 500 profiles per web at 200-sweep spacing.

**The fitted range describes a single volume profile.** A 100k-sweep average has a different distribution. All comparisons here are descriptive. Only the existing scorer supplies marks.

| Web | 16k vertex mean | × 2^(1/4) | 32k vertex mean | Growth factor | 32k volume mean | 32k volume snapshots, 5th–95th |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 8.01 | 9.53 | 9.68 | 1.208 | 9.71 | 8.63–10.71 |
| 2 | 7.83 | 9.31 | 12.23 | 1.562 | 12.23 | 9.86–13.80 |

Vertex count is the locked half-height width diagnostic. The surrogate uses spatial volume. Both subtract the minimum and interpolate the two half-height crossings around the maximum. The fitted cosine width used for gravity is a separate quantity.

## What happened within each web?

| Observable | First 20k | Second | Third | Fourth | Last 20k | SD across snapshots |
|---|---:|---:|---:|---:|---:|---:|
| Web 1, vertices | 10.25 | 9.20 | 9.70 | 9.82 | 9.42 | 0.62 |
| Web 1, volume | 10.26 | 9.23 | 9.73 | 9.89 | 9.44 | 0.62 |
| Web 2, vertices | 12.52 | 12.57 | 13.18 | 12.38 | 10.47 | 1.20 |
| Web 2, volume | 12.53 | 12.58 | 13.19 | 12.40 | 10.44 | 1.21 |

The vertex means differ by 2.55 layers. The average of the two means is 10.95. An average can conceal disagreement.

## Original results

| Web | Pass | L | Gravity estimate | Exclusions |
|---|---|---:|---:|---|
| web1 | True | 0.085 | 0.820 | none |
| web2 | False | 0.160 | 1.052 | none |

An excluded gravity estimate has no verdict. Original between-start flags include width, point, layer. Source file C:\cdt_phase_test\ordinary3_Grown32k01\score_20261231_014014_954857\results.json.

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

[Analysis plan](WIDTH_REPLICATION_PLAN.md) · [Surrogate code](width_surrogate.py) · [Profile checks](width_profiles.py) · [Data](WIDTH_MEASUREMENT.json)

![Distribution and blocks](WIDTH_MEASUREMENT.png)
