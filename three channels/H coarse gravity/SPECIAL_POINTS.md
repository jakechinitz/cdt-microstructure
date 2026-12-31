# How much of the geometry touches the busiest points?

30 December 2026 · Supplement to the [H archive report](REPORT.md)

**The three busiest points in each layer touch 46.55% of distinct pieces in H1–H2 and 46.31% in H3–H4.** The ratio is 0.995. The results agree closely on how much of the web these points reach. They leave open how those pieces are arranged.

## What was counted

The original script sums incidences and divides by the number of four-simplices. I reproduced its H1–H4 top-one figures of 27.3%, 26.3%, 27.0%, 29.4% over the full log windows. The same simplex can contain chosen points in both layers, or several chosen points within one layer. The top-three sum at 16k even exceeds 100%. For the coverage figures below each simplex counts once if any chosen point belongs to it. Sums and unions below use identical full checkpoints. Ties go to the lower vertex ID.

| History | Top one sum | Top one coverage | Top three sum | Top three coverage | Random three coverage |
|---|---:|---:|---:|---:|---:|
| 16k web 1 | 43.48% | 38.76% | 105.66% | 70.12% | 13.08% |
| 16k web 2 | 43.36% | 38.67% | 102.54% | 68.74% | 12.86% |
| 32k web 1, settling | 36.43% | 33.09% | 85.74% | 61.54% | 7.56% |
| 32k web 2, settling | 39.39% | 35.70% | 88.78% | 63.85% | 7.17% |
| M64 | 36.01% | 32.93% | 77.41% | 57.33% | 5.72% |
| R64 | 36.35% | 33.20% | 78.90% | 58.04% | 5.63% |
| H1 | 27.32% | 25.63% | 58.17% | 47.39% | 1.76% |
| H2 | 26.28% | 24.67% | 55.91% | 45.71% | 1.77% |
| H3 | 27.10% | 25.35% | 57.44% | 46.75% | 1.80% |
| H4 | 29.45% | 27.66% | 55.71% | 45.86% | 1.73% |

The random comparison uses each actual layer's vertex count n. For a piece with b vertices in that layer, the probability of missing it is choose(n−b,3)/choose(n,3). Multiply miss probabilities across layers, subtract from one and average over pieces. I checked the computation against separate combinations and union calculations on the four 16k and 32k endpoint samples.

Top-three coverage declines from about 69% to 46%. Three points per layer represent 4.55% of all vertices at 16k and only 0.59% at 260k. Relative to a random selection their coverage rises from about 5.4 to 26 times the baseline. Selecting extreme vertices introduces size dependence even in a homogeneous random model. Neither comparison establishes the continuum limit. The time circumference, preparation and volume control also differ between sizes.

## Baseline for the earlier averaging result

Absolute signed-contrast magnitudes below. A perfectly alternating sequence with the same initial amplitude retains 1/b for an odd moving average of length b. The signed contrast changes sign for b = 3, 7. A two-layer average cancels perfect alternation.

| Layers | Automatic suppression | H3 arithmetic baseline | H3 observed | H4 arithmetic baseline | H4 observed |
|---|---:|---:|---:|---:|---:|
| 1 | 0% | .2131 | .2131 | .2636 | .2636 |
| 3 | 66.7% | .0710 | .0577 | .0879 | .0670 |
| 5 | 80.0% | .0426 | .0225 | .0527 | .0480 |
| 7 | 85.7% | .0304 | .0077 | .0377 | .0211 |

The direct size-adjusted spatial distance contrasts were **H1 −8.0%, H2 +5.3%, H3 +1.4%, H4 +18.3%**. H4 still stands out on distance despite ordinary top-three coverage. Its busiest point on each layer alone reaches more of the web than in any of the other three runs. The archive cannot distinguish persistent ancestry from equilibrium.

## 32k separately

During settling, mean widths over 20 checkpoints from 181k through 200k were 12.80 and 9.27 layers. The spatial distance contrasts across five geometries each were +7.4% and −3.5%. These refer to frozen layer locations and parity selected earlier in settling. The sign follows the earlier selection even if peak order subsequently reverses. These early numbers have no role in scoring. The final comparison uses the same arc and six checkpoints in the scored half. The independent reader waits up to 24 hours for the locked scores and writes distance32_final.json here. The production processes and criteria are unchanged.

## Data

Use [the prespecified windows](COVERAGE_PLAN.md). H histories have 20 saved geometries each, M64/R64 have 15 each, 16k and 32k have 100 per branch within their respective windows. Means give equal weight to each snapshot in a history and equal weight to each history. Adjacent frames are correlated. All 510 checkpoint digests and the recorded per-layer maxima and vertex counts were checked.

[Coverage results](coverage_summary.json) · [Spatial results during settling](distance32_32.json) · [Counting script](point_union.py) · [Spatial script](distance32.py) · [Scoring companion](after32.py)
