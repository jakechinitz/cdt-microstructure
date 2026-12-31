# Archived H geometries at 260k

31 December 2026. Both results repeat. Starting diffusion in the main hump puts all four spectral peaks close to four. H4's alternating spatial distances show a larger contrast on long journeys. The other histories give no basis to call this universal.

![Two distance checks](distances_and_diffusion.png)

## Where diffusion starts

| Web | All starts | Hump starts | All, repeat | Hump, repeat | Mean of frame peaks, hump / repeat |
|---|---:|---:|---:|---:|---:|
| H1 calm | 3.532 | 4.041 | 3.504 | 4.083 | 4.049 / 4.145 |
| H2 calm | 3.519 | 4.248 | 3.542 | 4.145 | 4.320 / 4.250 |
| H3 stuttering | 3.526 | 4.038 | 3.461 | 4.088 | 4.080 / 4.116 |
| H4 stuttering | 3.516 | 4.136 | 3.519 | 3.973 | 4.157 / 4.020 |

SAME in each set by the [prewritten rule](PLAN.md). H3 and H4 differ from the calm mean by −0.107 and −0.009 in the first set, −0.026 and −0.141 in the repeat. Both are within 0.30 and below 4.5. Peaks move by +0.45 to +0.73 after changing the starting measure. Thin regions can contribute many returns even when they contain few simplices.

The estimator averages log slopes before taking a peak. Each row uses four geometries per set, with equal weight. Four random sign vectors per geometry estimate the return trace on the five-neighbour graph. Keeping only starts in slabs above 35% of peak occupancy retained 82–91% of simplices. No exact threshold ties. Walks can leave and re-enter. Reused the all-start sign vectors with the same simplex ordering in each pair. The second set uses other frames and fresh signs. The two sets sample the same histories.

The peak intervals are between 470 and 1,062 diffusion steps, away from the endpoints. At the upper ends of those intervals the average return probability is 5.36 to 16.90 times the uniform stationary value. Leaving one probe out gives peaks between 3.88 and 4.33. Smaller probe sets give visibly noisier results, for instance 4.62 vs 3.89 for the two halves of H3's repeat. A maximum near four at these scales cannot establish a plateau or a continuum dimension. Different starting measures must be compared separately across sizes.

## How distances alternate between layers

Signed log points are 100 times a log ratio. Positive means longer distances on the parity with larger peak vertex orders at 10k. The sign was fixed separately for each web. The 10% and 90% radii refer to percentiles of pairs within each spatial layer. High and low refer to alternating layers, with immediate neighbours used to remove the broad volume trend.

| Web | 10% radius | 90% radius | Repeat 10% | Repeat 90% | Mean distance contrast, first / repeat |
|---|---:|---:|---:|---:|---:|
| H1 | +0.83 | −3.89 | +0.03 | −4.16 | −1.64 / −2.29 |
| H2 | +0.29 | +4.89 | +0.21 | +4.21 | +2.86 / +2.27 |
| H3 | −1.81 | −9.18 | −1.33 | −9.38 | −6.39 / −6.17 |
| H4 | +4.96 | +14.04 | +4.85 | +12.56 | +11.25 / +10.42 |

H4 meets **growing and persistent excess** in both sets. Its 90% contrast exceeds 10 points and exceeds both calm magnitudes by more than three. H4's near and far radii average about 12 and 35 spatial hops. The far contrast exceeds the near contrast in all eight frames. The other three webs have near magnitudes below three, which leaves their trends formally unresolved. H3 deserves attention because the long-distance effect is sizable with the opposite sign.

Three checks help interpret H4.

* The contrast of the 90% to 10% ratio is +9.08 and +7.71 points. Dividing distances by the cube root of layer volume cancels from this comparison. Without adjustment the contrasts go from 5.13 to 14.20 and 4.92 to 12.63.
* Subtract the near radius from the far radius in each layer. That remaining span still has +19.30 and +17.03 points of contrast. A common additive delay at the start of every journey would cancel here.
* Splitting the 512 starting tetrahedra into halves gives far contrasts 13.81 and 14.26 in the first set, 12.75 and 12.38 in the second. Both halves retain the decision. These are checks on origin sampling only.

The older roughly 15% estimate described a late snapshot. Here the mean-distance contrast at 590k is 13.41 log points, about 14.35%. The table averages earlier and later frames. The far-radius statistic is different again.

The effect reaches across individual spatial layers. This tests neither a temporal average over multiple layers nor variation between observers inside a single layer. The result leaves open whether the inherited frame persists in equilibrium, whether an independent web builds it, and whether the contrast survives a physical coarse-graining. The ongoing 64k comparison keeps its original parents and marks.

## Checks and files

The plan SHA-256 was cf8a9adbfcf664ac6a035954a650cb8fc10aef7e8fc9160ff2d17457bcbd5653. Verified all 32 distinct snapshot digests and four parity references against the history logs, reciprocal adjacency, layer counts and maximal orders. A known 4-cube distance histogram reproduced exactly. Masked fast diffusion on a smaller saved frame agreed with direct iteration to 8.4 × 10⁻¹⁰ in slope. One idle-priority worker read one snapshot at a time, with peak reported memory 127.8 MiB.

[Peaks](peaks.csv) · [Curves](curves.csv) · [Probe sensitivity](sensitivity.csv) · [Distances](distance.csv) · [Individual frames](distance_by_frame.csv) · [Measurement](scan.py) · [Analysis](analyze.py) · [Separate completed 32k review](32k_review.md)

Run python -B analyze.py here to summarize saved records. Part 2 uses both halves. Parts 0 and 1 use separate origins. The raw acquisition and CSV export use exclusive creation to preserve results.
