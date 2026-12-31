# Does CDT's OP₂ track the local stuttering score?

31 December 2026 • Retrospective measurement on 6,800 saved order profiles across 18 histories. The active 64k experiment was excluded.

**OP₂ ranks the four H histories in the same order as L. The ordering also matches across the four 32k follow-ups in their final 100k sweeps. The scores can disagree substantially over other intervals.** Both measure how many four-simplices touch the busiest vertices, so agreement is a check of interpretation using the same observable. It does not establish the physical consequences of stuttering.

![Comparison by size](comparison.png)

## Which CDT statistic?

[Ambjørn et al. (2017), equations 4–5](https://arxiv.org/pdf/1704.04373#page=6) use the slice t₀ containing the vertex with the highest coordination in the entire triangulation. For M(t) the highest number of incident four-simplices at any vertex in slice t, compute

    OP₂ = (|M(t₀) − M(t₀−1)| + |M(t₀) − M(t₀+1)|) / 2.

Take periodic neighbours. Use the first maximum for ties. Tables give window means of OP₂ and of 100 × OP₂/N₄₁ using each saved volume. [Coumbe et al. (2016), equation 6 and footnote 2](https://arxiv.org/pdf/1510.08672#page=4) used a different centre-of-volume prescription. We used the 2017 version throughout. A large jump next to one exceptional vertex can raise OP₂. L looks for persistent alternation over eight layers using opposite halves of a window. All L values and classifications were read from existing records, with the same local thresholds where applicable. No OP₂ threshold was fitted. The published phase analysis used varying couplings, size dependence and autocorrelation information.

## 260k, 80 layers, r = 3

The last common window (397,500, 597,500] contains 80 profiles per run at 2,500-sweep intervals. The planned original H endpoint was never reached. This repeats the [retrospective archive windows](../H1-H4%20archive%20reassessment/REPORT.md).

| Run | L | Mean OP₂ | Normalized % | Four successive 50k means (%) |
|---|---:|---:|---:|---|
| H1 | .106 | 2,835 | 1.090 | 0.90, 0.95, 1.37, 1.14 |
| H2 | .111 | 2,992 | 1.151 | 1.14, 0.83, 1.22, 1.42 |
| H3 | .214 | 4,196 | 1.614 | 1.48, 1.53, 1.57, 1.87 |
| H4 | .264 | 7,240 | 2.785 | 2.28, 2.70, 2.92, 3.24 |

H3 and H4 average 1.96 times the normalized jump of H1 and H2. H4 contributes much of that difference. H3 alone is 1.44 times the calmer average. Every high-L batch mean exceeds every low-L batch mean here. The saved-cadence lag-one correlations range from 0.68 to 0.89. H4 keeps rising, and the runs retain initial conditions. Four batches show time variation and provide no reliable count of equilibrated independent samples.

## 32k, 40 layers, r = 3

| Path | First 100k L | First OP₂ % | Final 100k L | Final mean OP₂ | Final OP₂ % |
|---|---:|---:|---:|---:|---:|
| Low A | .069 | 2.15 | .014 | 567 | 1.77 |
| Low B | .098 | 2.98 | .185 | 1,242 | 3.88 |
| High A | −.037 | 1.83 | .040 | 590 | 1.84 |
| High B | .080 | 2.74 | .084 | 828 | 2.59 |

In the 40 consecutive 20k blocks across the forks, the Spearman rank correlation is 0.706. The 32 low-L blocks have median 2.11% and range 1.13–3.56%. The four high-L blocks have median 3.99% and range 3.17–4.33%. Four were between. All high blocks came from Low B. Within Low A, Low B, High A and High B, the correlations are 0.13, 0.66, 0.08 and 0.28 respectively. Removing Low B gives 0.43 across the remaining blocks, a post hoc check. Blocks share memory and the forks share two parents. No independent-block significance test applies.

**Counterexample from the starting histories.** In the [selection interval](../Three%20channels%20opposite%2032k/PROTOCOL.md) (100k, 180k], the two parents had L = .100 and .182, but OP₂ averaged 2.80% and 2.85%. This extra check shows why the starts should be called low and high by L alone. In the parents' scored 100k windows, L = .085 and .160, OP₂ = 2.60% and 2.72%. Low B's later high reading is robust across definitions. Its gravity reading remains excluded by the original drift rule.

## Other archived comparisons

At 16k the two final 100k windows gave 2.18% and 2.86%. Flat 1 scored L = −.011. Flat 2 had no eligible contiguous eight-layer region, so L remains unscored.

At 64k, 80 layers, (100k, 300k], the older r = 3 runs M64 and R64 were low on L (.103 and .085) with OP₂ = 2.36% and 2.16%. Separate archived controls C15, C21, C27 and C40 used Δ = .15, .21, .27 and .40. Their L values were .208, .172, .193 and .004. Their OP₂ readings were 4.23%, 3.19%, 3.12% and 1.79%. Volume, period, and the extent of the hump can all affect these comparisons. Avoid a universal cutoff or extrapolation across sizes.

## Audit and reuse

The [plan](PLAN.md) preceded aggregation. All 800 archived OP₂ entries matched exactly. At each of the eight modern endpoints, a fresh count from simplex incidence reproduced all 40 slice maxima and the stored checkpoint hash matched. Modern profiles were read on the same 200-sweep grid used by L, and all three file hashes matched their completion records. Nine frames had ties. Averaging all tied centers changed any main window by under 0.004 percentage points. Low B's busiest vertex fell inside its selected eight slices in 99.8% of the final half. High A's did so in 6.4%. Localization is descriptive because L selects its interval from the same measurements.

[Window data](windows.csv) include four batches, quantiles, correlation and interval overlap. [Frame data](frames.csv) include the three orders at the peak. [Recounts](recounts.csv) identify checked geometries. To reproduce in a fresh sibling directory, copy [compare.py](compare.py) and [figure.py](figure.py) there and run python -B compare.py followed by python -B figure.py. Outputs use exclusive creation. The scripts read archived data under C:/cdt_phase_test and the existing H reassessment. No sampler invocation, score changes or live data reads.
