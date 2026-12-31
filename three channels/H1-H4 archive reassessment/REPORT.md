# What the H1–H4 archive can settle

30 December 2026 • Retrospective • No new Monte Carlo steps

**H3 and H4 really contain persistent local alternation. We cannot establish that it is typical of the r = 3 equilibrium ensemble at 260k.** The archive gives evidence for slow memory too. Treat the four histories as evidence of a large-volume risk. They do not support an equilibrium fraction or a causal verdict on the sampler.

![Alternation score and held-out profiles](comparison.png)

## What the original reader says

The unmodified revised Rule 71 reader returned “pending endpoint” on all four original references. The planned 600,000–800,000 reference window is incomplete. The runs stopped after 601,240, 604,102, 601,907 and 599,552 sweeps since growth began. The original decision remains open. No H3X, H4X, P15 or P60 continuation was inferred from a different run.

I used the last 200,000 sweeps common to all runs on the 2,500-sweep grid, strictly after 397,500 through 597,500. Each has all 80 checkpoints. The first 200k has a common gap at 67,500–85,000. All H audit events inspected were successful. The 12 full snapshots used in the memory comparisons match their recorded uncompressed SHA-256 digests. The observations overlap in time across windows and are serially correlated within each window.

| Run | Source | L, first 200k | L, 200–400k | L, last common | U | Shuffle fraction | Local classification |
|---|---|---:|---:|---:|---:|---:|---|
| H1 | B128 | .156 | .125 | .106 | .108 | .551 | Low |
| H2 | A4, 32k | .049 | .074 | .111 | .119 | .679 | Low |
| H3 | A6, 32k | .161 | .207 | .214 | .216 | .007 | High |
| H4 | C21, 64k | .231 | .251 | .264 | .266 | 0 of 2,000 | High |

The table applies the local thresholds descriptively. The last two windows overlap by one frame. L tests the strongest alternating eight-layer region across opposite halves. U checks for a strong moving pattern. The shuffle fraction is a spatial diagnostic, not a calibrated probability of a physical phase. Low requires L ≤ .135 and the moving-pattern checks. High requires L ≥ .165 and a shuffle fraction ≤ .10.

## Did a search over layers manufacture the signal?

Using only sweeps 100,000–300,000 to choose a region, reference layers for detrending and parity, I froze those choices and measured the later common window. These are new partitions of data seen in earlier studies, so they provide a temporal cross-check only. Signed log contrasts below use the quadratic trend and eight-layer convention from the reader. Volume uses the logged N41 profile. The normalized column first divides the busiest order by the corresponding profile count.

| Run | Chosen layers | Early peak | Late peak | Late second | Late volume | Normalized late peak |
|---|---|---:|---:|---:|---:|---:|
| H1 | 69–76 | .129 | −.003 | .093 | −.0018 | −.001 |
| H2 | 59–66 | .075 | .080 | .016 | −.0005 | .080 |
| H3 | 62–69 | .194 | .213 | −.105 | .0012 | .212 |
| H4 | 58–65 | .242 | .264 | −.226 | −.0002 | .264 |

H3 and H4 kept the selected sign in 80 of 80 later frames each. The second busiest vertex alternated in the opposite direction. This is a redistribution of incidence within slices. A smooth average volume profile can coexist with it. These tests cannot determine whether the effect survives spatial coarse-graining or changes long-distance physics.

## What really persisted?

I compared vertex IDs, actual graph neighbours and simplex vertex sets. An order counts incident four-simplices. Summing later orders over the same IDs, as in the earlier forget_old_runs.py, measures continuing prominence. It does not count retained links. For each initial hub I intersected its distinct neighbours at two times and pooled the intersections over its initial total. The endpoint comparison does not require uninterrupted survival of an edge. The simplex comparison ignores simplex numbering.

| Run | All vertex IDs surviving | Original top 30 alive | Still top 30 | Later / initial total order | Original neighbours present |
|---|---:|---:|---:|---:|---:|
| H1 | .56% | 30 | 22 | 96.5% | 2.08% |
| H2 | .53% | 30 | 17 | 82.2% | 1.95% |
| H3 | .52% | 30 | 19 | 81.2% | 1.94% |
| H4 | .57% | 29 | 20 | 85.2% | 1.94% |

From sweep 10,000 to 590,000, the four lists together retained 119 of 120 hub positions by ID. Only one of the roughly 650,000 initial simplex vertex sets touching those hubs was present again in the corresponding endpoint. Endpoint comparisons undercount transient rewiring. Even the final 390k–590k comparisons retained only about 4% of the original neighbours. The earlier extrapolation of months to forget literal links is unsupported. Time to decorrelate the large-scale shape remains unknown.

In an exploratory follow-up on the two high regions, all eight high layers had the same busiest vertex in the parent, at 10k and at 590k. Of the 14,665 initial hub-to-neighbour incidences at 10k, 263 were present at 590k, or 1.79%. No original incident simplex vertex set was left on these eight vertices. The parent contrasts on these later-selected arcs were .113 for H3 and .206 for H4. H3 intensified on the host, while H4 inherited a substantial signal. We cannot identify the high regions as spontaneous samples from a stationary distribution.

## Ancestry, volume and a control

The logged starts give H1 from B128 and H4 from C21 via A5c. Both B128 and A5c loaded the same A5 state. A5 and H3's parent A6 started from blob_8k_k80. H2's parent A4 started from N3_s170k. Matching IDs alone across unrelated seeds cannot establish lineage. Even the closely related H1 and H4 ended on opposite sides. A shared ancestor is insufficient to predict the result. The H2/H3 contrast also survives matching starting volume and host couplings.

Across each run's final common 200,000 per-sweep records the mean N41 errors in H order were +.024, −.056, −.003 and +.030 pieces. Standard deviations ranged from 22.55 to 22.60. Mean logged κ₄ values were .928192, .928332, .928220 and .928293. The low pair brackets the high pair. A gross volume-control offset has little support. All four used feedback, so its effect relative to frozen control remains unidentified.

The 64k C15 endpoint and M64 input match by hash. At Δ = .15 the last 200k scored .208, high. In M64 at r = 3 the last 200k scored .103, low, while 28 of the 30 original giants survived and three of the four originally high layers kept the same leader. For C40 to R64 the readings were .004 to .085, both low. These control histories establish that surviving giants alone do not force the stutter. The size and preparation differ from the 260k test.

## Decision

Preserve the H evidence. Calling it a sampling failure alone or declaring r = 3 ruled out would each go beyond the observations. No high-to-low and low-to-high mixing sufficient to estimate the equilibrium odds is seen at 260k. The new 32k runs answer a smaller-size question. If 260k becomes the decision point again, the informative test is to show that the same fixed target can forget opposite preparations and make repeat transitions, or to obtain an independently validated equilibrium comparison. Extra sweeps or a faster identical kernel alone do not establish this. No continuation is authorized or launched here.

## Files

The [analysis plan](PLAN.md), [readings](readings.json), [memory comparisons](memory.json), [layer-leader checks](leaders.json) and [controls](controls.json) are adjacent. Source data reside in C:/cdt_phase_test/large_volume_2026-12-08 and the reader in C:/cdt_phase_test/anchor_128k_2026-12-17/tools. In a fresh output folder the script order is memory.py, assessment.py, leaders2.py, controls.py, figure.py. The original leaders.py has a file-path type error corrected in leaders2.py. Existing outputs are protected against overwrite.
