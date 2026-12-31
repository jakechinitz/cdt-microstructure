# Full spacetime test | 29 December 2026

**The spatial neck problem is milder in full spacetime. Smooth four-dimensional diffusion has not been demonstrated.** No single empty four-simplex boundary separated any of the 30 saved histories. Exchange across broader spatial partitions is slower than in regular reference geometries. The dense parts of the larger histories have more promising dimension estimates, with strong dependence on method and scale.

[Plan](PLAN.md) · [Methods, checks and reproduction](METHODS.md) · [Data for each history](measurements.csv) · [Reference tests](references.csv) · [Branch means](branches.csv)

![Full spacetime connectivity and diffusion](spacetime.png)

## 1. What happened to the narrow connections?

In the earlier spatial analysis, four triangles divided at least one third of the slice from another third in 255 of 300 slices. Here I examined the entire periodic triangulation of 30 checkpoints across the same ten runs. In four dimensions the corresponding minimal surface has five tetrahedral facets.

* There were 612 candidate empty boundaries. **Zero** split a history individually. The deliberately pinched 4D control returned the exact half-volume split. The larger triangulations could still have wider bottlenecks.
* A single cut across periodic time leaves a way around. In the [additional pair test](pairs.csv), all 612 candidates had the same mod-two winding class as the time seam. I tested the partition from every pair within each history. Only one of 30 checkpoints could separate at least a third using such a pair. It was the first checkpoint of fresh 16k branch 1, at 110,000 sweeps, with smaller share 46.7%. In that same branch the next two readings were 0.8% and 13.8%. This test covers pairs of those specific boundaries.
* For broader cuts, I required each time slab to be split nearly in half. The variance explained by slab means was below 0.000007 in every such test. Diffusion was then evaluated on all paths in the full geometry. The correlation measures how much a walker remembers which side it started on after a size-adjusted interval. Higher means slower exchange.

| History or control | Equal-rate correlation | Metric correlation |
|---|---:|---:|
| Repeated regular spatial sphere, range | .002–.034 | .006–.057 |
| 16k parents | .337 | .412 |
| 32k descendants | .356 | .419 |
| 64k fresh, still spread out | .230 | .309 |
| 64k inherited, more concentrated | .356 | .444 |
| Repeated pinched sphere, range | .783–.839 | .619–.664 |

**The saved histories fall between the two kinds of controls.** The extra paths matter, but the slow exchange has not cleared. Comparing 16k parents to their 32k descendants shows no improvement in this statistic. Fresh and inherited 64k disagree at the same size. The walk is undirected and can go backwards in Euclidean time. This answers a geometric question only.

## 2. How many dimensions?

Counting how much space is nearby and measuring how readily a walker escapes give different answers. The first is a finite-range volume exponent. The second is spectral dimension from the fall in return probability. Neither alone certifies a smooth spacetime.

| Group | Histories | Average actual 4-simplices | Ball exponent | Return 16–32 | 32–64 | 64–128 | 128–256 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 16k | 6 | 27,913 | 3.46 | 2.24 | 2.33 | 2.49 | 2.49 |
| 32k | 6 | 56,729 | 3.79 | 2.31 | 2.44 | 2.68 | 2.84 |
| 64k fresh | 6 | 112,236 | 3.38 | 2.29 | 2.43 | 2.67 | 2.80 |
| 64k inherited | 12 | 112,181 | 4.02 | 2.28 | 2.41 | 2.63 | 2.74 |
| Flat 4D grid, largest | 1 | 98,304 | 3.65 | 4.20 | 4.16 | 4.02* | 3.59* |

Equal-rate graph results. Asterisks indicate the trace fell below ten, our finite-size warning. The smallest flat grid failed the required two-interval window because its usable range was short. The larger two passed. Even the known pinched products can pass a local dimension test. That is why exchange was assessed separately.

**Zero of 30** met the preliminary criterion of two consecutive usable intervals between 3.5 and 4.5 starting at 16 steps or later. The largest individual usable slope was 3.07. Mean per-history probe errors near 128–256 were about .04–.09, and at 32–64 about .02–.03. Those errors only measure numerical trace noise. The denser 64k histories gave ball exponents 3.90–4.14. Changing the fit window moved the group mean from 4.02 to 4.01. In the fresh 64k histories that change moved 3.38 to 2.86. Even the flat 4D references gave ball exponents only 3.46–3.65. A localized volume fit near four is encouraging, but there is no stable dimension shared by these probes.

The metric walk includes the r = 5 shape and volumes. Its 128–256 estimates were 2.31, 2.62, 2.65 and 2.56 in group order. The regular product controls with this weighting also failed the absolute window, reaching about 3.2–3.3 in early intervals. The metric variant supports a relative slowdown. Its absolute value cannot decide dimension on these volumes.

At fixed fractions of volume, a second scaling estimate uses \(\log(N_{4,2}/N_{4,1})/\log(r_2/r_1)\). At 5%, 10%, 25% and 50% it gives 6.17, 7.75, 45.51 and −2.16 in the first parent/descendant pair, and 4.18, 4.52, 4.79 and 3.58 in the second. The first sequence is singular because its 25% radius barely changes and its half-volume radius actually decreases. These are signs that the shapes do not rescale uniformly. They do not establish exotic dimensions.

## 3. Are the thin time layers responsible?

I checked in two ways after seeing the initial 16k results.

**Start in the dense region.** In the last geometry of each branch pick the most populated slabs containing at least half the simplices. Leave all paths open. This used independent random probes and a second implementation. [Regional data](core.csv) · [Validation against diagonalization](validation.json)

| Group | Whole history 128–256 | Dense start 128–256 | Dense start 256–512 |
|---|---:|---:|---:|
| 16k | 2.40 | 2.94* | 2.85* |
| 32k | 2.77 | 3.08† | 3.02* |
| 64k fresh | 2.79 | 2.99 | 3.01* |
| 64k inherited | 2.74 | 3.17 | 3.42* |

The dense region's trace was below ten for all marked * entries and for one of the two † histories. The highest late value was 3.67 in C15B, with a regional trace of only 5.33. No two usable intervals near four emerged. The late rise deserves a larger-volume test if the model is pursued. It cannot be counted as a pass here.

**Remove variation along time as generously as possible.** Let \(Q\) project onto fields constant within each of the \(K\) time slabs. For \(H_t=e^{-tL}\), write \(T_t=\mathrm{Tr}(H_t)\) and \(a_t=\mathrm{Tr}(QH_t)\). Positivity and the heat spectrum give \(0\le a_{64}\le a_{32}\le K\). Thus, when \(T_{64}>K\),
\[
 \frac{T_{64}-a_{64}}{T_{32}-a_{32}}
 \ \ge\ \frac{T_{64}-K}{T_{32}-K}.
\]
Applying minus twice the base-2 logarithm gives an upper bound on the residual slope. With the estimated traces the maximum of these bounds over 32k and 64k histories is 3.00 to rounding. [Calculation by history](axis_bound.csv). The inequality is exact for true traces. The numerical bounds use estimated traces. This removes a particular set of time observables from the measured trace. It does not alter the paths or eliminate all effects of the time geometry.

## Decision

These saved histories fail the planned full-history diffusion screen. A smooth volume profile and a ball exponent close to four can coexist with slow transport. There is no basis here to change the previous gravity verdict or to claim de Sitter emergence. The tests leave open whether the dense-region rise continues at larger scales and whether different starts equilibrate to the same geometry.

Before launching a larger campaign, a useful discriminator is a matched positive control made from independently established extended-phase histories with the same time extent, volume and return procedure. The regular and pinched references check the implementation and sensitivity. They do not set the finite-volume expectations for a fluctuating gravitational ensemble. Any such control should be used to judge the diagnostic, independently of selecting this theory's couplings.
