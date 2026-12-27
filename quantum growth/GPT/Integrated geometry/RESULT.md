# Does quantum growth make more room?

26 December 2026 · [Build and data](RUN.md) · [Assumptions and derivation](METHOD.md) · [Predeclared gate](PLAN.md) · [Verdict](run1/verdict.json)

**Decision. Hold the production de Sitter run.** The build takes a reversible regional count operator through to a changing four-neighbour tetrahedral graph and measures how far apart cells are. The graph is reconstructed from the counts. Its geometry still has no independent effect on the operator. The fast 27-region approximation also failed the fluctuation benchmark.

![Exact pair and measured distances](run1/panel.png)

## 1. What the exact two-region state does

Each test starts from the same broad phase-aligned state with 98 mean units. Evolution is unitary at finite cutoff. Instantaneous graph statistics use 24 stratified joint draws from the full distribution at each of three times. The stronger reconnection rule below determines the graph. These two quantum variables do not describe all the modes of a 3D space.

| Setting | Time | Mean count | Mean of individual cube-root scales | Mean shortest path | Diffusion length |
|---|---:|---:|---:|---:|---:|
| Original r=0.99 | 2 | +6.64% | +0.58% | −0.18% | +0.03% |
| Comparison r=0.85 | 1.5 | +78.58% | +20.59% | +19.11% | +20.33% |
| Zero residual price r=1 | 2 | −1.17% | −2.01% | −2.56% | −2.62% |

The first two percentages are computed from the full count probabilities. The last two are sample estimates measured on the reconstructed links. The tiny original-setting changes are unresolved in sign. The r=0.85 comparison is a positive short-time spatial check under a chosen filling. Its endpoint says little about a constant rate, and r is not calibrated to Λ.

At the original price, final mean count was 104.50 with standard deviation 38.84, median 101 and 10th to 90th percentiles 58 to 156. About 52.1% of outcomes exceeded 98. The cube root of the mean suggests 2.16% expansion. The expectation of the cube root rises just 0.58%. The broad distribution matters. It is insufficient to convert a mean volume curve into a claim about a typical geometry.

## 2. How the extra cells join matters

The isolated geometry test started from 1,323 marked points on a periodic 3D reference cube for the larger case. I doubled and quadrupled those points in all regions by hand to test the decoder. The two fillings started on the same spatial mesh. Each preserved four distinct neighbours, connectivity and all three winding directions.

| Four times as many input points | Reconnect nearby points | Split while keeping old faces |
|---|---:|---:|
| Number of tetrahedra relative to start | 3.992× | 2.330× |
| Expected length ratio from tetrahedron count | 1.586× | 1.326× |
| Measured path ratio | 1.536× | 1.308× |
| Measured diffusion length ratio | 1.588× | 1.659× |
| Busiest vertex share, initially 0.566% | 0.155% | 0.665% |
| Spatial screen | Pass | Fail |

Three seeds were used at each size. The periodic Delaunay rule passed at both sizes and both multipliers. Preserving the old faces produced a rising busiest share and the diffusion result missed its quadrupling target by 25%. The same input population changes had different geometric meanings. The good rule uses a three-dimensional reference distribution, so this shows a possible completion. It cannot establish that dimensionality or smoothness emerged.

## 3. Why the large run was held

The 27-region code used an independent state for each region, with neighbouring amplitudes responding to one another. The norm, energy, gradient, time-reversal and numerical cap checks passed. The model-accuracy check failed even on two regions. Mean errors were 4.65% and 1.98%, inside the 5% gate. The final standard deviations were too small by 84.1% and 83.4%, far outside the 10% gate. The exact height correlations were 0.975 and 0.957. Treating those connected regions as independent discards the collective fluctuations.

The 27-region uneven start with r=0.85 looked encouraging. Its mean count grew by 63.6% and the variation among mean heights fell from 8.31% to 0.38%. At the original price the same approximation lost 9.0% of its count. Given the failed benchmark, neither observation counts as evidence about the full theory.

## 4. What to carry forward

Keep the exact pair benchmark, the periodic reconstruction as a provisional geometry control, and the two independent length probes. Discard the product approximation for production. A follow-up compressed the pair by keeping shared quantum components. The first snapshot rank in the tested list to pass was 32. The [repeated propagation test](RESTART_PLAN.md) tests whether those components can be reused instead of consulting the exact solution after each step.

All three repeated forward tests passed with 32 components and failed with eight. At 32 the worst mean error was 0.00105%, the worst standard-deviation error was 0.00939%, and final fidelity was at least 99.9983%. The approximate backwards pass returned with infidelity at most 0.0000118. The peak absolute drift in dimensionless energy was 0.000667. The solver still uses the full pair basis between checkpoints. Compression therefore supplies a practical accuracy target, without demonstrating acceleration or predicting the rank needed for 27 regions.

**The physical gap is feedback.** The choice of filling changes distances while leaving every growth probability identical. For a stronger claim the participating relationships must determine transition amplitudes or the allowed state space. The next discriminating physical check is to take two equal-count fillings reachable from the same local boundary, include their four-dimensional transitions, and ask whether the existing vertex distinguishes them without supplying a preferred spatial profile. No choice of clock or initial history can make the current count-only H distinguish them.

The integration screen falls short of CDT-level emergence. It introduces a placement rule and a spatial completion, fixes the regional skeleton and observes short finite times. A lower assumption count has not been established.
