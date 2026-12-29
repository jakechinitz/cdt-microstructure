# Can we measure space without prescribing slices?

26 December 2026 · Fixed time geometry

**Yes, on the saved webs. The simulation still remembers its start.** The geometry screen failed at every size. There is no de Sitter fit, equilibrium estimate, dimension measurement or evidence of parity with CDT here. The new capability is the direct measurement of intrinsic three-dimensional geometry on a web generated without shared time layers.

![Full-web distance and spatial curvature](geometry.png)

## What was held fixed

The additional assumption fixes the shortest undirected walk going once around periodic time to ten edges, during preparation and production. This is a graph circumference. It does not fix the proper time, the spatial geometry, or the existence of ten common slices. The topology is S³ × S¹. The arrow and cone rules, squared length ratio α = 1, and guarded moves come from the local sampler. The production log weight before symmetry factors is

    ln(4) N₀ − 0.8 N₄ − 0.0005 (N₄ − target)².

The volume constraint is soft. The last two coefficients are sampling choices. A tent move is attempted with probability 1/12. No cost for roughness was introduced. The starting web, the time condition and the available moves remain assumptions. The clock optimizations below enter only the measurement.

## The primary test failed

Three starts per target. Thin starts with 200 pieces, warm starts from the same construction after 300 discarded sweeps with changed couplings, and spread starts with a product built from a join of two rings. There is one seed per combination. The two smaller targets were extended after 1,200 sweeps. The initial samples match the prefixes byte for byte. There are nine distinct chains. One sweep means as many attempted moves as the target count, including rejections. Every 20 sweeps we record a sample. The tables summarize the second half of each longest chain.

| Target | Sweeps per start | Volume R-hat | Distance R-hat | Peak share R-hat | Peak share range |
|---:|---:|---:|---:|---:|---:|
| 512 | 6,000 | 1.02 | 1.81 | 1.28 | 13.2–15.2% |
| 1,024 | 4,000 | 1.29 | 2.37 | 1.53 | 11.2–13.0% |
| 2,048 | 1,200 | 1.83 | 2.73 | 2.05 | 7.3–11.5% |

The cutoff in PLAN.md was 1.10 for the larger of rank-normalized split and folded R-hat. Even the 512 case passes only on volume among these three observables. At 2,048 the busiest vertex was meant to touch less than 5% of the whole web on average. All three starts missed. Falling peak fractions are encouraging but cannot be extrapolated while the chains disagree and budgets differ.

| 2,048 start | Mean pieces | Mean vertices | Mean dual distance | Busiest vertex | Pieces inconsistent with unit arrow timing |
|---|---:|---:|---:|---:|---:|
| Thin | 2,110.3 | 256.3 | 20.67 | 8.17% | 46.15% |
| Warm | 2,105.8 | 206.5 | 13.87 | 11.51% | 13.43% |
| Spread | 2,297.8 | 146.3 | 12.59 | 7.28% | 0.17% |

The first two agree within 0.22% in mean size, yet a trip across the first averages 49% more hops. Each measurement averages shortest paths from 32 sampled four-simplices to all others across shared walls. The final column counts pieces where assigning increments ±1 along arrows and 0 on spatial edges fails a triangle sum. This provides a sharp diagnostic of starting-shape dependence. It does not rule out a real-valued clock.

## What the spatial cuts show

The independent checker verified arrows, causality, wall pairing, incidence counts and a shortest winding-one walk of ten on all 36 selected snapshots. These comprise 6 starting controls and 30 midpoint or final snapshots, including shorter prefixes. For each we found two continuous piecewise linear time coordinates modulo one turn. A numerical check on every simplex verified that the clock gradient was timelike and all arrows advanced. This gives spacelike cuts on the lifted geometry. Periodic identification still applies.

The first clock maximizes the worst local margin inside the timelike cone. For edge increments g from a simplex vertex, inverse Gram matrix H and normalized average future tangent a, the margin is a·g − √[gᵀ(H + aaᵀ)g]. The second clock keeps at least half that margin and fits oriented increments divided by ten by least squares, with repeated incidences counted. These are two ways of measuring the same saved geometry.

Twenty generic phases per clock produced 1,200 evolved and 240 control sections. All had paired polygon faces, Euler characteristic zero and one connected component. They are correlated cuts, not independent universes. Connectivity alone cannot establish spatial topology or smoothness.

For a cut with intrinsic volume V compare the sum K of edge length times angular deficit to the equal-volume round sphere value 3V/R², with R = (V/2π²)^(1/3). The absolute column takes the absolute value of each edge contribution before summation. The calculation uses the induced metric and projected facet normals inside each intersected four-simplex.

| Last snapshot, target 2,048 | Signed / round | Absolute / round | Second clock signed / round | Second clock absolute / round |
|---|---:|---:|---:|---:|
| Thin | 1.32 | 4.58 | 1.30 | 4.42 |
| Warm | 1.42 | 9.04 | 1.32 | 6.67 |
| Spread | 0.89 | 6.50 | 0.89 | 6.50 |

Entries are medians over phases. In the spread case the median signed fraction of absolute bend was just 14%. Cancellation can make total curvature look close to round. The warm case shows that the clock choice matters quantitatively. Short-scale roughness can coexist with smoothness after averaging. The first clock's median mean spatial distances of 4.5, 6.3 and 5.2 hops leave too little range to test that limit.

The section calculation recovered the starting regular boundary's analytic volume and bend within 0.01%. On independent inscribed spherical hulls with 20, 80, 320 and 1,280 vertices the signed ratios approach one, reaching 1.00687. These controls check the estimator, not the model.

## A move worth testing only with a control

After the screen I counted a specific spatial 4↔6 rearrangement on the nine longest endpoints. It replaces two spatial tetrahedra sharing a triangle by three around a new edge, coned to the same past and future points. The reverse removes the edge. This is a local pattern with no need for global slices. The candidate counts at 2,048 were 0/0 thin, 87/15 warm and 288/1 spread for forward/reverse. Across all nine endpoints I tested the first and last candidate per direction where available, counting a singleton once. All 20 probes passed global causality, arrow agreement, winding, the period check and exact inversion. The census does not imply every candidate passes. No such extra step was used to generate the data.

A useful next trial would test whether an update that can also change the unit-timing mismatch fraction brings thin and spread starts together at 512. Retain the target weight and test the proposal ratios against an exact small example first. The 4↔6 pattern alone is unavailable at some endpoints and preserves the count of mismatched pieces in each accepted edit. Its denominator can change. A larger volume profile should wait until distances and incidence statistics agree. Slow mixing, separation into disconnected sets and a physical preference for roughness remain distinct possibilities.

See PLAN.md, SECTION_PLAN.md, REPRODUCE.md, section_endpoints.csv and trade_checks.csv. The summary and R-hat files with suffix _extended supersede the two smaller initial rows.
