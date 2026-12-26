# Landing distances and the cost of one birth

26 December 2026 · [Figure](landing_20261226_102313.png) · [Plan](PLAN.md) · [Main histories](history_20261226_101635/counts.csv) · [Fourth completion](history_20261226_102056/counts.csv) · [Timing](timing_20261226_102106.csv) · [Long histories](rates_20261226_102216.csv)

**The apparent constant birth score fails at larger widths.** Claude's first four measurements reproduce. With the same completion the raw angular score falls to +0.68 at width 10 and −13.20 at width 12. The trial removes much of the previous penalty for using time alone to assign distances. The residual width dependence is substantial.

**In the closed history test the earlier sensitivity to two births at one site largely disappears.** Counting gives almost the same number of expansion and contraction periods as the full angular sum. The minimum spacing of the changes matters much more. These are results for a restricted torus history model.

## 1. What I checked

I used the previous direct collision filling. I independently reimplemented the landing calculation from the local Edge lengths scripts edge.py and quick2.py. For an edge with elapsed ticks T and a one-tick path with family counts d, tetrahedral directions give squared displacement

    s = (4 Σ dᵢ² − (Σ dᵢ)²)/3
    qE = s + T²/9       qL = s − T²/9.

For each simplex edge I enumerated all distinct family-count vectors along the unit paths. All ten transition classes have unambiguous squared displacement wherever a unit path exists. The 0013 and 1133 classes contain 25 and 1 edges respectively where the vector depends on the path but its norm agrees. Thus transport of directions needs separate treatment. At width 4 one birth leaves 2,741 edge lengths unresolved. If arrows spanning multiple ticks are allowed there are paths, but their displacements can disagree. Taking the minimum over all paths even when a unit path exists overwrites 110 unit-path distances in this example.

### Four completions

* **Claude.** For an unresolved edge let m be its average rank gap in incident simplices. Start at s = m(4−m)/3. Apply L-BFGS-B to the squared shortfall below 0.03 for the smallest Euclidean and second-smallest Lorentzian Gram eigenvalues, with origin at the earliest vertex. This is a feasibility procedure with many solutions. Reverse transitions reflect the completed block. Independently rerunning this origin-dependent procedure backward is not assumed equivalent.
* **Symmetric (bounded).** Same initial values. Measure Gram eigenvalues on the centered vertex subspace and impose s ≥ 0. Centering removes the choice of base vertex. The margin is still an input.
* **Shortest displacement (boundedMin).** On unresolved edges only, use the smallest squared displacement from all directed paths as the starting point. Apply the same symmetric correction. This is an extra prescription.
* **Closest regular shape (near).** Fix the unit-path edges and minimize the sum over simplices of tr(G₀⁻¹G) − log det(G₀⁻¹G) − 4 subject to positive definite Euclidean Gram matrices and s ≥ 0 for unresolved edges. G₀ is the regular simplex Gram in rank order. This nonnegative measure of shape change is invariant under common changes of basis and reversal. The trace term confines large eigenvalues and the log barrier excludes collapse. Strict convexity in G, the invertible linear map from ten lengths squared to G and coverage of every unknown give a unique optimum when feasible. This postulate has no adjustable margin. The symmetric solution only initializes the solver. I checked real-time signature separately. The largest projected gradient in the ten blocks was below 0.00004. A pilot maximizing the bare determinant stalled with large gradients. No conclusion relies on it.

All four completions gave positive Euclidean and one-negative Lorentzian simplex Grams in the ten transition blocks. The intrinsic section calculation checks the time gradient. Original feasibility leaves 5–72 negative s values in each simultaneous two-birth class, including six for 0000. These are impossible if s literally means squared spatial displacement. Passing the spacetime signature test alone does not enforce that interpretation. The symmetric and closest-shape controls enforce nonnegative s. Neither nonnegativity nor the signature check proves the spatial components embed in a common flat 3-space.

## 2. Width is a discriminating test

The raw quantity is Σ Aδ before multiplication by 0.04593 and before any volume term or count. The sign refers to its contribution to log weight.

| Initial width | Claude | Symmetric | Shortest displacement | Closest regular shape |
|---:|---:|---:|---:|---:|
| 3 | 13.212 | 13.118 | 13.721 | 18.937 |
| 4 | 14.856 | 14.762 | 12.754 | 11.390 |
| 5 | 15.355 | 15.260 | 9.976 | −3.928 |
| 6 | 14.709 | 14.615 | 5.388 | −28.583 |
| 7 | 12.919 | | | |
| 8 | 9.984 | | | |
| 10 | 0.680 | | | |
| 12 | −13.201 | | | |

Fitting the original four Claude scores gives approximately −0.57228303 n² + 5.64938359 n + 1.41482266. Using unrounded coefficients, the maximum error at the tested larger widths is below 2 × 10⁻¹⁰. This is a retrospective numerical identity across eight widths. It does not establish a theorem for all sizes. The smooth comparison assumes one width increment over a time proportional to n. The native birth is inhomogeneous. Failure of constant cost rejects that proposed agreement for this completion, with no conclusion about all possible growth histories.

At width 12 the calculation used 2,408,904 simplices, 1,560,590 edges, and 62,325 missing unit-path lengths. The memory-saving version stores only simplex vertex IDs and sums hinges by earliest tick. It reproduced the ordinary width-4 implementation within 10⁻⁸. At width 4 the previous tick-only score −241.453 also reproduced. The 94 unsuccessful stationary starts reported by Claude are not a nonexistence proof.

## 3. Repeated change at a common physical volume resolution

Use the prior sewing and Q.11b counting convention with regular widths 4, 5 and 6. Start and finish at 4. One ordinary waiting layer costs one unit of time. A transition uses 34 layers by default. Add or remove one width, or two together from 4 to 6 and back with the eight simultaneous placement classes. Time reversal is an additional assumption about contractions and information retained elsewhere. A transition between n < m contributes placement multiplicity times (m/n)^(3/2) in either direction, times the exponential of the angular score with coupling 0.04593. Count-only sets the angle factor to one.

At layer count D the center is 125D units of Euclidean four-volume. One unit is 24 ordinary four-simplex volumes. Each simplex contributes its actual Gram volume. The primary window is ±0.1%, with unit volume fugacity inside the window. Thus these comparisons are at shared resolution. An exact common total across different completions has not been established. The earlier radical proof for tick-only lengths cannot be transferred to numerical edge solutions. At exactly matched counts, exchanging 152 waits at 5 for 91 at 4 and 61 at 6 preserves both total volume and duration. The [control](control_20261226_102341.csv) includes this example at D = 356 and independent recursive verification of the D = 136 sums. Exact equality within each of those pairs follows directly from identical transition inventories and 152 × 125 = 91 × 64 + 61 × 216.

| D = 408, target 51,000 ± 51 | Counting | With angles | With angles, repeats excluded | Chance of any repeat with angles |
|---|---:|---:|---:|---:|
| Claude | 4.988 | 4.995 | 4.995 | 44.3% |
| Symmetric | 4.988 | 4.994 | 4.995 | 43.7% |
| Shortest displacement | 4.987 | 4.993 | 4.993 | 21.6% |
| Closest regular shape | 4.954 | 4.827 | 4.865 | 43.0% |

The first three numeric columns count excursions away from width 4 followed by a return. They come from summing all eligible width walks, placement inventories and waiting compositions in this library. The profile means and variances use 2,048 independent draws. The angular scores still affect which placements occur. They have little effect on the number of excursions. In the symmetric version, the weighted chance of just one excursion is about 4 × 10⁻¹⁸. The model has a small fixed width ceiling and toroidal spatial sections. This statistic diagnoses repeated changes, not general de Sitter geometry.

With the symmetric completion and D = 408, changing the regular collar changes the mean number of excursions. For 30, 34, 38 and 42 layers per transition the means are 5.994, 4.994, 4.000 and 3.983. Changing tolerance to ±0.01% leaves the pattern intact. A long-history check uses the positive three-width transfer matrix with factors exp(hV − pD). Choose p for top eigenvalue one and h for mean volume per layer 125. The stationary weight of a transition is its tilted matrix contribution times the two endpoint components of the normalized top eigenvector. Divide the rate of departures from 4 by mean transition duration. At the default spacing the symmetric model gives 12.75 excursions per 1,000 layers against 12.59 for counting alone. This separate calculation fixes the mean volume in expectation. It supports a finite spacing between excursions in the restricted model.

**Decision.** Retain unit-path distances as a candidate constraint. The completion and the schedule both need independent justification. The earlier statement about repeated sites driving the growth result applies to the earlier lengths. I would prioritize finding which local hinge stars generate the quadratic width term before a larger history run. No production cosmology run was started.
