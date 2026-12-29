# Independent tests for the native α = 1 sampler

26 December 2026. The test fixture, controls and clock probes ran on this PC. No production simplex sampler was present in the shared research folders when checked. This run does not establish de Sitter emergence. It provides three distinct checks for that experiment.

## 1. Can we trust the sampling probabilities?

The exact test includes **258 unmarked configurations and 442 unordered transitions**. Start with state 0 in fixture.json, the 80-simplex product seed. Admit the legal single 2→4 moves from it, a second 2→4 from those children, and one timelike split adding four simplices directly to the seed. Include the corresponding inverses. The resulting finite graph is connected through the seed. Restrict proposals to these transitions for this check only. Rejection must leave a counted visit. Hold λ = 0 with no volume potential. The volume limits alone would admit a different set. This test reuses the previously verified cone checker but implements independent move enumeration, isomorphism and probability calculations.

Each state specifies simplices and timelike edges as sorted vertex tuples. Preserve edge type and identify global time reversal. A simplex image and a bijection of its five vertices force the mapping across every wall. catalogue.py starts from every ordered root with a minimal invariant signature and develops the dual traversal. Minimal codes identify states, and their multiplicity gives the symmetry order. No numerical ordering of the input vertex names is physical. All 258 representatives passed full causal checks and agreed with randomly relabelled copies. No winding cut or simplex was marked.

The probability is proportional to exp(angular log weight)/|Aut|. Each log weight was checked both hinge by hinge and by the closed-manifold count formula. The divisor is for the chosen un-oriented edge-coloured complex. A separate physical time orientation, fixed boundary, labelled site or volume potential requires recalculating the target. The 80-simplex seed has eight symmetries. The four extra simplices produced by splitting one timelike edge gain a factor of four per geometry compared with two 2→4 moves at the same volume.

| Sector | Classes | Exact probability | Deliberately wrong proposal correction |
|---|---:|---:|---:|
| 80, original | 1 | 0.067750% | 1.153446% |
| 82, one 2→4 | 8 | 3.549354% | 52.963456% |
| 84, two 2→4 | 248 | 94.730028% | 45.469270% |
| 84, edge split | 1 | 1.652869% | 0.413827% |

**Conditional on 84 simplices, the edge split receives 1.714898%** in this restricted catalogue. This is a counting test. It gives no estimate for the full ensemble's expansion rate.

For the reference proposal, choose uniformly among the D_i legal elementary sites at state i. The counts m_ij include all sites reaching the same class j. Enumeration confirms m_ij/Aut_i = m_ji/Aut_j on every pair. Metropolis acceptance therefore uses min(1, W_j D_i/(W_i D_j)). More generally use the actual q_ji/q_ij with the target π_j/π_i. Do not apply the site factor twice or copy this acceptance formula to a different proposal.

The maximum equilibrium flux discrepancy is 1.36×10⁻²⁰ and the stationarity error 2.61×10⁻¹⁸ or less. Omitting the site correction gives a stationary distribution proportional to D_i π_i, with total variation error 0.505. An exact enumerator can test balance without waiting for a long trajectory.

The preregistered two-million-proposal target of TV below 0.02 **failed**, with 0.03318 and 0.03294 from the seed and split states. A longer follow-up of 20 million per start gave 0.01059 and 0.01121. Each run discarded 10,000 initial proposals. The longer test does not erase the first failure. The accuracy of a different implementation needs its own uncertainty and mixing diagnostics.

## 2. Does the Euclidean geometry resemble a four-sphere?

The strategy follows the distinction between global shape and additional geometric observations in [Ambjørn et al.](https://arxiv.org/abs/0807.4481) and [Klitgaard and Loll](https://arxiv.org/abs/2006.06263). The distance matrix test below is a separate diagnostic introduced here. It does not reproduce their curvature estimator. No prior cosmological campaign supplies a parameter or a passing result.

Draw volume-uniform four-simplices, and measure shortest distances on the dual adjacency graph. The seed, timestamps, vertex names and Monte Carlo index supply no centre. From training origins only, set R = 2 median(distance)/π. For two uniform points on a round four-sphere, the angle u = distance/R has density 3 sin³(u)/4. The corresponding CDF on [0,π] is 1/2 − 3cos(u)/4 + cos³(u)/4. Test it on other origins.

A stronger requirement examines distances between many landmarks simultaneously. On a round four-sphere the matrix cos(d_ij/R) consists of dot products of unit vectors in five dimensions. Its eigenvalues must be nonnegative with at most five positive modes. The residual measures the fraction of the matrix's Frobenius norm outside that cone. A three-sphere also passes this rank test, so the independent dimension check is essential.

The thresholds were recorded before the controls in GATES.md. For median distance at least 12, screen for CDF error ≤0.05 and residual ≤0.15, plus local dimension 3.6–4.4 over a resolved interval. A missing dimension estimate is inconclusive. The CSV column screen reports only the first two shape statistics and distance resolution.

| Synthetic reference | Mean CDF error | Mean residual | Mean local dimension | Combined passes out of 8 |
|---|---:|---:|---:|---:|
| Round S⁴ | .0014 | .0012 | 3.90 | 8 |
| Round S³ | .0403 | .0015 | 2.95 | 0 |
| Round S⁵ | .0303 | .2807 | 4.87 | 0 |
| Flat periodic 4-space | .0984 | .5084 | 3.94 | 0 |
| S² × S² | .0429 | .3386 | 3.92 | 0 |
| S³ × S¹ | .0158 | .2811 | 3.87 | 0 |
| Two S⁴ joined at a point | .1439 | .3037 | 3.83 | 0 |

These are exact continuum distance generators at nominal radius 24, with independent random samples. They validate discrimination on these examples only. Graph discretization errors still need calibration on known discrete reference geometries at comparable resolution. Four tiny native controls were below median radius 12. The two 268-simplex constructed examples missed the CDF target and have unresolved small-ball dimension. They were created by hand. They are not samples from the desired measure.

The seed has topology S³ × S¹. Its handle cannot disappear under manifold-preserving moves. The question is whether an approximately round region comes to dominate the volume while non-spherical structure shrinks in relative importance. Report the entire volume first. Do not remove troublesome regions to improve the fit.

The ensemble procedure uses one scale per size, keeps 25 fixed scaled CDF ordinates, separates origin covariance from between-history covariance and reports a finite-origin noise estimate. Negative subtracted modes are retained to expose insufficient statistics. Use the radius exponent, multiple starts and statistical gates in GATES.md. No production covariance, effective action, second distance calibration or continuum extrapolation has been demonstrated.

## 3. Can we measure expansion without assuming common slices?

For one independent time winding, intrinsic.py projects the signed time-edge increments onto closed cochains, minimizing an incidence-weighted quadratic norm. Normalize by a primitive period. Reject inconsistent periods. On the 80-simplex seed this naive clock increases on all T edges yet fails inside 64 simplices. Its raw results are retained in clock.csv. The empty profiles.jsonl records that no naive test profile qualified.

cone_clock.py first tries the unit increments when exact. Otherwise it uses the period alone and searches over all added vertex potentials. For covector g on a simplex, local inverse Gram matrix H and unit future tangent a, a valid clock requires

    a·g > sqrt(gᵀ(H + aaᵀ)g).

The code maximizes a shared margin using linear supporting planes of those cones. It validates the candidate afresh by checking every triangle curl, future edge and gᵀHg < 0. The optimization is an observer prescription with a numerical tolerance. It has no place in the statistical weight. A valid clock need not be unique.

For a passing piecewise-linear phase t, obtain a spatial volume profile by pushing each simplex's Lorentzian volume through t and multiplying the density by sqrt(−gᵀHg). The pushforward is a normalized cubic spline from its five vertex times. A bin's volume density divided by its section area is a mean lapse. Integrating with the lapse recovers the total Lorentzian four-volume. The phase is periodic and the oriented cover unwraps it. A varying lapse is crucial. A single rising arc on a short periodic history cannot prove long-term expansion.

The checked clock returned 26 profiles in 28 constructed tests, including both spread cases after 32 splits. There are duplicate control states across these tests. The two concentrated 32-split cases exceeded numerical resolution. certificate.py independently gives a rational, explicitly constructed clock on both using the known construction. It is an existence witness, separate from blind recovery.

### A rigorous limitation on this clock class

Split one edge 32 times always toward the same endpoint v. The final 32 timelike chain segments after the first inserted vertex have the same four surrounding vertices. Each segment is the sole timelike edge of four simplices. On a consistent local lift, order the chain times increasingly. Average the clock over permutations of the four surrounding vertices. The future timelike covectors form a convex cone and the permutations preserve these four simplices and the oriented edge. Thus if the original clock works, taking all four surrounding times equal to their mean also works locally, **without changing any chain increment**.

With A and B the offsets of successive endpoints from that mean, exact inversion gives

    gᵀHg = −4(2A² − 7AB + 2B²)/11.

For endpoints on the same side of the mean, the smaller absolute offset must be less than ρ = (7−√33)/4 times the larger, about 0.313859. Among 33 increasing times, at least 17 are on the same weak side. On those 16 consecutive edges the largest increment divided by the smallest exceeds (1−ρ)/ρ¹⁵, over **24.28 million**. The witness sets successive inserted times to 1−4⁻ʲ, with the old endpoints at 0 and 1 in that slab. Exact arithmetic confirmed a strictly timelike gradient throughout both complexes.

This bound concerns continuous, piecewise-affine time functions with timelike gradient in every simplex. It is not a physical redshift, an impossibility theorem for clocks in general or a reason to discard concentrated histories. Measure whether such configurations dominate before interpreting an expansion rate.

## Running and reviewing

Use Python with NumPy, SciPy, Numba and SymPy. Keep this folder beside Simplex without slices. No production sampler changes were made.

* Run python -B selftest.py here to check the 258 classes, relabellings, mixing controls, synthetic distances and two clock profiles. This passed.
* fixture.json includes the states and directed transition multiplicities. target.csv supplies class probabilities. An independent sampler can write one JSON object per line with simplices, timelike and an optional integer visits. Run python -B compare.py visits.jsonl on the restricted test. Rejected attempts count. Arbitrary integer vertex names are accepted.
* For a single geometry run python -B shape.py snapshot.json with a simplices array of sorted five-tuples. For equal-weight production snapshots run python -B ensemble.py saved.jsonl new_summary.json. Use post-burn-in rows with chain, step and simplices. Keep a separate fixed-N4 bin for each size. The batch script loads records into memory. For soft volume windows, measure raw volume mixing separately before conditioning. The report needs enough independent starts and sizes to be interpretable.
* For time profiles call cone_clock.trial(K,T) with sets of sorted simplex and edge tuples. The first output reports validity. Inspect the second output only for valid cases. The clock functions assume known one-winding topology, consistent edge colours and valid triangulations.
* Scripts that produce named tables open new outputs exclusively. Use a fresh sibling folder for a new run. No existing files need to be removed.
