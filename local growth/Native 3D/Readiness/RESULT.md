# What survived the two 3D checks

**The earlier conditional gravity and smoothing results stand. The unrestricted 3D extension is on hold.** No positive-vacuum cosmology was run here.

## Scope of the existing results

* [Action calculation](../../PATCH_RESULT.md) gives a route to the leading weak-field gravitational action for matched metric histories with a specified reading of area and a continuation prescription. It does not select the history or establish all matter couplings.
* [Homogeneous growth](../../GROWTH_BRIDGE.md) gives the expanding de Sitter branch under positive vacuum and an expanding initial choice. These inputs are explicit.
* [Saved unequal-layer data](<../../Uneven growth/outcomes.csv>) show approach to local de Sitter curvature in all seven expanding cases. Worst final pointwise curvature error was 0.1311% across the seven. Dimensions could evolve differently in all three directions. Position dependence was along one axis. Two translation symmetries remained. Regions retained differing volumes. [A curved strip](<../../Uneven growth/Cell additions/Quick screen/RESULT.md>) was successfully inserted at a chosen time. This tested evolution of an admitted state.
* A geometrically compatible starting configuration is accepted as a postulate. Stability of a prepared state is a different question from generating a geometry from disconnected capacity. The inference still needed for the larger claim is that the microscopic changes realize that stable regime in a fully varying web. The first test below addresses the numerical evolution. The second targets one specific physical move.

## 1. Longer propagation fails the current qualification

[Criteria](PLAN.md) · [20 sites](crossing_20261225_214437_058954/n20_s4.json) · [24 sites](crossing_20261225_214437_058954/n24_s4.json) · [Half step](crossing_20261225_214437_058954/n20_s8.json) · [Comparison](audit_20261225_214733_807467/step.json)

The new oblique seed in length 8, with zero vacuum and amplitude 0.15, has three independent directions. The mean initial rate follows from the constraints. The table gives the largest absolute residual among angular energy, reconstructed metric energy and momentum. Limit 0.001. Large departures above 0.05 stop the run at a saved sample.

| Sites per axis | Start | t = 0.4 | t = 2 | t = 4 | Last t |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 0.000959 | 0.002052 | 0.02104 | 0.04417 | 4.8 |
| 24 | 0.000682 | 0.001716 | 0.01754 | 0.03662 | 5.2 |

Both miss at the first nonzero reading. The conservative sampled crossing estimates reached 0.413 and 0.440 of a box respectively. These are estimates from the largest metric eigenvalue, not a ray trace. Halving dt from 0.10 to 0.05 at 20 sites changed the peak residual at t = 4 by 0.000000232. Spatial refinement changed it by 0.00756. The accelerated angle kernel matched the original acceleration to 8.3 × 10⁻¹⁵ on a distorted fixture. The [17-site independent control](reference_20261225_214520_420792/n17.json) had residuals below 0.000013 at t = 4 but also deteriorated later. Neither solver has qualified for the full crossing.

[Inversion test](timing_20261225_214808_877623/inversion.json) found sensitivity to reversing the spatial coordinates. A separate [mirror-averaged diagnostic](mirror_20261225_214837_498321/n24.json) lowered the 24-site peak at t = 2 to 0.003945. That remains above the limit. The primary rule was unchanged. Any improvement should be judged by constraint propagation before assessing a scale factor.

## 2. One physical insertion fails at admission

[20-site test](patch_20261225_214616_856630/n20_j0.json) · [24-site test](patch_20261225_214616_856630/n24_j0.json) · [Whole-patch test](audit_20261225_214733_807467/integral24.json)

The regular solver has no law for replacing an arbitrary tetrahedron. We explicitly tested the earlier four-color ball, with the affine kinetic term per tetrahedron on the irregular patch. Each of fifteen children inherits the corresponding squared lengths and rates. The parent is replaced, so the net gain is fourteen parent volumes. At the best location on each grid the explicit wiring passed connectedness, four distinct reciprocal neighbors, polarity, exterior length and velocity preservation and recovery of the original graph. This is an inverse at admission. Reversibility after evolution was not established.

Every one of 48,000 and 82,944 starting placements failed the interior energy requirement. These are two discretizations of the same initial data. The best local residuals were 124.48 and 179.28. A second check at t = 2 also failed, but those inputs were already outside tolerance and are excluded from the primary claim. The energy failure stops this candidate before momentum and post-insertion motion.

A subdivision with identical connectivity preserved physical volume and the integrated energy to roundoff. Individual new points of that subdivision still had residuals because old curvature lives on the old edges. This motivates a test independent of the allocation to points. Each original edge sees three child wedges in place of one and three internal counterparts each see four wedges. Thus the change in the integrated spatial action for a copy is the sum of length times (6π − 14θ) over the six original edges. At zero vacuum the time contribution to the added energy is 14 times the parent kinetic integral. Subtracting the spatial change gives a minimum absolute imbalance per added volume of 28.68 and 41.32. Explicit full patch sums reproduce this change. The subdivision controls changed total energy by less than 9 × 10⁻¹⁴.

This rules out a quiet inherited copy with the exterior frozen in the stated model. Even allowing different internal velocities at fixed copied shape, the local diagnostic requires at least one child with shear norm above 18.93 on the fine grid, compared with a maximum parent norm of 0.417. Rebuilding the neighborhood or using a different transition remains open. A physical addition is only required for the stronger claim about growth by activation. A fixed-graph classical attractor test can proceed once its own numerical checks pass.

## Tensor check

[Tensor data](audit_20261225_214733_807467/tensor.json) · [Calculation](audit.py)

Project the flat real-time linearized action onto the two transverse traceless polarizations defined by the lattice momentum. Verify their closure modulo three coordinate shifts, the kinetic matrix and restoring signs. At all 4,095 nonzero sampled lattice momenta the restricted matrix had positive squared frequencies. The largest closure residual was 2.13 × 10⁻¹³. This uses the aligned symbol, conjugate to the collocated linearization up to the chosen real Nyquist convention. It tests a supplied subspace. It does not count the physical modes of the full quantum model.

Across 145 directions at 32, 64 and 128 samples per wavelength, the largest polarization phase-speed differences in coordinate units were 0.004779, 0.001202 and 0.000301. On the same flat background, using the separate stationary diagonal prescription instead gives splitting near roundoff. Both prescriptions reproduce uniform flat slices. Their short-wave tensor predictions differ. That is a direct example of why a successful background alone cannot settle the wave sector. Neither test measured a matter light cone, a quantum correlator, or its normalization. For a conventional reference see [Baumann on tensor perturbations and quantization](https://www.icts.res.in/sites/default/files/baumann_icts_dec2011.pdf#page=44).

## Time budget, conditional on a qualified solver

[Three step timings per size](timing_20261225_214808_877623/costs.json) gave medians of 0.946 and 2.023 seconds per step at 32 and 40 sites on the test PC. These are zero-vacuum timings. For planning, use a unit initial box in reference curvature units, step 0.25/n and half that, two seeds and two resolutions. Assume ten samples per curvature radius throughout. Resolution must be checked on the actual geometry.

* One expansion time, n = 32, 40 and 21 diagnostic outputs per trajectory gives about 49 minutes for the eight main trajectories. Allow roughly 1–2 hours with controls. This is a preliminary screen.
* Two expansion times, n = 80, 96 and 41 outputs, yields roughly 53 hours for the main trajectories by cubic cost extrapolation. Several days is a planning estimate. Memory use at those sizes exceeds the present comfortable headroom. Blocking or another machine and re-benchmarking would be needed. One box size and two expansion times would still be limited evidence.
* These estimates exclude repairs, a new physical birth law, and a quantum sum. There is no defensible completion date for those from these measurements.

To reproduce with NumPy, SciPy and Numba in this folder, run python -B crossing.py and retain its newly printed folder name. Pass that folder to python -B patch.py and python -B audit.py as their positional argument. Run compare.py, timing.py and mirror.py separately. The JSON reports accompany the code. The large intermediate arrays stay in the run folders on the PC.
