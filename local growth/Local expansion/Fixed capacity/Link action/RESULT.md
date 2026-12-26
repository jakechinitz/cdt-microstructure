# Moving waves pass. The regional growth law has a conditional derivation.

26 December 2026 · [Original criteria](PLAN.md) · [Larger test](HOLDOUT.md) · [Quantum test](QUANTUM.md) · [Mathematical derivation](DERIVATION.md)

**The fully built moving web met the wave criterion at two resolutions.** The reference four-link geometry gives the exact spatial neighbour stencil. The growth coefficient follows when we also take the paper's chosen gravitational kinetic term and assume a particular coherent sum. The microscopic rule that realizes this combination in a three-dimensional expanding web remains open.

![Wave tests and the width-sector obstruction](comparison.png)

The left legend gives regions across × starting tiles per region. The width calculation on the right is a separate, one-coordinate quantum test. Length there is the cube root of the mean volume ratio. The two panels do not represent one unified quantum simulation.

## 1. Propagation on explicitly changing connections

I kept the same travelling scalar mode, physical box, integer growth law, equal unit-link coefficients within each run, quadratic field transfer, momentum correction and proper-volume relative RMS. The reference is the previous continuous reduced-model solution. I recomputed it at intermediate times, with maximum discrepancy 1.34 × 10⁻¹⁵ at shared samples. The field comparison never enters the evolution. The earlier method waited until the end of each 0.01 interval to change the web. The centered method advances 0.005 on each side. This also halves the solver substep. The difference between the two controls therefore cannot all be assigned to timing.

| Regions × tiles | Sites at 0.5 | At 0.25 | At 0.50 | Highest sampled error |
|---|---:|---:|---:|---:|
| [4 × 7 earlier](../larger_20261226_142242_902213/mixed7.json) | 1,414,864 | 3.81% | 5.72% | 5.72% |
| [4 × 7 centered](waves_20261226_142956_198351/w4_7.json) | 1,414,864 | 3.25% | 5.40% | 5.40% |
| [5 × 6 centered](waves_20261226_142956_198351/w5_6.json) | 1,724,848 | 3.49% | 4.29% | 4.29% |
| [6 × 6 centered](waves_20261226_143401_607970/w6_6.json) | 2,989,552 | 3.26% | 3.42% | 3.50% |

The [regional screen](pred_20261226_142859_540104/) informed the resolutions. The last test was specified after the first pass. All centered tests include extra observations on both sides of the changes at 0.125 and 0.375. The largest started at 746,496 sites, changed on 45 intervals and finished in about 235 seconds on this PC. The largest absolute sampled mean momentum was 2.71 × 10⁻¹⁵. It was an irregular classical web with one passive scalar. This does not test tensor polarizations, arbitrary waves, unsampled times, long-duration stability, reversibility of the interpolator or a physical exchange budget. The geometry still follows the classical regional count update.

## 2. What can be derived

- **Spatial coupling.** Eliminate the center of each four-link quadratic star and obtain six differences among the four endpoints. Summing gives the precise 12-neighbour FCC stencil in the regional solver. The coefficient, choice of field and gravitational sign use the selected metric branch. This is exact on a reference diamond lattice.
- **Growth.** A marked chain of four-port insertions has n+1 gaps giving the same next graph. Under an equal coherent term per gap, indistinguishable final records, a specified diagonal and the negative kinetic sign, the exact quantum count model has an exponential mean for a range of positive vacuum terms. Choosing the coefficient from the full paper's N.10 gives a limiting rate √(Λ/3). At Λ=3 and spacings 1/4, 1/8 and 1/16 the exact late rates are 0.96825, 0.99216 and 0.99804. Changing the relative kinetic sign removes exponential growth while preserving unitarity. The strip itself has the wrong dimension. This is a counterexample to using an exponential mean as a sufficient test.
- **Many regions.** Combining the two ingredients at the level of a slowly varying phase gives the earlier regional equations as the volume spacing decreases. [Direct integration](symbol_20261226_143941_449253/) with four-link star elimination gave 0.99948 at spacing 1/32, compared to 0.99997 in the limit. The full multi-region quantum sum has not been evaluated.
- **A failure of whole-layer jumps.** One extra tile across a large block can add a great many cells. For the nearest-width quantum discretization of the same kinetic term the allowed volume growth is bounded by a power of time. This holds independently of the diagonal potential. At 64 initial tiles, the test's upper bound on length at time 3 was 5.67. The classical solution reached 19.07. The proof in [section 5](DERIVATION.md) covers this particular operator. A different basis with intermediate, bounded-volume changes has room to evade it.

## 3. Claude's update

I read the 14:32 Stage 1 summary and the One rule code and outputs in Free webs 2026-12-26. Claude measures the action cross term of two births after defining distances by a long-wave response. I independently refit the rounded measurements. The extrapolated ratios to the desired coefficient were 0.959 and 1.014 for the plain blur, 0.983 and 1.049 after relaxation, depending on the extrapolation order. The plain measurements were not monotone. Omitting one size at a time puts the relaxed quadratic limit between 1.031 and 1.079. These are sensitivities to a small data set, not confidence intervals. [Refit](claude_20261226_143747_713175/)

That supports the order and approximate magnitude of a candidate geometric term. It leaves the multiplicity of paths, signed transition amplitudes, residual vacuum contribution and fluctuation spectrum unresolved. I did not rerun Claude's four-dimensional measurements. His history model, the quantum strip, the regional equations and the moving wave are separate calculations.

## 4. Comparison with CDT

The native model has not reached the published CDT standard for emergence of de Sitter geometry. The [nonperturbative study of Ambjørn and collaborators](https://arxiv.org/abs/0807.4481) sampled a gravitational ensemble, analyzed the mean geometry and fluctuations, and reconstructed an effective action. Here the regional simulation starts with a selected effective action. Our [quantum calculation](algebra_20261226_143556_708980/result.json) evaluates moments on a different, much smaller configuration space. Neither site count nor accuracy of a test scalar closes that gap. Counting adjustable parameters does not compare the strength of assumptions such as a chart, allowed moves, branch, remap and history measure.

A fair comparison should use matching observables and boundary conditions. The [toroidal CDT calculation](https://arxiv.org/abs/1604.08786) found a constant mean volume profile in its ensemble and measured a covariance matrix. Our expanding flat-slicing initial-value problem does not demand a spherical volume hump. A credible next milestone is a single three-dimensional microscopic ensemble that determines growth and its fluctuations without feeding the regional evolution law into it. Derive or measure the effective kinetic term from transitions at several sizes, and test observables sensitive to spatial geometry as well as the mean rate.

## Reproduce

Use Python 3.13 and the pinned packages in Adaptive diamond/requirements.txt. Keep the tree together. Run from Local expansion/Fixed capacity/Link action. For the same thread configuration set OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1. The spatial search uses three workers. Saved comparisons use the archived results. New calculations write timestamped folders. The archive includes the earlier comparison field and the previous failed run.

```
python -B results.py
python -B plot.py
python -B predict.py
python -B wave.py 5,6 4,7
python -B wave.py 6,6
python -B quantum.py
python -B coupled.py
python -B width.py
python -B claude_check.py
```
