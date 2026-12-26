# When the peak fades, where does its energy go?

26 December 2026 · [Original test plan](PLAN.md) · [Exploratory correction and independent checks](FOLLOWUP.md)

**The original transfer injects energy that persists.** Four extra neighbour exchanges at each split control the error for the smooth packets tested. Keep the correction as a numerical option. It dissipates short-scale information and cannot by itself implement reversible evolution.

![Pulse energy histories and cancellation on a fresh layout](energy_20261226_125905.png)

## The decisive comparison

Start a three-dimensional Gaussian at rest in the periodic box. Subtract its mean and use the same initial data on the fixed coarse network and both growing networks. The initial width is 45 parent pairs. Each growing network can hold up to 4,920,750 scalar sites. The classical mean scale, four release epochs, geometry, link coefficients, and slope penalty of 4 are inherited from Retained. The threshold rule uses independent local barriers. The seed rule starts scattered and advances one parent layer per decision. Neither growth pattern is determined by the pulse.

Endpoint energy differences are relative to the corresponding fixed network at t = 1.05. The separate engineering target is ±5%. The first three comparisons use seed 1206 and a Gaussian with standard deviation 0.065 L. The last row uses 1207 and 0.055 L after freezing the correction.

| Transfer | Thresholds | Spreading seeds |
|---|---:|---:|
| Original | +83.65% | +94.81% |
| Two exchanges per split | +8.11% | +8.29% |
| Four exchanges per split | +1.87% | +2.10% |
| Four exchanges, narrower independent pulse | +1.06% | +1.91% |

The original third split alone increased energy by 34.34% and 46.34% instantaneously. At fixed graph and scale from t = 1.05 to 1.40 the two original packets still finished with about 83% and 95% excess. This extra interval is a diagnostic outside the timing allowance. It does not test continuing expansion.

[Original series](series_20261226_125001_106523/) · [Two exchanges](flux_20261226_125154_040541/) · [Four exchanges](four_20261226_125343_786524/) · [Fresh controls](holdout_20261226_125708_555321/) · [Fresh growing runs](holdout_20261226_125744_677428/)

## The earlier 2.14× anomaly

With width 15 and layout 1201, inject a unit field displacement at the same worst pre-split input identified previously. Keep an identical control on the geometry just before injection. For the last threshold split the volume norm jumps by 2.137×. The largest point value drops from 2.115 just after the split to 0.079 at the end of the fixed-scale tail. The energy ratio to the unsplit control is still 3.194. Repeating with half the time step gives 3.198. For the seed layout the corresponding ratios are 3.081 and 3.083.

Starting with the worst single input at the first split, then allowing all four splits, leaves 4.36× and 4.67× the control energy. These are separate localized injections selected for field-norm gain. They do not give a maximum over all inputs or a growth exponent.

After four correction exchanges the last-split unit displacements retain only 3.92% and 3.77% of their unsplit controls' energy at the tail endpoint. The method strongly damps this kind of disturbance. It would be inappropriate to infer physical decay or information loss in the theory from this algorithm.

[Individual disturbances](spikes_20261226_125040_304317/) · [Corrected replays](checks_20261226_125639_886376/)

## What the small total error hides

For the fresh threshold case the final graph is a uniform diamond. Resolve its scalar exactly into the two eigenvectors of the Fourier-space sublattice matrix, including the relative phase of A and B. In the unexpanded chart the two squared frequencies are 4(n/L)² times (4 ± |1 + Σ exp(i k_j)|), with n the actual grid width. Divide at angular frequency 120. The band energies sum to the independent link calculation within 1.1 × 10⁻¹⁴ relative error on these runs. The seed endpoint remains mixed, so the same decomposition was not used there.

| Fresh threshold run | Smooth energy | Short-wave energy | Total |
|---|---:|---:|---:|
| Coarse fixed control | 0.368410 | 0.000022 | 0.368432 |
| Growing without correction | 0.374068 | 0.364466 | 0.738534 |
| Growing with correction | 0.355894 | 0.016435 | 0.372329 |

The four exchanges remove 95.49% of the uncorrected short-wave energy. Measured in units of the fixed total, smooth energy is down 3.40 percentage points and short-wave energy is up 4.45. The net is +1.06% before rounding. With the same filter artificially applied at all four dates to an unchanged coarse network, total energy is down 4.17% for the first pulse and 5.73% for the narrower one. The latter exceeds the 5% tolerance. This control identifies a bias even where no geometry needs repair.

For the previously difficult (1,−1,0) plane wave the endpoint field errors were 4.16% and 2.66% on layout 1204, then 3.89% and 2.80% on 1206, in threshold and seed order. [Plane data](directions_20261226_125516_199559/)

## Method and scope

Let M be the diagonal volume weights and A the positive graph Laplacian including division by M and spatial scaling. For canonical momentum p, field q, scale a and total quadrature weight V, the scalar Hamiltonian is

    H = [pᵀ M p / a³ + a qᵀ M A q] / (2 V).

Its value varies with the supplied expansion. Comparisons use the same times and integration steps within each pair. During the frozen tail the kick-drift-kick update conserves the modified quadratic H − h² (Aq)ᵀ M (Aq) / (8 a V). Maximum sampled relative drift for the smooth-pulse tails was below 6 × 10⁻¹⁴. This tests the time integrator only. Midstep observation uses scratch momentum, outside the simulated signal path.

To correct a transfer, round each local weighted degree divided by volume up to the first available bin 36, 45, …, 171. Call the result R. Each simultaneous exchange acts separately on the field and momentum by

    z'_i = z_i + (2/3) Σ_j w_ij [round32(z_j) − round32(z_i)] / [M_i max(R_i,R_j)].

Every edge contributes opposite volume-weighted changes at its two ends. Constants and the two weighted sums are preserved up to floating-point roundoff. In exact arithmetic without rounding this is a convex average. It contracts the weighted squared norm, which does not imply conservation of Hamiltonian energy. There is no extra register for discarded fluctuations. The correction is an added numerical assumption.

Four bits for the bin fit beside the last three 20-bit coordinate offsets. The transfer uses one FP32 pair per directed port per additional round. Reducing the initial interval from 100 to 92 steps remains above its checked stability minimum of 83. The other step counts remain 190, 194, 199 and 17. Total cost is 1,041 − 8 + 4 × 4 = **1,049 of 1,050 rounds**. The earlier 64-bit communication model, fixed split template, available sites, local storage and computational assumptions still apply. Diagnostic readings and the supplied classical metric are outside this account. This is a scalar propagation result on a prescribed expansion history. It does not derive de Sitter expansion, establish nonlinear stability or test tensor waves.

The next useful distinction is whether the transfer can avoid exciting the short waves while conserving information. Retaining the discarded detail in additional degrees of freedom would require an explicit storage and reversibility audit. Until then the smoothed version is a benchmark.

## Reproduce

Use Python 3.13 and the packages in Adaptive diamond/requirements.txt. Extract with sibling directories intact. Work from Irregular/Retained/Persistence with assertions enabled. Run serially. Every invocation creates a timestamped output. The chart reads archived data. The source files for the original transfer and the archived metric and coefficients are included.

```
python -B pulse.py fixed threshold seed
python -B spike.py
python -B filtering.py threshold seed
python -B recheck.py
python -B four.py fixed,fixed,1206,.065 stationary,threshold,1206,.065 threshold,threshold,1206,.065 seed,seed,1206,.065
python -B audit.py
python -B plane.py t4,threshold,1204,short s4,seed,1204,short t6,threshold,1206,short s6,seed,1206,short
python -B spectrum.py fixed,fixed stationary,threshold threshold,threshold seed,seed raw,threshold
python -B chart.py
```
