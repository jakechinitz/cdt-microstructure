# Did stuttering raise the peak spectral dimension at 260k?

31 December 2026. **SAME by the prewritten rule.** Both stuttering histories have peaks within 0.010 of the calm mean in the primary sample. The conclusion held on a second set of archived frames. No production weights, histories, queues or papers were changed.

[Comparison chart](comparison.png) · [Plan](PLAN.md) · [All mean curves](means.csv) · [Sensitivity results](summary.json)

| History | Prior classification | Primary peak | Difference from calm mean | Repeat peak | Difference from repeat calm mean |
|---|---|---:|---:|---:|---:|
| H1 | Calm | 3.532 | | 3.504 | |
| H2 | Calm | 3.519 | | 3.542 | |
| H3 | Stuttering | 3.526 | −0.00001 | 3.461 | −0.062 |
| H4 | Stuttering | 3.516 | −0.010 | 3.519 | −0.004 |

The reference averages are 3.52558 and 3.52289. Both H3 and H4 had to lie within 0.30 of the reference and below 4.5. A peak more than 0.50 higher or above 5 would flag a difference. Neither warning occurred. The rule describes this sample and has no calibrated statistical confidence level.

## Scope

The walk crosses shared tetrahedra between four-simplices throughout spacetime. Its spectral dimension describes the scale dependence of return probability. This is a finite-volume maximum. It cannot establish a spatial dimension of three, a limiting spacetime dimension of four, or a continuum limit. The reported [CDT warning about spectral dimension above four](https://arxiv.org/pdf/1503.08794#page=5) motivates checking for an increase. Its appearance in some simulations does not imply that every alternating configuration has it.

H1–H4 share ancestry, had adaptive volume control and retained long memory. Two histories per class do not establish equilibrium. All runs were at the same nominal couplings. The [CDT finite-size study](https://arxiv.org/pdf/1704.04373#page=7) tracks a susceptibility peak as the coupling varies. Our use of the extrapolated crossing near N41 = 110k comes from fitting published values as in J.14. The old 260k runs sit beyond that estimate. The classification here follows their observed alternation. It does not demonstrate that the runs equilibrated on opposite sides of the transition. A clean 64k pair would still be below the estimated crossing in volume and could not by itself test passage through it.

The primary peaks are interior, covering 274–358 steps in H1 and 358–470 in H2–H4. At the left edges of the peak bins the mean return probabilities are about 57–91 times the uniform 1/N4 contribution. This alone cannot eliminate finite-volume effects. At much longer walks, differences are less stable. For example, at 1,062–1,394 steps H3 is about 0.08 above the calm mean in the primary sample and 0.43 below in the repeat. The two H histories with stuttering show no consistent shared increase there. A whole-graph trace can also average over opposite distortions in alternating layers. The prior [H4 spatial contrast](../H%20coarse%20gravity/REPORT.md) remains a warning.

## Samples and checks

* Four snapshots per history in each comparison. The fixed primary relative sweeps were 400k, 460k, 520k, 580k. The supplemental sample, selected after the primary result, used 410k, 470k, 530k, 590k and different independent probe seeds per file. These are additional views of the same four runs. Every uncompressed SHA-256 matched its historical state log, and every graph passed connectedness and five-way reciprocal adjacency checks.
* With one snapshot omitted at a time, or one probe column omitted across the sample, every classification stayed SAME. The largest absolute peak offset in those primary checks was about 0.124. Averaging the probabilities before taking the logarithmic slope also passes. Combining all eight frames per H yields 3.516, 3.530, 3.486, 3.518.
* On a saved Low B 32k frame at sweep 180k, the accelerated and direct curves agreed to \(1.13\times10^{-10}\) in dimension, with the direct peak at 3.1644. A separate short NumPy check agreed to \(1.52\times10^{-13}\) in return probability. The known complete graph K6 agreed to \(9.1\times10^{-14}\).
* As a supplemental numerical sensitivity test the same code measured 7.92 on an artificial 518,616-node degree-five graph with exact peak 7.58. It can register a large overshoot at comparable graph size. This control is a periodic six-coordinate walk with internal direction choices, outside the CDT ensemble. It does not establish sensitivity to a particular physical phase or precision for small effects.
* One file at a time, one low-priority worker, 320 MiB process commit limit. Measured peak committed memory was 122.1 MiB across the checks. The build coincided with one longer interval between 64k progress entries. The 64k ramp continued.

## Reproduction

Use the source files in this directory from a fresh output location. The scripts use exclusive creation. The geometry archive path is C:/cdt_phase_test/large_volume_2026-12-08/runs. The measurement wrapper is for 64-bit Windows with NumPy, psutil and a CPU supporting AVX2 and FMA. Build walk.c with zig cc -shared -O3 -mavx2 -mfma walk.c -o walk.dll. Run python -B on measure.py, extra.py, summarize.py and figure.py in order. The figure uses Matplotlib. [Primary raw estimates](curves.jsonl) · [Repeat estimates](additional.jsonl) · [Artificial graph check](positive.json).

For a symmetric five-neighbour transition matrix A and random sign vector z, the estimate at s = 2t uses \(\|A^tz\|^2/N_4\) averaged over four probes. Its expectation is the normalized trace of \(A^{2t}\). The 22 rounded log-spaced half-times, generator seed 3, saved simplex order and order of averaging match claude_dimension_32k.py. Graph reordering permutes the signs together with their vertices. Compute \(-2\Delta\ln P/\Delta\ln s\) per frame and take the peak of the mean curve for each history.

For speed, expand \(x^{2t}\) as a sum of Chebyshev polynomials \(T_{2m}(x)\) with coefficients \((2-\mathbf{1}_{m=0}){2t\choose t-m}/4^t\). The even moments follow from \(T_{2m}=2T_m^2-1\). Keeping m through 212 leaves absolute truncation error in normalized return probability bounded by \(2\exp(-213^2/1200)<10^{-16}\) before roundoff. A direct 1,200-step walk was used for the small-frame numerical check. No new Monte Carlo histories were generated.
