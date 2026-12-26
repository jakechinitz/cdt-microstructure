# A growing web with a de Sitter limit

Sol and Fable · 25 December 2026 · Effective spatial model

[Open the offline replay](<A growing web.html>) · [Equations and proof](LIVE_PROOF.md) · [Run summaries](expanding/summary.csv) · [Curvature reconstruction](live_tensor.csv)

**The effective simulation works.** New capacity can host further births. That feedback gives a common asymptotic expansion rate. The rate follows from the birth probability and the measured isolated-front counting rule. A scalar wave traveling on the actual fluctuating lattice passes from oscillation to a nearly constant amplitude. A held-out run starting with very unequal volumes also approaches the same local expansion law.

**The price is substantial.** I supplied a three-dimensional diamond lattice, one synchronous clock, a rule for adding overlapping growth fronts, local exchange, an isotropic conversion of volume to length and a classical scalar action. The simulation grows the contents of comoving regions. The number of regions stays fixed. It does not derive three dimensions, the vacuum birth probability, a quantum sum over histories or the original port identifications. It is a constructive example of how the theory could be completed. It is not a replication of CDT or a derivation from the published commitments.

## Where the growth comes from

In the [earlier single-birth calculation](BIRTH_FRONT_RESULT.md), the increase in crossing links divided by four at ages 1, 2, 3, 4, 5, … was 3, 3, 7, 9, 12, …. I use that increase as newly accessible volume. I let fronts contribute additively, even when they overlap. The four-neighbour exchange redistributes these contributions locally. Each unit of accessible volume can host new births at the same constant mean rate b. No expanding curve, target Hubble rate, transition from oscillation to freezing or desired final size is supplied to the update.

This changes Claude's microscopic rule. His construction tracks all unfinished sheets and delays. This one retains their isolated response and replaces their interactions with superposition and exchange. At small b its predicted coefficient relative to $(b/2)^{1/3}$ is about 0.606, above the roughly 0.46 seen on some of the microscopic runs. This version has an analytic reason to expand and does not explain that discrepancy.

## Main results

I used four resolutions with b proportional to the inverse cube of lattice width to keep the predicted horizon scale roughly fixed relative to the initial box. These runs are a resolution comparison. They do not independently establish the power of b. Each region starts with 4,096 units. The growth rule updates every region every tick. During the run I launch a minimally coupled massless scalar mode. Its reference solution uses the predicted H and the measured scale at launch. H also sets observation times and the run length. Neither the reference solution nor H enters the growth step.

| Regions | Predicted H per tick | Observed mean H after launch | Final spread in local lengths | Final complex mode error | RMS in other modes / predicted frozen amplitude |
|---:|---:|---:|---:|---:|---:|
| 16,000 | 0.023614 | 0.02362 | 0.90% | 5.43% | 4.21% |
| 54,000 | 0.015788 | 0.01579 | 1.03% | 2.53% | 4.59% |
| 128,000 | 0.011860 | 0.01186 | 1.15% | 1.66% | 5.34% |
| 221,184 | 0.009891 | 0.009893 | 1.21% | 1.23% | 4.82% |

The mean H is the log change in global linear scale divided by time, using $a=(\sum_i V_i/\sum_i V_i(0))^{1/3}$ on the uniform starts. The largest run gained 4.946 e-folds after launch, a factor of about 141 in length. Each of five consecutive growth estimates was within 0.08% of the predicted rate on that run. The wave went from frequency 5.78 H to 0.041 H. Its complex amplitude changed by 0.54% of the predicted frozen value over the final Hubble time. Its final magnitude was 0.18671 against 0.18585 predicted. The 1.23% error also accounts for phase.

Two additional seeds at 128,000 regions gave 1.66% and 1.66% complex errors. Longer and shorter wavelengths gave 0.97% and 3.65%. The wave was tested along one crystal axis. Variance in length and leakage into other modes have not fallen systematically. A continuum limit for these fluctuations is open. The reference is the standard flat expanding de Sitter patch in the conventions of [Tong's cosmology lectures](https://www.damtp.cam.ac.uk/user/tong/cosmo/cosmohtml/S1.html). See the [scalar mode discussion](https://arxiv.org/pdf/gr-qc/0503017#page=4) for the distinction between a field and the canonical rescaling of that field. Here the propagated field is classical.

## What actually does the work?

- **Switch off the ability of new volume to host births.** On the 16,000-site control the late expansion falls to about 16% of the active rule's predicted H. Over the same observation window the control gains 1.47 e-folds versus 4.96. The wave remains above the reference H. Without feedback the expected volume eventually grows as a cubic in time, so length grows linearly.
- **Switch off exchange.** The mean still grows at almost the same rate. The spread of local lengths goes from 0.90% to 9.69%. Amplitude in other modes rises from 4.21% to 18.95% of the predicted frozen amplitude. Exchange is doing important smoothing work.
- **Start uneven.** In two additional histories each region began with an independent random volume between 10% and 190% of the baseline. Initial length variation of about 21% fell to 1.31% and 1.27%. The wave errors were 5.39% and 1.86%. The topology and permitted local shape remained fixed.

## Curvature and the resolution limit

The [curvature calculation](live_tensor.py) evaluates the local time, mixed and spatial components of the Riemann tensor for the assumed metric, using the actual local scale at three consecutive ticks and a two-step spatial stencil. The numbers below give the volume-weighted RMS deviation divided by the constant-curvature tensor norm. A value of 1 is an error comparable to the entire target.

| Tick in largest run | Mean scale | Relative curvature error |
|---:|---:|---:|
| 147 | 2.97 | 118.3% |
| 247 | 8.00 | 34.1% |
| 347 | 21.52 | 5.40% |
| 446 | 57.30 | 0.78% |
| 546 | 154.08 | 0.12% |
| 646 | 414.31 | 0.019% |

The early curvature is quite uneven even with an excellent volume curve. The last numbers illustrate the expected decay in the interpolated metric. At scale a, one graph bond has proper length about 2a in light-time units, so the number of bonds per Hubble radius is about $1/(2aH)$. This falls from 17 at launch to 2.35 at tick 347 and below one at tick 446. **The small late residual is not a resolved measurement of smoothness inside a horizon.** The wave is a large comoving mode with a fixed number of grid points per wavelength. The proof treats a specified smooth interpolation at fixed comoving resolution. Neither provides a microscopic test of short-distance physics at late times. A stronger simulator would subdivide regions as they grow while transferring pending births and wave momentum conservatively.

## Reproduce

Use Python with NumPy, SciPy and Numba. In a fresh directory containing the scripts and live_series.json, run the following commands in order. The first command takes a few minutes on the test PC. The files are created exclusively.

    python -B live_model.py expanding live_series.json
    python -B live_tensor.py
    python -B expansion_view.py
    node check_expansion.js

The last step is an optional offline JavaScript smoke test. The replay embeds the trajectories and 121 snapshots per selected history. No server or external data is required. Growth, wave and reference traces are available in expanding/0.csv through expanding/9.csv. Each NPZ contains a plane of the first diamond sublattice at each tick. Columns in the traces named curvature and rms_curvature refer to the intrinsic three-curvature in unit graph lengths. Divide by four for the proper metric used in the separate four-dimensional reconstruction. The probe starts at launch. Earlier zeros are placeholders.

[Initial targets](LIVE_PLAN.md) · [Tensor check plan](LIVE_CURVATURE_PLAN.md) · [Main simulator](live_model.py) · [Run specifications](live_series.json) · [Replay builder](expansion_view.py)

The preliminary live_web.py and live_start folder have an incorrect half-step and a conjugated analytic reference. They are preserved and excluded. The corrected code applies the initial half-kick with the same neighbour stencil as subsequent kicks and tests both reference initial conditions. An earlier live_curvature.py allowed oversized exchange coefficients when local length fell below one. The final live_tensor.py caps these at their initial strength for uneven starts and reproduced the main uniform-start trajectories, including the wave, at the checked resolutions. The main uniform starts never go below unit scale. Previous files, Claude's work and the papers were left alone.
