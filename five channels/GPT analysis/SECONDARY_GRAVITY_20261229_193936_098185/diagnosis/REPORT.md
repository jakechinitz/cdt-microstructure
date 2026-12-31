# Why did 32k Web 1 give 1.66?

29 December 2026. Exploratory diagnosis on saved data. See [the locked comparison](../addenda_2_and_3.json), [the plan](PLAN.md), and [the stiffness comparison](stiffness.png).

## Finding

There is a reproducible low volume stiffness in these histories. The simple explanation that choosing every 200th sweep or fitting the center incorrectly produced 1.66 is disfavored. The measured fluctuations are larger than expected if the finite 32k bulk coefficient equals the bare boundary coefficient under the paper's conversion. The data cannot separate a common sampling bias, finite-size physics, a different effective action, and a genuine mismatch of the two coefficients at equilibrium.

The original width rule gave NOT EVALUATED. The later sensitivity test gave DISAGREE for Web 1 alone. Web 2 failed fit quality and stationarity. The two starts disagree on shape. Both averaged approximately 1–1.6 excess N41 over target in each of the last five 20k blocks, beyond the monitor's one-piece tolerance. These warnings survive this analysis. The alternate test was introduced after the early widths were seen. Neither test measures a force from a localized source.

## What drives the number

The full paper J.11 and J.14 identify R = C s^(4/3)/k, with C = 0.0765030989268947. For corrected s = 0.53265 the numerator is 0.033032. Agreement within the locked band at this width requires k between 0.02643 and 0.04129. Measured k = 0.019897. At that fixed k, even reaching the upper edge R = 1.25 would require the corrected dimensionless width to fall about 19%. An independent evaluation of the same dictionary using the spatial-volume column G3/a² and the bare sqrt(3)/(16 ln 2) gives the same R. Changing the common length scale cancels from this comparison.

| Check | Result for Web 1 |
|---|---:|
| 500 locked profiles before centering bias correction | 1.5425 |
| All 25,000 profiles before correction | 1.5436 |
| 50 offsets of 200-sweep cadence, central 95% of raw readings | 1.514–1.573 |
| Reverse layer order, raw | 1.557 |
| Interior fractions 0.3 through 0.8, raw | 1.499–1.651 |
| Locked correction included | 1.6602 |
| Same fixed fit, projecting out linear residual correlation with total volume | 1.6560 |
| Different stiffness estimate at the same corrected width | 1.777 |

Projection is a diagnostic of immediate volume fluctuations. It cannot undo the distributional effect of a different volume penalty. The historical A4 analysis on its last 200k sweeps reproduced 1.06415, with 1.056 and 0.993 on the two thinned halves. A4 has different couplings, period and volume control. Its role is a positive software check only.

## How slow evolution enters

For each selected pair compute y = (P_next − m_next P/m)/sqrt(m) with P = V/2 and full-window mean m. Subtracting a separate mean in each time block partitions the sum of squared residuals exactly into within-block and between-block contributions. Hold the pair set, fitted width and centering correction fixed. Recalculate the weighted local stiffness with the within-block sample degrees of freedom.

| Block length | Between-block share of squared variation | Apparent R using only within-block variance |
|---:|---:|---:|
| 50,000 | 4.7% | 1.59 |
| 25,000 | 19.1% | 1.38 |
| 10,000 | 28.2% | 1.22 |
| 5,000 | 36.4% | 1.11 |

This is why a short run can look compatible. The experiment does not license dropping slow variance. Physical equilibrium fluctuations also have slow Monte Carlo modes. The locked estimate of 13.5 effective samples uses the slowest of three observable proxies. Effective sample estimates differ for the actual pair residuals, roughly 11–83, and for the fixed-mean variance influence, about 110. None bounds the time to mix across unseen configurations. Removing any single 25k block and holding the correction factor fixed gives 1.60–1.65. See [observed data checks](observed.json).

## What the estimator can recover

The surrogate is the historical Gaussian kinetic Hessian plus the total-volume penalty, on 40 layers with Web 1's fitted scale. It omits microscopic constraints, extra potential terms, slow transitions between different geometries, and positivity at the edge. It tests an estimator under that assumption. No physical web was evolved.

* At known R = 1 the exact population value with the true center is 0.99983. A 20,000-frame independent ensemble gave 0.949 raw and 0.998 corrected. At input 1.66 the corrected result was 1.657.
* [Initial tests](synthetic.json) used 180 ensembles of 500 profiles per input and correlation setting with one typical correction per input and five individually corrected checks. The first correlated trial was less persistent after centering than intended.
* [Stronger check](slower_exact.json) selected a stationary Gaussian mixture by approximate agreement with five observed residual lag correlations, without optimizing R. A grid of twelve mixtures gave a slow variance fraction of 0.75 and decay length of 24 saved frames. The median simulated lag correlations at 200 and 5,000 sweeps were 0.503 and 0.120 versus 0.548 and 0.172 observed. This is an approximate match. The observed between-quarter variation exceeded the central 95% of these simulations. Across 200 new 500-frame series at R = 1, each corrected at its fitted parameters, the median recovered ratio was 0.911, central 95% 0.794–1.048, maximum 1.303. The last column of corrected_checks contains the individually corrected values. The earlier quantiles in the JSON use the shared correction. These simulations overlap the pilot in slower.json and are counted only once.
* Power in the highest third of the cosine modes of the spatial pair residuals was 31.96 against a median 14.74 in the slower unit-ratio model. All three bands were elevated. This tests the joint Gaussian model and normalization, not the cause of their discrepancy. Zero exceedances are not a probability of the theory being wrong.

## A second measurement of stiffness

[Conditional method](conditional_checked.py). Within unaligned profiles, condition on all layers except two nonadjacent ones and on their sum. Estimate how volume divides between them. The pin and any energy depending only on total N41 are constant for this hypothetical redistribution. The effective model uses a flat conditional measure and action k Σ 2(x−y)²/(x+y) on adjacent spatial volumes plus b Σ x^(1/3). The latter is a nuisance coefficient. The symmetric form agrees at leading order around equal neighbors with the local squared-difference action. This is an assumed effective model. Integrate the two-layer split from minimum volume 5 by Gauss-Legendre quadrature. Include a fixed random quarter of eligible pairs, selected using only their neighbors with mean at least 400 for the main 32k check. Correlations between pairs remain. Report time-block linearized errors, not independent-pair errors.

* [Fits](conditional.json) give Web 1 k = 0.01858 with maximum nominal block error 0.00099. Two cut variations give 0.01832–0.01901. Increasing quadrature from 96 to 160 nodes makes no material change. A log-volume nuisance term gives 0.01866. Forward and backward asymmetric actions give 0.01309 and 0.01278. Magnitude depends on discretization. None reached 0.02643. A4 gives k = 0.03552 with the symmetric method and a cross-check ratio around 1.12 using the raw width from its last 100k.
* [Integer-grid synthetic splits](conditional_validation.json) with the same covariates and assumed potential recovered 0.03303 as 0.03284 and 0.01858 as 0.01904. This checks numerical identification under the model, not the model's completeness.
* [Other histories](across.json) show conditional k = 0.01618–0.01918 on ten saved r = 5 histories. Web 1's four quarters give 0.0193, 0.0211, 0.0164, 0.0182. Thresholds were 200 for 16k, 400 for 32k and dispersed fresh 64k, 800 for concentrated inherited 64k. These comparisons span different shapes, periods, starts and volume control. The 16k parents are related to the 32k pair and the four inherited 64k runs share an ancestor. These are not ten independent gravity tests. The additional fit uses the same histories as the primary estimator and both share the same conversion to gravity.

## Decision and next discriminating test

The finite-volume match faces a real negative result under the sensitivity rule. The most important unresolved alternative is common model or ensemble bias. No saved profile contains an independent determination of the physical coupling. There is no basis here for changing r or selecting a shorter window.

Before a larger production run, test linear response at the same r, period and volume. Specify small opposite signed sources for a translation-invariant volume mode, for example the power of a nonzero Fourier mode of the volume profile. Fix the mode list, source sizes, and convergence criteria first. Predict the difference of the two means from the zero-source covariance and check the zero-source limit with independent histories. Include the common volume-control warning. A failed response check flags sampling, nonlinear response or implementation issues. A passed check tests equilibrium response in that mode only. It cannot validate the conversion to Newton's constant. For that, independently measure a calibrated localized-source response or a second gravitational observable, and compare at more than one settled volume with matched geometry. Neither extension has been started.

## Reproduction

Use the existing Python environment on this computer. Preserve this directory and run copies of the scripts in a new empty sibling folder under the same scored output. The scripts use exclusive file creation. Run diagnose.py, surrogates.py, slower_exact.py, conditional_checked.py, conditional_validation.py, across.py and chart.py in that order. The initial conditional.py attempt failed to converge with the added log term and is retained for provenance. The checked version uses a damped line search. The faster fit grid is algebraically equivalent to the legacy grid and both locked branches were matched to 1e-8 or better. The sampler and previous registrations were unchanged.
