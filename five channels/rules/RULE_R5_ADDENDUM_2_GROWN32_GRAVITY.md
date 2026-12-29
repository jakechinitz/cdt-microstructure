# R5 addendum 2 | Gravity in the two fresh 32k descendants

29 December 2026, Eastern time. The adjacent lock file records the local clock, interval of the live sampler and SHA-256 digests. This is a prospective secondary test for the fresh pair. RULE_R5.txt, its first addendum, GROW_FRESH_32.md and the archived A4/A6 registration stand as written. A4/A6 remain on hold. No outcome of this test can replace their registered result, erase a failed gate at another size or by itself establish de Sitter space.

## Information available at commitment

Both 16k parents have finished. Their widths disagreed, both missed the thin-interval criterion, and neither yielded a valid full-window alternation score. The larger flat-start runs were still unsettled at the latest review. The 32k growth histories, partial settling diagnostics and earlier r=3 and r=5 work including the November Rule 27 pilot estimates were available. This rule is set after growth began and before any 32k measurement profiles exist. It concerns only data yet to be measured. No 32k gravity estimate from either descendant was used.

## Population and data window

Use both branches of C:/cdt_phase_test/ordinary5_Grown32k01 in their recorded order, fresh16171 and fresh16399. Keep every branch in the report. Their starting geometries were generated separately. Each is a continuation of its own 16k parent. Never pool parents with descendants as independent observations.

The unchanged settings are r = 5, alpha = 19, kappa0 = 3.4215623928143537, Delta = 0.5849849021308499, kappa4 = 1.018461446276255 fixed throughout, epsilon = 0.001, N41 target 32,000, period K = 40, 56,320 proposals per fixed-size reference sweep. Ordinary sampler, no capacity gate, no helper bias or exchange. The original H comparison used 80 layers, archived starts and volume feedback. No tuning, reweighting, subsequent selection of windows, seed swaps, automatic extensions or replacement estimator.

Exclude all 16,000 growth sweeps and all 20,000 settling sweeps. Await the two audited endpoints and complete 200,000-sweep measurement history. Use measured sweeps 100,200 through 200,000 inclusive, step 200, exactly 500 chronological observations per branch. The halves end at 150,000 and 200,000. This is the already specified GROW_FRESH_32.md cadence. The historical calculation used more frequent profiles. Do not interpolate, pick exact-volume frames or realign the sampling interval. Verify the design, both IDs, terminal audits, uninterrupted four-sweep records, fixed couplings and counts. Missing or corrupted input withholds the pair verdict until the identical records can be verified. No partial-window score.

## Locked historical calculation

Follow Full paper J.11 and J.14, the primary local estimator in match/match_analysis.py, match/verdict.py and the Q2 calculation in match/alpha7_vm_verdict.py under C:/cdt_phase_test. See the lock for the registered code hashes. Apply the historical functions separately to each chronological input. Use sw = measured sweep, prof = slot V, n41 = N41, n32 = N32. Both engines use volume_profile. Check sum(V) = N41 and N4 = N41 + N32. Use P = V/2 for the spatial volume. Neither layer vertex counts nor a width at half height enter the gravity computation.

Use the historical defaults on this already sampled window, skip zero, thin one. First center with half-window 12, then use the historical rough fit and rounded half-length rule, clipped at 18 for K = 40. Fit the centered mean to A cos^3((i-i0)/w) on its support and 5 outside. Use the continuous fitted blob normalization N41_blob = 8 A w / 3, s0t = w / N41_blob^(1/4). Use the local adjacent-slice variance stiffness k1, interior edge fraction 0.6. Keep the original centering correction using 20,000 Gaussian surrogate samples, seed 12345, epsilon 0.001, and the original half-correction systematic in quadrature. The historical auxiliary alpha argument stays at its default 1 for the auxiliary columns only. It does not enter the primary dimensionless ratio. The physical r = 5 geometry is unchanged.

Use the corrected s0t and k1 for gravity. Use the full precision coefficient below. Never use the inverse-covariance estimate, a fitted conversion, the earlier snapshot action, or an inferred event count in its place.

    C = (16 ln(2) / sqrt(3)) / (186624 pi)^(1/3) = 0.0765030989268947...
    R = G_vol/G0 = C s0t^(4/3) / k1
    sigma_lnR = hypot((4/3) sigma_s0t/s0t, sigma_k1/k1)

R compares homogeneous volume stiffness with the bare boundary normalization under the paper's conversion. It is not a measurement of a point-source force or a graviton spectrum.

## Eligibility and decision

1. The full relative profile fit RMS must be at most 0.05. The uncorrected fitted w must be between 2.5 and K/8 inclusive, hence 2.5 to 5.0 here. Retain this restrictive upper bound even if finite time extent excludes all results. The value 5 is a cosine fit parameter. For an ideal zero-background cosine cubed its full half-height width is about 6.54 layers. Do not apply this conversion to select an observed profile.
2. Use ten contiguous delete-one blocks for full-window errors, each spanning 10,000 sweeps. Recenter each 250-frame half separately at the same fitted search half-window. Use five blocks per half. On uncorrected s0t, local k1 and xi = mean(N32/N41), require every absolute difference of half estimates divided by the quadrature sum of half errors to be at most 3. Zero denominators, nonfinite estimates, nonpositive stiffness, or a failed fit cannot qualify. Retain all rejection reasons. No fallback to an uncorrected ratio.
3. Report a numerical ratio for each computable branch with its eligibility clearly shown. Only eligible stationary profiles enter the equal-weight geometric mean. With m eligible runs, use the mean of log R. The pooled log error is the larger of sqrt(sum(sigma_lnR^2))/m and the sample standard deviation of log R divided by sqrt(m). For one run use its own error and label it single-branch evidence. With none report NOT EVALUATED.
4. Apply the original central interval exactly, without rounding. AGREE when 0.80 <= geometric mean <= 1.25. DISAGREE when abs(mean log R) minus twice the pooled log error exceeds ln(1.25). Otherwise report UNDETERMINED. A single eligible run cannot show agreement between independent starts. Present the raw result and any limitations together. Never count technical ineligibility as evidence that gravity has the wrong strength.

## Separate checks and reporting

Preserve the fresh-growth protocol's shape, stuttering, clearance, volume and drift checks. Report the 5k and 20k diagnostics, the original 5% thin-layer test and its 1% and 10% sensitivities, and both branches' width, peak shares, stationarity and revised L including veto or unavailable. Each web needs eight consecutive thin layers in at least 95% of scored frames. Flag the scaling comparison as inconclusive if either web misses that threshold or either size is unsettled. Report any withheld or failed checks next to the gravity estimate. Keep them separate from J.14 eligibility. Neither a favorable ratio nor a sensitivity check overrides those flags.

As a memory diagnostic report four contiguous 25,000-sweep batch estimates of the uncorrected local ratio, in order, using the full-window search half-window and recentering each batch. These batches cannot substitute for the primary result or change eligibility. Persistent correlations can make nominal uncertainties optimistic. Record raw inputs, analysis hashes, exclusions, per-web measurements and the pooled decision. Any further analysis choices or protocol changes must be separately dated and labelled.
