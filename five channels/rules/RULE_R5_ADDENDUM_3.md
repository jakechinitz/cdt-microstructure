# R5 addendum 3 | Width sensitivity for the fresh 32k gravity pair

29 December 2026, Eastern time. This supplementary analysis was specified after seeing early widths and before the scored window. Keep RULE_R5_ADDENDUM_2_GROWN32_GRAVITY.md and its scorer intact. Always report the Addendum 2 outcome first, including NOT EVALUATED. Print this sensitivity result alongside it for every outcome. No substitution for the previous verdict or the archived registration.

## Exactly one change

For this column only, replace the upper bound on uncorrected fitted w in eligibility item 1. Use the full precision inclusive interval

    2.5 <= w <= (K - 8) / pi = 32 / pi = 10.185916357881302...   for K = 40.

For the continuous truncated profile A cos^3((i-i0)/w), the support extends pi w / 2 on each side of its center. Reserving eight layers outside that support gives pi w + 8 <= 40. This is a geometric choice motivated by the existing clearance test. It is a new assumption. A fit to a centered mean and an observed run of eight thin discrete layers in individual noisy configurations are distinct tests. Neither guarantees the other. Passing this width check alone does not establish negligible finite-period bias or a valid gravity inference.

For comparison, an ideal profile with a full width at half height of 9.8 would have w = 9.8 / (2 acos(2^(-1/3))) = 7.493... . The observed half-height widths of vertex counts are a different observable from the fit of V/2. No target width or half-height measurement enters either score.

## Disclosure at commitment

The first 30,000 measurement sweeps were already available. Claude reported exploratory fits 6.60 and 9.90 using circular centering and a coarse search, and recent vertex widths near 9.0 and 11.4. We knew that web 2 would sit just inside this proposed bound. Our independent width-only check used all 150 frames at multiples of 200 through 30,000 and the historical two-pass centering and fit_profile on V/2. It gave 6.58473 and 9.96955. Both would miss the old width bound and pass this one on that early interval. Their later widths can change. The early profiles, shape trends and prior work described in Addendum 2 were known. No gravity number for either live 32k descendant was computed by this review or reported by Claude before this amendment. Synthetic software tests and gravity estimates from other runs are separate.

The lock records local and UTC time from this PC, the last verified measurement checkpoint, file hashes, and the end of the excluded interval. This change is informed by early data. Later samples share history with them. Treat it as a sensitivity analysis even if both branches pass.

## Unchanged analysis and reporting

Use score_grown32_addendum3.py --score after both histories complete. It runs the locked Addendum 2 analysis once and reuses each fit, uncertainty, four diagnostic batches, and exclusion list for the alternative column. Change only the width reason, then apply the identical pooling and decision functions to the eligible branches of each column. Retain failed fits and every technical or stationarity exclusion. No added or removed observations, recomputation with different fit settings, or parameter selection.

All other provisions of Addendum 2 apply. Use the two original fresh lineages in order, the same 500 profiles per lineage from measured sweeps 100,200 through 200,000 by 200, RMS <= 0.05, the same half-window comparisons, correction, stiffness, error model, geometric mean and [0.80, 1.25] central agreement interval. Always show the number and identity of eligible lineages, individual ratios where computable, widths, every exclusion, and both decisions including any single-branch limitation. Keep the original thin-layer, stuttering, volume, drift and shape diagnostics separate and visible, including scaling limitations from 16k. No change to the sampler, simulation duration, physical couplings or existing files. This analysis alone cannot establish de Sitter space.
