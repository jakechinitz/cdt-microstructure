# Amendment to the proposed stiffness reading

31 December 2026. [Original draft](DRAFT.md) and earlier results preserved. No torus stiffness data examined. This amendment concerns a future measurement only. The 16k screen scores densities alone.

## Primary quantity

For the proper spacing \(x=c\tau/a\) and \(n=2N_3\), let \(C_3=\sqrt2/12\) so that \(V=C_3 a^3 n/2\). In geometric units, integration of \(V\,{\rm tr}[(h^{-1}h')^2]/(64\pi G_H)\) over one interval yields \(\bar n c_H d^2\) at leading order, with d defined in [the original calculation](DERIVATION.md). Thus

\[
\frac{G_H}{G_0}=\frac{C_3(a^2/G_0)}{128\pi\,x\,c_H}
=\frac{0.001876543887037259}{x\,c_H}.
\]

This uses J.12's \(a^2/G_0=16\ln 2/\sqrt3\). No factor of five belongs here. The fit multiplies the sum of all five squared changes. A fit using N₃ in place of n doubles the expected coefficient.

This reading avoids the effective volume kinetic sign. It still assumes the harmonic shape is physically normalized and the spherical calibration transfers to the torus. Require a positive resolved stiffness, a validated marker response, stability, adequate independent histories, the five-direction checks and control of the mixed terms as in the draft. Report the clock-free product \(xG_H/G_0=0.001876543887037259/c_H\) even if the clock prevents a verdict. Secondary only, report \(R=(8/3)c_H/c_V\) and the assumption that could make it one.

## Which spacing?

The numerical proposal is correct at \(x=0.365\), yielding \(c_H=0.005141216\) for equality. However, the first 32k web's 0.365027 is the auxiliary four-volume conversion at the **analysis default α=1** in C:/cdt_phase_test/match/match_analysis.py. It is neither the three-channel regulator α=7 nor the spatial-volume conversion used by the locked Q2 gravity reading. Changing that auxiliary argument to 7 would define another convention. J.12 distinguishes volume and physical clocks.

Use the spatial-volume conversion implicit in J.11/J.14 and the registered 32k estimator. For the fitted cosine parameter \(w=\widetilde s_0 N_{41,\mathrm{blob}}^{1/4}\), the peak is \(N_{3,\max}=3N_{41,\mathrm{blob}}/(8w)\). Matching \(C_3a^3 N_{3,\max}=2\pi^2(wxa)^3\) gives

\[
x_3=\left(\frac{3C_3}{16\pi^2}\right)^{1/3}\widetilde s_0^{-4/3},
\qquad \sigma_{\log x_3}=\frac43\sigma_s/s .
\]

As an internal check, \(C_3(a^2/G_0)/(24\pi k_1 x_3)\) reproduces the two locked volume ratios. No fitted k₁ enters the shape target. The correspondence assumes a round spherical profile and the same spatial scale. It does not measure a clock directly on a torus.

| Eligible 32k gravity fit | Spatial clock | Equality target for c_H | Earlier α=1 auxiliary clock |
|---|---:|---:|---:|
| 312558 | 0.27071 ± 0.00330 | 0.006932 ± 0.000084 | 0.36503 |
| 332639 | 0.20155 ± 0.00392 | 0.009311 ± 0.000181 | 0.29257 |

Both fits are eligible under the volume protocol. Only the first passed every separate mark. The individual errors are local propagated fit errors and do not cover the disagreement between starts. Never select one clock based on how it scores the torus. Do not substitute new 64k results after seeing a shape fit.

## Decision and uncertainty

Report both calibrations. For a descriptive pooled estimate use equal weights in log space and the larger of propagated mean error and the between-lineage standard error, following the historical pooling convention. This gives \(x_3=0.23358\), \(c_{H,0}=0.008034\), log uncertainty 0.1475. For independent torus and clock fits combine uncertainties on log scale in quadrature, including any quantified shape calibration error. State residual transfer assumptions. A Gaussian 95% illustration for the equality target is 0.00602–0.01073. Two lineages cannot validate its coverage.

Retain the draft's strict 95% interval within 0.80–1.25 for a positive equivalence claim. The present pooled clock **cannot meet that precision by itself**, since \(1.96(0.1475)>\log(1.25)\). No precision on the torus alone can repair it. A result may still rule out a large discrepancy or reveal one. Quote the conditional central-value overlap, 0.007448–0.008665, as a diagnostic only. A definitive comparison needs independent clock calibration or stronger evidence for a common transferable clock. The density screen requires none of this.

[Calculation](clock.py) · [Hashes and numbers](clock.json) · [Full paper](<../../../01 Current Papers/Full/Entropic Scalar EFT.tex>) · [32k rule](<../Three channels grown 32k/RULE_R3_GROWN32.md>)
