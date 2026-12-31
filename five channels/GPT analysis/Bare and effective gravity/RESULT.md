# Does the sum preserve Newton's coefficient?

29 December 2026. Paper audit, exact finite example and external estimate. The earlier 32k result was already known. This is an independent-input calculation with a documented selection rule, not a blind prediction. The November documents predate the December tests.

**Conclusion.** The angular tensor fixes one bare coefficient. The desired infrared theory requires one common physical coefficient in suitable long-distance measurements. Their equality across scales is an extra matching condition. In particular, even if the physical matching succeeds, a finite homogeneous volume estimate can differ. The paper gives an exact sum that could predict the difference in a specified regulator. It gives no evaluated, parameter-free factor taking the bare number to the infrared number.

## 1. What the matching statement covers

In units with c = ℏ = 1, keep these quantities separate.

| Symbol | What fixes it |
|---|---|
| G₀ | One channel of area A_ch and the angular rule. The same number fixes cut entropy and the curvature action for each allowed history. |
| G* | The length calibration L*². The C.5 branch imposes an Einstein/horizon normalization. C.8 makes a separate conditional prediction for G₀/G*. |
| G_vol | The coefficient inferred from the width and fluctuations of a finite volume profile using J.11 and J.14. |
| G_R | The common renormalized coefficient sought for bulk geometry, boundary response and matter on the same physical state, with scales and observables matched. |

**Paper anchors.** [Full source](../../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex), lines 174–184, 2577–2587, 5105–5117, 8750–8800, 13649–13703, 13717–13852, 13915–13959, 14080–14084, 19991–20023, 20217–20266, 20291 and 20317. The clearest direct statement is [Microstructure CDT, chapter 2](../../../../01%20Current%20Papers/Microstructure%20CDT/chapters/02_bonds_scale.tex#L214), with the acceptance condition in [chapter 7](../../../../01%20Current%20Papers/Microstructure%20CDT/chapters/07_comparison.tex#L91).

**Fixed geometry.** Q.11 sets b = ln 2/(2π). The bulk term in log W is b Σ N_h δ_h. Using A_h = A_ch N_h and ∫R = 2 Σ A_h δ_h gives 1/(16πG₀) = b/(2 A_ch). Independently, one bit of cut entropy gives S/A = ln 2/A_ch = 1/(4G₀). This equality is exact under the assigned angular rule. An external turn inserted on a fixed cut of fixed channel count, with the same multiplicative factor on every history and unchanged domain, also factors out of the sum exactly. That special source measures the inserted coefficient.

**Coarse geometry.** A deformation of the volume profile changes which fine histories contribute. It is not a common multiplicative factor. Conversely, if the long-wave effective action contains a single leading Einstein term, its consistently derived bulk term and corresponding boundary response have one coefficient G_R. Symmetries that fix the form of the term allow its coefficient to change. Even an exact equality of those two effective coefficients would not imply G_R = G₀.

**What remains a real test.** Q.12 requires the common response and its physical calibration. On the C.8 reading G₀/G* ≈ 0.9975, so if G_R = G* holds and the volume estimator approaches G_R, the limiting target G_vol/G₀ is approximately 1/0.9975 = 1.0025. On the matched G₀ = G* branch it is 1. These are conditional long-distance tests. Renaming a persistent offset as renormalization would not by itself recover that calibration. Changing m₄ alone rescales numerator and denominator of the bare dictionary together.

## 2. Where a correction would come from in this exact sampler

Let n denote the vector of spatial tetrahedron counts, P = N₄₁ = 2 Σ n_t, Q = N₃₂, v = N₀. Use the engine convention u = κ₄(paper) + Δ. It multiplies P + Q. Let Ω(n,v,Q) count allowed histories with this profile and inventory, weighted by 1/|Aut| in the chosen ensemble, including its boundary conditions. It is independent of the couplings for a fixed domain. The single-history and quotient rules of Q.11b and the count action of J.12 give

    exp[−F(n)] = exp[−(u+Δ)P − ε(P−P₀)²]
                 × Σ_{v,Q} Ω(n,v,Q) exp[(2 r ln 2)v − u Q].

At fixed P the first factor drops out of relative profile weights. The Q dependence of the fugacity remains. This is why a rule fixing the angular coefficient does not directly fix the cost of a profile gradient. In particular, at fixed v, P and Q, every allowed profile has exactly the same per-history action. The relative probability of two profiles at that inventory is precisely their ratio of counts. The factor comes from summation, with no extra charge attached to any history.

For any allowed zero-sum profile displacement d with both neighbors accessible, the exact second difference is

    F(n+d)+F(n−d)−2F(n) = −ln[Z(n+d) Z(n−d)/Z(n)²],

where Z is the constrained sum above. Dependence on d, including its wavelength, is a prediction of the count function. In the smooth local description, with fixed measure absorbed into S(n,h) and a common differentiable space of hidden variables h,

    ∂ᵢ∂ⱼ F = ⟨∂ᵢ∂ⱼ S⟩ − Cov(∂ᵢ S, ∂ⱼ S).

This follows by differentiating −ln Σ exp(−S) twice. The covariance term softens a given direction relative to the mean second derivative. The mean second derivative need not be the bare coefficient. If the admissible domain changes, use the finite difference directly. Neither a universal sign relative to G₀ nor a numerical multiplier follows. The constrained profile free energy also differs in general from the Legendre effective action, whose Hessian is the inverse connected covariance on the nonsingular subspace.

The paper's Schur complement supplies a useful counterexample to protection by symmetry alone. For a single normalized tensor polarization with bare stiffness Z and coupling ikB to a gapped variable with positive kernel M, eliminating that variable gives k²(Z−|B|²/M). Any 0 ≤ |B|²/M < Z preserves a positive kinetic coefficient and the massless pole, with different residues. This is a logical example only. The capacity gate was off and the factorized vacuum specifically excludes using this unknown mixing as an explanation of the run. No value of B was extracted from the data. The scalar-return factor in section 8 and Q.11a's signed count dynamics likewise give no conversion for this Euclidean host.

## 3. An exact finite test with no run inputs

[Reconstruction](marked.py) and [integer results](marked_result.json). I rebuilt the four marked slab families from the existing [enumerator](../../../CDT%20angular%20normalization%202026-12-12/slab_classes.py). Their ends are a five-tetrahedron sphere (0) and its eight-tetrahedron refinement (1). I checked matching facets and vertex sets on 7,968 slabs. Within the Q = 12 subset the multiplicities for 00, 01, 10, 11 are 1800, 1872, 1872 and 1944.

Compare periodic marked four-layer sequences 0101 and 0011. In either case the total counts are v = 22, P = 52, Q = 48 and the same number of slices of each shape occurs. All individual weights are identical at every r for which the shapes are admitted. With fixed identical markings, multiplying slab counts gives

    Z(0101) / Z(0011) = 1872² / (1800 × 1944) = 676/675.

The alternating sequence gains about 0.148% from multiplicity alone. I checked a glued representative of each for double incidence of every tetrahedral facet and the expected counts. This restricted example demonstrates how a dependence on temporal arrangement enters. It is neither the full unmarked ensemble nor a Newton-coefficient estimate. It does not prove which phase dominates.

## 4. Was there an independent expectation?

Yes. The following records predate the December pair.

| Date and state of knowledge | Expectation or measurement |
|---|---|
| [November 19, Rule 26 addendum](../../../Einstein%20weight%20as%20a%20count%202026-11-18/RULE_26_ADDENDUM_NEWTON_RATIO.txt) | Before pilot statistics, with counters and an early profile seen, a rough prediction of 1.5, range 1.2–2.0. The reason given was falling stiffness toward the A phase. |
| [November 19, pilot analysis](../../../Einstein%20weight%20as%20a%20count%202026-11-18/FALLBACK_HOST_R5_2026-11-19.txt) | Short windows gave 1.513 at 16k and 1.966 at 32k. Starts had other couplings in their history. |
| [November 19, Rule 27](../../../Einstein%20weight%20as%20a%20count%202026-11-18/RULE_27_R5_CONFIRMATION_RUNS.txt) | After those pilots the expected range was 1.5–2.2 for a proposed confirmation run. This was a forecast informed by simulations. |

These are historical estimates, not uncertainty intervals. The second Rule 27 copy under C:/cdt_phase_test/alpha7_vm/fallback_r5_2026-11-19 has the same SHA-256 digest. The December run has different starts, period and volume treatment. It cannot be substituted for the specified Rule 27 run.

## 5. A calculation with no project simulation inputs

[Input plan](PLAN.md) · [code](external.py) · [numbers](external.json). External data were chosen by proximity in coupling space and explicit conventions. No measured width, stiffness, calibration to a past run or fitted multiplier from this project enters the external calculation. The analyst already knew the 32k result. These are empirical proxies.

Ambjørn, Görlich, Jurkiewicz and Loll, [The nonperturbative quantum de Sitter universe](https://arxiv.org/pdf/0807.4481), equations 13 and 19, figures 2 and 12, report volume profiles and kinetic coefficients at Δ = 0.6. The target is κ₀ = 3.42156239, Δ = 0.58498490. The program uses the vector plot coordinates. The two plotted profiles integrate to about 160,000 in displayed units, twice the tetrahedron count. Fitting a free amplitude keeps the width independent of this factor. Using the stated N₄₁ = 160,000, the fitted widths divided by N₄₁^(1/4) are 0.72184 at κ₀ = 2.2 and 0.60696 at 3.6. The bracketing stiffness measurements are about 0.02948 at 2.7 and 0.01381 at 3.6.

Interpolating each separately gives s ≈ 0.622 and k₁ ≈ 0.0169. With J.11, R = 0.0765031 s^(4/3)/k₁ ≈ **2.40**. Subtracting the plotted profile floor gives 2.38. This is the direction and rough size of the departure, not a precise prediction. The external volume, estimator, Δ and normalization of the fitted volume differ from the current run. There is no justified statistical precision for the interpolation.

A secondary check uses [Ambjørn et al., 2016](https://arxiv.org/pdf/1603.02076), equations 3, 4, 9, method (a) and table 1. Their layer count is twice the tetrahedral count, so in the slowly varying limit k₁ = 1/Γ. Their two spacing estimates interpolate to 1.401, determining Γ s² ≈ 24.52. Combining this with the first study's width gives a hybrid R ≈ 2.58. It shares the width input, so it is not an independent replication. No external number was rescaled to the observed 1.66. Both proxies overshoot it.

## 6. What would settle it

The historical estimate anticipated a mismatch. The strongest paper-only result is the formula for the required count response. A first-principles number requires evaluating that response or an equivalent effective-action calculation. One route is to fix several zero-sum volume modes, measure their constrained free-energy differences using the same domain and boundary normalization, fit the wavelength dependence including potential and higher-derivative terms, and predict fluctuations on independent unconditioned histories. Such a test still probes the volume sector.

To test physical gravity independently, J.13 proposes proper-length sources. With calibrated fluctuating lengths L₁ and L₂ at held physical separation d, the mixed mass derivative of the log normalized joint amplitude equals Cov(L₁,L₂). In a stationary Einstein regime G_R should be approached by d Cov(L₁,L₂)/T at long duration. The preparation, scale window, clock, matter coupling and equilibration have to be demonstrated. The existing volume profiles cannot supply them. A common large-scale coefficient that fails the independent G* calibration would still challenge the chosen realization. A mismatch between properly matched long-distance observables would pose the stronger problem of universality.
