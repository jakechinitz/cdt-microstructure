# Do microscopic labels suppress stuttering?

31 December 2026 • r = 3 • 280 archived geometries • exploratory

**There is no consistent suppression in these data.** The same proposed label factor generally rewards H3 and penalizes H4. Both were classified as stuttering. The two 32k histories show a small difference compared with their fluctuations. Keep the current vacuum calculation unchanged.

[Derivation from the paper](ONTOLOGY.md) · [Computation and validation](METHOD.md) · [Initial scope](DESIGN.md)

## Which rule applies?

The sharp primitive matching rule selects one collective seven-state channel. The paper's second commitment gives a vacuum history one weight, the angular bond trace already included in the runs. Under Q.11b the extra multiplier is **one on every geometry**. Counting shared marks as additional Gibbs states is an alternative model. A complete reset alone cannot choose between these laws. The same conditional mark probabilities can accompany either law.

C.8's sharing premise still needs an explicit map from the joint channel to the counted record. An exact five-cell calculation shows that even the hard shared-mark Gibbs model changes the local probabilities relative to Q.11. Introducing it as a vacuum multiplier would require a new physical justification.

## Counterfactual comparison with the Section 24 model

All entries below are **estimated differences in mean natural log label weight**, first named history minus reference. Positive favors the first history. They refer to the change in the geometric odds, not the original geometric odds, an equilibrium phase probability or a measured shift in gravity.

| History compared with reference | Individual pairs at identical N41 | Mean difference ± descriptive pair SD | Equal aggregate N41 | Equal aggregate N41 and N32 | Same two counts, strict labels | Same two counts, exclusion alone |
|---|---:|---:|---:|---:|---:|---:|
| 32k web 2 vs 1 | 51 | +0.12 ± 1.11 | +0.09 | +0.07 | +0.07 | +0.07 |
| H3 vs H1 | 9 | +1.72 ± 5.09 | +0.85 | +1.04 | +1.17 | +1.19 |
| H3 vs H2 | 7 | +1.60 ± 4.57 | +0.80 | +1.14 | +1.39 | +1.39 |
| H4 vs H1 | 9 | −0.55 ± 2.98 | −0.81 | −1.09 | −1.47 | −1.44 |
| H4 vs H2 | 7 | −2.21 ± 2.58 | −0.19 | −0.37 | −0.59 | −0.57 |
| H2 vs H1, lower-alternation control | 7 | −0.72 ± 2.05 | −0.02 | −0.58 | −0.75 | −0.74 |
| 16k web 2 vs 1, control | 8 | −0.16 ± 0.85 | −0.002 | +0.06 | +0.07 | +0.07 |

The N41-only pair column is the most direct comparison. At both individual N41 values shared by all four H histories, 259,988 and 260,012, the H3 corrections relative to the mean of H1 and H2 were +1.00 and +1.43. For H4 they were −3.56 and −3.00. Only one or two frames exist in each cell of this comparison.

**Interpretation.** H3 is the direct counterexample to a consistent penalty in this sample. H4 may be unusual for reasons associated with its inherited structure. The strict and exclusion-only columns show how little the closure tilt adds here beyond requiring four distinct marks. The H controls and the pair spreads show that individual odds can shift appreciably without a clear association with alternation. The H histories share ancestry, the 32k windows were already inspected, and all the frames are correlated. Even H3 vs H1 changes sign in the first half of the N41-balanced check. No equilibrium inference is warranted.

## Controls and limits

* Equal aggregate counts mean equal sums across equal numbers of frames. Matching N41 and N32 also matches total four-volume for the chosen simplex shapes. In this exploratory extension, enumerate subsets at decreasing sizes until a common count vector exists, average within each common vector, then average across those vectors equally. Use at most three frames per subset for the 80-frame series. For the two-count table the subset sizes in row order are 3, 13, 17, 16, 16, 14, 17. Numbers of distinct matched totals are 26,728, 28, 3, 5, 1, 29, 11. Subsets reuse observations extensively. The next smaller size gives the same signs in the H comparisons.
* Further matching N0 as well leaves few choices. H3 vs H1 and H2 stays positive, H4 vs H1 stays negative, and H4 vs H2 has no equal triple. In the 32k pair the result changes from +0.275 over matched triples of frames to −0.274 over pairs with only five matched totals. Individual volume pin terms need not cancel in aggregate. Only the additional label multiplier is compared.
* At 32k, 394 matched hump layers with the same spatial volume give a mean difference of −0.011 in web 2 vs web 1, with SD 0.331. The 60 pairs also matched on spatial vertex count give −0.013 with SD 0.261. A layer effect and a whole-geometry effect can differ since the number and distribution of layers matter.
* Claude's short-ring intuition is useful. A cycle proxy and the larger calculation correlate at 0.975–0.993 across the eight histories. My volume-adjusted first-order response of mean log busiest point was −0.031 and −0.018 at 16k, −0.006 and +0.003 at 32k. Different windows and a different loop sum preclude a literal replication of 5–7%. These slopes are not measured shrinkage in a new simulation.
* Results use a connected expansion through eight distinct dual edges, including overlapping rings. Direct contractions check small closed layers and patches. For the four H comparisons, changing the two-count estimator from order seven to eight changes the soft log differences by at most 0.012. The tail on large layers is unbounded by these checks. No full-size exact partition function or reliable full-phase reweighting is claimed.

## Is the subtraction fitted?

The archived per-cell estimate of minus log partition function using the uniform seven-mark base is about **2.486** for the finite penalty and **2.568** with strict exclusion. These are estimates on the saved geometries. The soft result rounds to October's 2.49 with no fit to smoothness, gravity or expansion. A thermodynamic limit and the choice of reference still require premises. Using a different absolute count without the corresponding change of reference can indeed shift the action by order one in the asymmetry coefficient. That ambiguity cancels exactly in the N41 matches. The current Q.11b vacuum does not invoke this fitted label subtraction.

## Data

[Pairwise counts and estimates](comparison.json) · [Both simplex counts](fourvolume.json) · [All three counts](allcounts.json). Run controls.py for common four-way matches and first-order responses, scale.py for bulk estimates, and audit.py for validation. The extra count matches are in fourvolume.py and allcounts.py. No sampler changes or new geometry simulations were made.
