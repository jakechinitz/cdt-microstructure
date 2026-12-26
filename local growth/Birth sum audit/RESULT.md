# What the gentle-birth test establishes

26 December 2026. Checked against the 11:30 local log, Stretch test, Birth waves, and the current full manuscript. [Independent arithmetic](audit.py) and [per-gap measurements](values.json). The original simulation, logs and manuscripts are unchanged.

## The useful result

The measured interaction between two weak stretches on the regular web approaches the expected homogeneous growth coefficient. The archived ratios at strength 0.02 are 0.996 at widths 3 and 4. The change of connectivity in a whole birth still needs an explanation. An ordinary spatial average of weak stretches can pass even when local propagation is wrong.

Here is a reason to expect that agreement. Write u and v for two perturbations of the link data on the same regular chart. If the action is twice differentiable there, the cross term after subtracting the two single perturbations and adding back the background is

    ε² uᵀ K T_x v + O(ε³),

where K is the Hessian at the uniform background and T_x shifts the second start. Averaging over every relative position gives exactly uᵀ K P v at quadratic order, with P the spatial average. Translation invariance implies KP = PK, so this equals (Pu)ᵀ K (Pv). Family components survive the average. The symmetric four-family source has equal spatial means in each family. No averaging of histories before computing their actions was required.

There is a second simplification in the smooth target. Write the linear size as L₀ + εu(t) + εv(t−D). The mixed part of 3∫L L'² dt is 6ε²L₀∫u'(t)v'(t−D)dt. Integrate over both signs of the delay D to get 6ε²L₀ Δu Δv. This follows by exchanging the integrals for integrable derivatives. A discrete convolution gives the same identity for fully sampled delays and normalized differences. The target at this order is insensitive to the shape of the fronts. The comparison still checks normalization and the homogeneous response. Its success alone says little about the rim or finite births. Applying it to a geometry-changing move needs a common description of the retained variables.

## What Many-Pasts says

Full paper §3.3, around lines 397–414, combines unresolved alternatives at amplitude level. §22, around 2270–2295, conditions the decoherent joint measure on the final record. Q.11b, around 20230–20271, gives a complete weight to each permitted coarse history in the selected Euclidean host, then sums with its symmetry and volume conventions. A continuum real-time continuation and a native web measure still need their own arguments. I found no prescription here to average link lengths across different histories and apply the action once. That replacement needs a controlled approximation or an extra postulate. The quadratic identity above explains why it can appear to work for part of this test.

## Does summing phases rescue the archived whole births?

For each gap I preserved Claude's orbit multiplicities, verified their multiset against the residue classes, and used only gaps with all n³ original sites represented. For the saved excess action X, my diagnostics are the mean, the phase of the normalized sum −arg⟨exp(−ikX)⟩/k, and log⟨exp(kX)⟩/k. I used the same double weight for nonzero delays and divided by three for the tick. These are three summaries of the existing table. They do not fix the measure. I used the working k = 0.0459.

| Width | Included gaps | Smooth target | Mean X | Phase estimate | Euclidean log mean |
|---|---|---:|---:|---:|---:|
| 3 | 0–7 | 73.90 | 11.46 | 12.13 | 14.87 |
| 4 | 0–4 | 92.37 | 8.86 | 10.08 | 16.01 |

At width 4 gap 5 had four out of 64 sites, and summing it as complete accounts for the difference from 9.4 in the original log. The phase estimates reach 16.4% and 10.9% of the respective full targets over the listed windows. The largest per-gap phase spread at the working coupling is 2.08 radians, below π. The alternative k = 0.0768 also leaves a large gap on the principal branch. Neither test includes births on newly made sites, independent volume phases, other fillings, record distinguishability or sums over duration. The stored data are rounded. These are conditional diagnostics, not predictions for the full quantum sum.

The continuum wait in Birth waves uses an imposed smooth kinetic term c/τ plus Mτ. Extremizing already gives τ = √(c/M), the Einstein wait for the chosen c and M. A complex logarithmic derivative of a summed amplitude is a useful saddle check. A sharply peaked distribution of physical waiting times requires a record observable and a separate calculation.

## Next discriminating comparison

Retain each history separately. At a fixed nonzero spatial wave number, weight the relative landing positions by a cosine before summing, then compare the weak response with the same mode of a linearized benchmark. The spatial average above discards precisely that information. For whole births, first make the second event eligible on newly created sites and compare with the old-site subset at matched physical delay. A missing class of histories cannot be recovered by reweighting the available ones.
