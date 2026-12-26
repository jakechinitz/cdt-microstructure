# Can the renewal rule fix the phase of staying put?

26 December 2026 · [Decision plan](PLAN.md) · [Previous link derivation](../Vertex%20inversion/RESULT.md) · [Microscopic calculation](returns.py) · [Checks](RUN.md)

**The same coherent exchange strength allows two different return energies.** I get the move-dependent energy if every virtual opening connects two legal geometries symmetrically and there are no other excursions. I get a fixed price per unit if the unused opportunities can also open and return with matching strength. The second choice gives much stronger smoothing. Neither condition follows from normalization or reversibility.

![Two-line controls](comparison.png)

## 1. What can be derived

In the earlier reduced model every legal addition carries a real strength h per net new relationship per aligned insertion history. Removal uses the same matrix element. Write A for this positive weighted adjacency, D for its row sums, V for total units and B for base units. The two proposed real-time Hamiltonians in the negative volume kinetic convention are

    H_fixed = −A + qV
    H_move  = −A − D + εV − gB
    q = −2g + ε .

Here g fixes the leading smooth kinetic coefficient, not Newton's constant. For c base links and z neighbours, g=h(c+z/2). The earlier link count gives D=2gV−gB−hR with R the sum of max(1,|height difference|) over neighbouring pairs. Thus H_move−H_fixed=hR. A parity change (−1)^V reverses the sign of A, exposing the negative graph Laplacian in H_move. The difference hR acts like a shape potential. It shifts phases even with every off-diagonal entry held fixed.

Q.11a in the full source, lines 20029–20055, explains exactly why a selected count wavefunction can require a diagonal correction. Lines 20089–20113 use a divergence construction with a metric measure, a scalar ordering term and a curvature potential. For the kinetic part alone and a selected zero mode f, (A−D_f)f=0 fixes D_f(x)=Σ_y A_xy f(y)/f(x). Constant f gives D. In a half-density basis the corresponding f can instead be √μ. N.11, lines 15782–15840, fixes μ after choosing six area coordinates and an ADM convention. There is no supplied identification of that measure with uniform stack heights. Q.11a gives a reason to take the move-dependent prescription seriously, subject to that missing identification.

Q.11, lines 19811–19862, fixes the coherent bond. On the one-copy sector its Hamiltonian is I−X. The vacuum Ω has XΩ=Ω and energy zero. In particular the full equilibrium bond Hamiltonian cannot by itself generate a variable vacuum energy per present bond. The operator X alone also has zero matrix element from Ω to the orthogonal one-copy excitation. Either a direct geometric interaction or an extra coupling is needed for an excursion. The frame construction at lines 20066–20087 can carry either unitary. The history rule fixes how specified alternatives combine. It cannot supply an extra intermediate state merely because the drawing contains an unused port.

## 2. An independent microscopic construction

I replaced the proposed diagonal with a Hamiltonian on a larger space. Every bare geometry has zero diagonal in this test. A common volume term is omitted when comparing states of equal V. A temporary excited bond has energy Δ>0. For example the half-occupation difference Z=n_L−n_R sends Ω to the orthogonal antisymmetric one-copy state. This coupling, the association between excited bonds and insertion histories, and their lifetime are additional hypotheses. A sign convention for the two endpoints sets the common relative phase. A change of endpoint sign on all growth edges can also be absorbed by volume parity.

For each possible shared intermediate r put a 1 in the two rows of its endpoint geometries in a matrix M. A return-only state instead has just one endpoint. During an excursion amplitudes can occupy these orthogonal states. After return to the common vacuum no label of r is exported. The microscopic Hamiltonian is

    H_micro = [       0           √(hΔ) M  ]
              [  √(hΔ) M†           Δ I    ] .

At energies small compared with Δ the effective Hamiltonian is −h M M† to leading order. Each shared intermediate produces both a transition and two diagonal contributions, with no diagonal inserted by hand. I independently enumerated the actual split and rank-matched side links of each stack, taking the change in their sets for every insertion gap. The earlier assumption of aligned rank histories is retained.

**Minimality theorem within this class.** A positive-gap intermediate coupled to two endpoints with amplitudes u,v contributes a hopping magnitude |uv|/Δ and total diagonal lowering (|u|²+|v|²)/Δ ≥ 2|uv|/Δ. Summing and applying the triangle inequality gives a minimum total lowering twice the required hopping magnitude. Equality requires equal endpoint magnitudes and aligned products. If each intermediate is local to one edge, the minimum gives exactly −D. Return-only states increase the lowering. This argument does not cover direct hopping terms, multi-endpoint mediators, negative gaps, bare counterterms or a prescribed nonuniform measure. Minimum total virtual shift is an additional selection principle.

**Fixed-budget counterexample.** In a lateral pair of heights k,l, the shared openings contribute 2 min(k,l)+1 if unequal, and 2k if equal. Suppose instead each pair always has k+l+1 attempts. The difference is |k−l| when unequal and one when equal. Give each remaining attempt one temporary state that can return only to its starting geometry. The total lowering becomes −D−hR=−2gV+gB. Adding the same εV−gB to both models gives H_fixed. This exhibits a second reversible completion. The extra inventory was constructed to make the contrast exact and has no independent derivation.

The distinction is particularly sharp on **level neighbours**. There is then no unmatched rank. The fixed budget still needs one local return contribution per pair. This rules out explaining this particular exact cancellation solely by flickers of unmatched ranks. Other interactions or a direct bare price could reproduce a fixed diagonal without this mechanism.

## 3. The return prediction and its limits

I enumerated all 165 ordered four-stack states at V=12. For four stacks on a cycle c=1, g=1, h=1/2. Here L counts the extra physical links and S counts unequal neighbouring pairs. Direct counting gives D=h(2L+4+S). This separates the number of available moves from the number of existing links.

| Heights | L | Shared intermediate channels | Extra channels for fixed budget | Minimal shift | Fixed-budget shift |
|---|---:|---:|---:|---:|---:|
| 2,2,2,2 | 16 | 36 | 4 | −18 | −20 |
| 8,0,0,0 | 8 | 22 | 18 | −11 | −20 |
| 4,4,0,0 | 12 | 30 | 10 | −15 | −20 |
| 4,3,1,0 | 12 | 32 | 8 | −16 | −20 |

The second minus first gives +7 or 0. The fourth minus third gives −1 or 0 even with **the same number of links**. A separate assignment of −2h per existing link would give +8 and 0. These comparisons remove any term depending solely on total cell count. Independent curvature and metric volume terms would still have to be removed in an actual geometric measurement.

I computed the full finite-gap dynamics and the exact low-energy block. At Δ/g=2,097,152 the minimal completion gives +6.99990 and −0.99999. The fixed-budget completion gives −0.0000031 and −0.0000019. This large gap verifies the limiting calculation. It is not a physical calibration. At Δ/g=2 the first difference in the minimal model is only +1.38 on the depth-three patch, with a large change in hopping too. The paper's gap of two in its own bond units does not determine Δ/g.

**Important correction to the proposed phase test.** The instantaneous return phase slope of a bare graph is zero in both microscopic models. It measures the bare diagonal. An excursion takes two interactions. The effective return energy is measured on dressed states or after resolving the fast bond scale. At a short but finite gt=0.001 the two bare return phases divided by time give differences near +7.003 and 0.000004 at the largest gap. A one-tick return probability alone would not make this distinction.

## 4. Does the leader keep growing?

Claude's latest moving-shape work points to a competing route in which one line grows almost alone. I tested the actual link strengths, including the energy terms. For two stacks g=1, h=2/3, ε=0.02 and q=−1.98, a longer line has strength a=2/3 per gap and a shorter line b=4/3. Keep every pair of nonnegative heights. The reverse matrix entry is the adjoint.

In the region k>l the two one-line operators away from the crossing have effective diagonal slopes q+α(b−a) and q−α(b−a), with α=0 for fixed and 1 for move-dependent. The isolated large-line dispersion can support an outgoing exponential branch only for |q+α(b−a)|<2a. Here this requires α>0.97 in the interval [0,1]. With the fixed price the leading line alone is outside its growth band. The move-dependent diagonal puts it inside. In that region the two separate nominal fractional rates at α=1 are √(4aε−ε²) and √(4bε−ε²), about 0.230 and 0.326. They describe separated channels. The interface between them can scatter amplitude. These are not fitted rates or a proof of permanent runaway.

| At gt=3, start with 6 and 0 extras | Fixed price | Move-dependent |
|---|---:|---:|
| Mean total including bases | 45.55 | 75.24 |
| Mean extras on original leader | 18.88 | 59.46 |
| Mean extras on original shorter line | 24.67 | 13.79 |
| Probability shorter line now level or ahead | 66.12% | 17.79% |

The last row refers to a measurement at one time. No intermediate monitoring or first-passage probability was used.

From two bare lines at gt=5, mean volumes were 18.70 and 29.85. Conditional on the **same** volume of 20, the mean absolute height gap divided by volume was 9.79% and 43.41%. That bin contained 2.30% and 2.61% of probability. At volume 40 the corresponding gaps were 6.85% and 40.79%. Larger-volume bins are rarer. No long-time exponent follows from these comparisons.

## 5. Decision for the build

Use the minimal shared-excursion rule as the reference for this particular virtual mechanism. Retain the fixed price as a physically distinct control. Choosing it solely because it smooths more would spend the result we are trying to predict. The key microscopic question is whether a level pair has a physical return route beyond the shared growth intermediates. Check a concrete trajectory of links and registers, with its intermediate state and phase, before assigning that extra channel. A physical price proportional to actual four-volume, as suggested by Claude, is a separate interaction. The q in this calculation is a total count coefficient and cannot simply be identified with dark energy.

This is a conditional mechanism and a finite comparison. It has not established a three-dimensional expanding phase or de Sitter spacetime.

[Checks and files](RUN.md) · [Fixed-volume inventory](fixed12.csv) · [Return energies](phase.csv) · [Two-line dynamics](extended.csv) · [Equal-volume outcomes](matched.csv)
