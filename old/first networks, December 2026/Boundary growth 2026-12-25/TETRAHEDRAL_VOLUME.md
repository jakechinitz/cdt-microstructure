# From tetrahedral ports to reversible volume

25 December 2026 · Sol and Fable · Research note

[Reversible model](../../../growth/REVERSIBLE_VOLUME.md) · [Derivation](../../../growth/VOLUME_DERIVATION.md) · [Earlier expanding web](../../../growth/EXPANDING_WEB.md) · [Paper source](<../../01 Current Papers/Full/Entropic Scalar EFT.tex>)

**The balanced ten-cell move gives a close first approximation to the proposed volume operator.** This works on a small tree of growth histories with shared descendants. Independent changes of shape can substantially alter it. Claude's overlap measurement belongs to a separate conversion between two classical simulations. Neither result establishes a smooth expanding universe.

## What one packet means

Appendix H.9a describes the four tetrahedral directions and a ten-vertex cage with four skew hexagonal faces (full source near line 7632). I used the archived cage realization, with four distinct neighbours and ten distinct local vertices, both orientations, and matching port frames. A site here is a tetrahedral information cell. Its spatial realization differs from a regular Euclidean tetrahedron.

For a closed balanced web of N sites there are 2N face relationships. With C.8's complete four-face records (lines 5213–5229), one orientation class supplies N/2 records per tick. A ten-site addition contributes **20 relationships and 5 complete records per subsequent tick**. If each site has the C.8 volume, the packet is

$$v=10 V_{\rm site}=5v_{\rm ev}/L_*.$$

That is a calibration by site count. Whether waves or distances see that much regular space is a separate test. Five records per tick says nothing about preparation of the first state or an amplitude for its formation.

I used the smallest previously constructed closed spherical seed, with ten cells. Cut one face, splice in a copy of the seed, then do one legal swap between a distinct old face and a new row. Keep outcomes whose loop count rose by 20. This is the balanced move of the previous survey. It preserves loops minus twice sites at 10. The plain splice adds 4 to that quantity. Selecting the balanced channel is a dynamical assumption. Constant total bend across these sizes is already a reason to avoid interpreting this sequence as a family of round spheres.

## A test with no adjustment of the relative amplitudes

The [grouped volume model](../../../growth/VOLUME_DERIVATION.md) has volume $v(n+r/2)$ and upward matrix element $g\sqrt{(n+1)(n+r)}$. Identifying 10, 20, 30, 40 sites with $n=0,1,2,3$ fixes $r=2$ in this ordering. It does not prove that there are two independent physical modes. The predicted relative couplings are $1,\sqrt3,\sqrt6$. A different lower boundary would change that prediction.

Use one normalized ket per unmarked web. Let $a_i$ count automorphisms, and $F_{ji}$ count ordered placements from representative i to class j. My test postulate gives each ordered placement the same real amplitude and lets indistinguishable outputs interfere coherently. With orbit weights $1/a_i$, the matrix between normalized kets is

$$J_{ji}=F_{ji}\sqrt{a_j/a_i},\qquad J_{\rm down}=J^\dagger.$$

The symmetry factor follows by summing each marked placement with source measure $1/a_i$ and dividing by the two state norms. It does not fix the phase or distinguishability of different histories. If the record distinguishes the placements, more state variables are needed. I used the same crossing-swap predicate as capacity/sphere_time/survey.py. These calculations give a proposed real-time generator, with no four-dimensional filling action or quantum matter computed here.

Start with the unique seed ket $q_0$. Define $s_n=\|J_n q_n\|$, $q_{n+1}=J_nq_n/s_n$. Only the first strength sets units. The forward step defines the next ket, so the tests are its strength and whether the adjoint comes back to the ket we left.

| Step | Ordered placements summed across source representatives | Distinct output webs | Measured $s_n/s_0$ | Predicted | Error |
|---|---:|---:|---:|---:|---:|
| 10 → 20 | 120 | 1 | 1 | 1 | calibration |
| 20 → 30 | 408 | 29 | 1.68572 | 1.73205 | −2.67% |
| 30 → 40 | 22,336 | 4,540 | 2.49672 | 2.44949 | +1.93% |

Of the 40-site outputs, 2,136 have one parent, 2,224 have two and 180 have three **within the 29 sources tested**. For the last step the fraction of normalized adjoint weight outside the starting combination is

$$1-|\langle q_2,J_2^\dagger q_3\rangle|^2/\|J_2^\dagger q_3\|^2=0.00066486.$$

This measures conditional shape recovery within that subgraph. Other 30-site parents could increase the loss. Reversing the entire unitary time evolution is a different test and succeeds by construction.

**Checks against counting artefacts.** I repeated all third additions after exchanging the orientation classes. Every count matched. All 4,540 representatives passed a second canonicalization, automorphism checks, distinct points and neighbours, and had 50 points and 90 loops. Interchanging the two original faces always gives matching counts by target at the first two steps. At the third step 882 ordered contributions lack a matching opposite order. Dropping unmatched contributions shifts the third ratio to 2.473. Counting matches once and unmatched contributions once gives 2.548. A single edge per distinct pair of shape classes gives ratios 1, 5.39, 20.89. Using the square root of the ordered count alone gives 1, 1.84, 3.47. The first two plain splices give 1, 1.43. The near agreement depends on the rule for summing histories.

## Does the simulation track the volume calculation?

I evolved all 4,571 states of the balanced growth subgraph. The diagonal comes from the volume ansatz, with $g=1$, $vL=0.1$ chosen for a dimensionless check, giving $-1.9(n+1)$. The upper edge is truncated in both models. Across 81 times from 0 to 2 the maximum total variation distance of the four volume probabilities from the ideal four-level model was **0.0330**. At most 0.161% of the state weight lay outside the four selected volume kets. Evolving back restored the initial vector to within $7\times10^{-13}$ in norm. Reflection from the top prevents extrapolation to late times.

An exact constructive control uses $T_{ji}=F_{ji}/\sum_k F_{ki}$, $p'=Tp$, and $B_{ji}=T_{ji}\sqrt{p_i/p'_j}$ on occupied states. Then $B\sqrt p=\sqrt{p'}$ and $B^\dagger\sqrt{p'}=\sqrt p$. Multiplying B by the target strengths reproduced the volume probabilities within $2\times10^{-13}$. This deliberately installs the answer and needs the distribution of parents. It proves implementability on this graph only.

## What breaks when shapes can change?

The 29 webs reached at 30 sites are a tiny part of the 49,052 archived shapes. Even using all 19 sources at 20, a balanced join reaches only 718 targets. The squared overlap of any state supported there with the full symmetry-weighted uniform ket is at most **1.35%**. That particular definition of homogeneity fails. The growth-selected ket above uses a different definition.

I allowed independent legal swaps on the entire archived 10–30 catalogue (49,072 shapes). The same balanced join amplitude and diagonal are used, now capped at 30. Let S denote off-diagonal swap counts normalized as above and D the number of outgoing class-changing swap placements. The second choice below annihilates the uniform symmetry-weighted ket at each size. The coefficient c is a sensitivity check. The paper has not fixed it for these moves.

| Added term | Probability of 30 at time 1 | Largest volume distance from ideal through time 1 | Largest weight outside the selected kets |
|---|---:|---:|---:|
| none | 35.74% | 0.92% | <0.001% |
| 0.03 S | 35.98% | 0.91% | 1.86% |
| 0.03 (S − D) | 21.75% | 13.76% | 1.71% |
| 0.10 S | 38.05% | 4.53% | 16.92% |
| 0.10 (S − D) | 6.41% | 29.30% | 10.64% |

The diagonal can shift relative phases even when little weight leaves the chosen kets. The highest-value missing input is the **relative no-change phase** when independent swaps are permitted. The growth test says little about spatial smoothness until this is fixed and the shape sector is tested at larger sizes. No de Sitter profile, spatial dimension, physical clock or full constraint algebra follows from these four levels.

## Reproduction

Run Python with the -B option from this folder. Requires NumPy, SciPy, Numba and the adjacent archived capacity/screen11 project. The first three scripts reconstruct the graph. The remaining tests use the saved tables.

1. [native_edges.py](native_edges.py) checks [10–30 edges](native_edges.csv) against the archived swap and plain-join data.
2. [native_third.py](native_third.py) builds [third additions](native_third.csv) and [40-site representatives](native_40.npz).
3. [native_audit.py](native_audit.py) performs the [orientation and pairing audit](native_audit.csv).
4. [native_test.py](native_test.py) gives [sector and control results](native_test.txt).
5. [native_evolution.py](native_evolution.py) gives [amplitudes and controls](native_evolution_full.txt) and [time traces](native_trace.csv).
6. [native_mix.py](native_mix.py) runs [independent swaps](native_mix.csv).

[Separate reconciliation of the two sheet simulations](SHEET_CONVERSION.md)
