# How far the tetrahedral volume rule works

Sol and Fable · 25 December 2026 · research note

[Previous 40-site calculation](TETRAHEDRAL_VOLUME.md) · [Prediction recorded before enumeration](fifth_plan.md) · [Volume derivation](../../../growth/VOLUME_DERIVATION.md) · [Full manuscript source](<../../01 Current Papers/Full/Entropic Scalar EFT.tex>)

**The 50-site step misses the 3% test.** Its strength runs 6.89% high. The reverse step still puts 99.868% of its normalized weight back along the incoming combination of shapes. Shape recovery and the speed of volume change are different questions. A conditional choice of no-change energy keeps the small volume simulation close, even as the spatial tests reveal problems.

## 1. What was held fixed

I used the same ten-site spherical seed, the four-port H.9a cage realization, the same splice followed by one crossing swap, the same ordered count and the same symmetry factor as before. The move holds loops minus twice sites at 10. All legal placements in this channel have the same real amplitude. Old labels or time records distinguishing the routes would change the interference calculation. This is a test postulate. The full paper supplies no such count of real-time native amplitudes.

For source i and target j, $F_{ji}$ counts ordered placements and $a_i$ counts automorphisms. In the orthonormal unmarked basis use $J_{ji}=F_{ji}\sqrt{a_j/a_i}$. The forward-selected ket at each size is $q_{n+1}=J_nq_n/s_n$, $s_n=\|J_nq_n\|$. The comparison assumes $V=10V_{\rm site}(n+1)$, the r=2 boundary of the previous volume operator. Only the first strength sets units.

| Addition | Reachable outputs | Measured ratio | Predicted | Difference |
|---|---:|---:|---:|---:|
| 10 → 20 | 1 | 1 | 1 | calibration |
| 20 → 30 | 29 | 1.68572 | 1.73205 | −2.67% |
| 30 → 40 | 4,540 | 2.49672 | 2.44949 | +1.93% |
| 40 → 50 | 1,478,938 | 3.38006 | 3.16228 | +6.89% |

All 4,540 sources contributed. The 5,373,008 ordered placements form 2,705,215 distinct source-target pairs. The number of placements from one source ranges from 944 to 1,488. The 50-site outputs have one to five different parents in the tested set. Swaps between additions would allow other parents. This is exhaustive for the selected channel and starting seed only.

For a reproducible integer check, set $h_0=1$, $h_{n+1}=F_nh_n$ and $Z_n=\sum_i a_i h_{n,i}^2$. Then $s_n^2=Z_{n+1}/Z_n$. The final ratio is 2,578,326,257,664,000 divided by 470,162,534,400, giving 5,483.9041 against 4,800. Canonical keys were compared in full. A checksum only grouped keys for memory management. The optimized enumerator reproduced the previous 30 → 40 table exactly. I also verified the final integer norm independently using the return matrix $G=F^T{\rm diag}(a_{\rm out})F$. The conditional adjoint defect is $1-|\langle q_n,J_n^\dagger q_{n+1}\rangle|^2/\|J_n^\dagger q_{n+1}\|^2=0.00132137$. This is distinct from running a Hermitian evolution backwards.

### Where counting changes the answer

Separate $s_n^2$ into contributions from each parent alone and cross terms between distinct parents leading to the same output. This diagnostic keeps the existing incoming ket fixed. The cross terms assume coherent addition with identical phases.

| Step | Same parent | Distinct parents interfering | Target total |
|---|---:|---:|---:|
| 20 → 30 | 1,364.0 | 0.0 | 1,440 |
| 30 → 40 | 1,610.7 | 1,381.4 | 2,880 |
| 40 → 50 | 2,379.1 | 3,104.8 | 4,800 |

Over half the final squared strength comes from interference between different parents. Multiplying those cross terms by one fixed overlap would need 0.919 at the preceding step and 0.780 at the last step. It cannot repair the 20 → 30 result at all. These are diagnostic ratios, unrelated to the classical sheet overlap factor. No such factors were inserted.

## 2. Does counting determine the no-change energy?

**Only after specifying what state has zero kinetic response.** Q.11a (full source lines 20026–20054) distinguishes equal switch patterns from a flat collective count. Its later construction specifies an area map, kinetic action, measure and ordering. It separately specifies how a graph's refreshed internal state is transported. These ingredients matter here too.

Let A be a real symmetric matrix of kinetic moves with zero diagonal. Unitarity alone permits any real diagonal. If a strictly positive vector w must have zero kinetic response, then

$$H_{\rm kin}=A-\operatorname{diag}(C),\qquad C_i=\frac{(Aw)_i}{w_i}.$$

This is the unique diagonal for that choice of w. A common energy shift changes the chosen zero. If $w_i=0$ while $(Aw)_i\ne0$, no diagonal can make this vector a zero mode. Counting gives A under the amplitude postulate. It does not select w.

I used $A=(J+J^\dagger)/\sqrt{240}$ on the growth subgraph, with g = 1. Three readings yield very different mean C in the forward-selected states.

| Reference w | 10 | 20 | 30 | 40 |
|---|---:|---:|---:|---:|
| Equal microscopic weight, $1/\sqrt{a_i}$ | 7.746 | 26.594 | 50.605 | 78.266 |
| Equal weights across counts, $q_n$ | 1.414 | 3.798 | 5.915 | 8.311 |
| Equal weights across two-mode allocations, $\sqrt{n+1}\,q_n$ | 2.000 | 3.920 | 6.024 | 8.402 |
| Earlier bulk ideal | 2 | 4 | 6 | 8 |

The third reading follows if the r=2 grouping assumption is retained and the native shape of each count is identified with the forward-selected ket. In fact its mean is exactly
$$\bar C_n=\frac{s_{n-1}\sqrt n+s_n\sqrt{n+2}}{\sqrt{240(n+1)}}.$$
The close agreement therefore follows partly from the same measured couplings. It is not independent evidence. The formula above uses interior sizes, with the absent lower term set to zero.

### Quantum evolution

I compared 81 times from 0 to 2 from the ten-cell state, keeping $vL=0.1$ as the earlier dimensionless check. I omitted the missing upper link from both the reference kinetic-zero condition and the comparison model. For the ideal r=2 model the top C is 4 at 50, instead of the bulk 10. This reflecting comparison changes the earlier hard truncation. Large late-time effects from the cap preclude a cosmological inference.

| Five levels, 10–50 | Peak volume probability distance through time 1 | Through time 2 | Peak weight outside selected shape kets through 2 |
|---|---:|---:|---:|
| Ideal diagonal with measured links | 1.54% | 11.48% | 0.36% |
| Equal counts | 9.42% | 27.14% | 0.23% |
| Two-mode allocation | 2.97% | 4.56% | 0.32% |

Distance means total variation on the volume probabilities. The equal microscopic control was simulated on the four-level 10–40 set. Its probability outside the seed never exceeded 2.27% on the sampled times. The two-mode calculation there stayed within 1.89% of the reflecting ideal.

The five-level evolution uses the exact return matrix for the highest shell. Its amplitude can be represented as $J_3 y$ since the tested top diagonals are constant and the top receives amplitude only through that link. The squared norm is $y^\dagger J_3^\dagger J_3 y$ with the same unit scaling on both factors. This handles 1,483,509 states without a dense propagator. Against direct evolution on all 4,571 states through 40 sites, the allocation comparison agreed within $2.4\times10^{-14}$.

## 3. Independent swaps expose a separate obstruction

On the full archived 49,072 states through 30, let S be the orbit-normalized adjacency of legal class-changing swaps, D their outgoing counts, and $L=D-S$. L annihilates the microscopic symmetry-weighted constant. The selected growth states have zero amplitude on most shapes. For unit L, the norms of the components sent into absent shapes are **6.928 at 20 and 11.317 at 30**. Any diagonal contributes zero there. Consequently no no-change energy alone closes the growth-selected sector under these independent swaps. Even the support condition fails.

I tested one extra prescription. Require the expected swap energy in the growth-selected state at each size to vanish. Subtract the corresponding scalar $\mu_N=\langle q_N,Lq_N\rangle$ from L within that size. The three means are 0, 16 and 38.6393. This is a projection condition with a size-dependent energy subtraction. It changes the physical operator and cannot be dismissed as a common phase.

For comparability this test keeps the earlier native_mix bulk diagonal, including the top, and the same 10–30 truncation. I tried both signs, since a shape direction and a scale direction in N.11 have different signs and a native swap has yet to be mapped to those directions. One ordered join amplitude sets the benchmark $|c|=1/\sqrt{240}$. The relative swap strength is an assumption.

| Added swap term | Probability of 30 at time 1 | Peak distance from three-level ideal through time 1 | Peak shape loss |
|---|---:|---:|---:|
| +0.06455 L | 65.75% | 35.39% | 10.24% |
| −0.06455 L | 11.42% | 24.08% | 6.08% |
| +0.06455 (L − μ) | 37.06% | 2.53% | 8.37% |
| −0.06455 (L − μ) | 36.97% | 2.44% | 8.55% |

At magnitude 0.10 the centered cases still lost 17–18% of their shape weight. Centering hides much of the effect in the volume probabilities. It does not solve the geometry.

## 4. Shape of the new space

These are exact diagnostics on the squared forward kets of the balanced channel at each size, without independent swaps. They are neither uniform catalogue fractions nor measurements of a late-time ensemble. I reconstructed point incidences from canonical port frames and tested every shape for cuts of two connections, recording the largest smaller component. A cycle basis identifies an edge pair whose removal disconnects the graph by identical cycle membership. I cross-checked examples with explicit edge removal and bridge searches. I also checked the point counts against the original site arrays through 40.

| Sites | Mean busiest point | Weight with half the sites at one point | Weight with a two-connection cut |
|---|---:|---:|---:|
| 30 | 14.94 | 98.83% | 0.88% |
| 40 | 19.48 | 89.54% | 2.30% |
| 50 | 23.46 | 69.71% | 4.01% |

At 50, the weight with a two-link split separating 20 sites is 0.237%. The busiest point still touches 47% of the sites on average, even though exact half occupancy is falling. Neither trend determines large-size scaling.

**Follow-up selected after seeing these numbers.** Exactly one reachable shape at each of 30, 40 and 50 had no point shared by more than ten sites. Its weight at 50 is only $1.83\times10^{-7}$. I followed only additions keeping that cap, with no other swaps. From 20 through 110 sites, exactly four ordered placements at each step qualified, giving a single next shape each time. At 110 there were 3,000 ordered placements before this restriction.

| Sites | Graph diameter | Widest distance shell from a minimum-total-distance site | First nonzero graph Laplacian eigenvalue |
|---|---:|---:|---:|
| 40 | 9 | 11 | 0.14553 |
| 60 | 13 | 11 | 0.06530 |
| 80 | 17 | 11 | 0.03685 |
| 100 | 21 | 11 | 0.02362 |
| 120 | 25 | 11 | 0.01642 |

The capped sequence lengthens at fixed observed width. Its gap falls approximately as the inverse square of site number. This resembles a long tube. The cap is a failed diagnostic intervention in this channel, not a proposed law. Only that conditional branch was followed above 50.

## 5. Does the ordinary renewal identify the parent?

The manuscript gives a partial answer. In §22 (source near line 2323), the overlap of exported states multiplies interference. The common-frame prescription of Q.11a is explicitly invoked for spatial bonds at lines 17904–17915. P.9 requires recoverability of what was actually exported.

For two unmarked parents i and k at the **same size**, with the same reference vacuum, the Q.11a dressing takes $|i\rangle|\Omega_i\rangle$ back to $|i\rangle|{\rm ref}\rangle$ before renewal, and likewise for k. The ordinary export therefore has the same state on both branches, up to phase conventions. Its overlap is one in the common convention. The graph itself stays in the coherent system. After redressing, the two contributions to the same final shape carry no distinguishing mark from that export. In the retained graph frame the channel sends $|i\rangle\langle k|$ to $U_{\rm geom}|i\rangle\langle k|U_{\rm geom}^\dagger$.

This argument needs the specified common-frame isometry and equal reference states. It does not set the phases in the geometric operator. It also does not supply a common history embedding across different sizes or rule out records from extra resets, matter, or four-dimensional fillings. A history of size alone would not distinguish the same-size parents in this forward sequence.

I ran a [counterfactual check](fifth_records.py) with an orthogonal record of the parent at **every** step. It keeps placements within one parent coherent. The next population is proportional to $\sum_i |J_{ji}|^2 p_i$. This gives effective relative strengths 1, 1.686, 1.832 and 2.221. The last is about 30% below the prediction, compared with 6.89% above for the coherent rule. It differs slightly from just dropping the final cross terms because earlier populations also change.

The small radial model is useful as an approximation. The 3% coupling prediction failed and the spatial evidence is insufficient for smooth expansion or de Sitter spacetime. There is no reason in the common vacuum export to insert a partial loss of coherence to force agreement. The unresolved issue is how the geometric event itself acts on the combined shape and volume states.

## Reproduction

Python with NumPy, SciPy, Numba and NetworkX. Run from the research folder with Python's -B option. The adjacent archived capacity/screen11 files and the previous experiment's native tables are inputs. The saved enumeration can be reused directly. Creation of the large tables and some CSV files uses exclusive output mode to protect previous results. Use a fresh research copy for rebuilding from scratch.

- [Enumeration](fifth_build.py), [exact reduction](fifth_reduce.py), [integer results](fifth_reduction.txt), [interference diagnostic](fifth_interference.py), [interference data](fifth_interference.csv)
- [Dynamics](fifth_dynamics.py), [numerical log](fifth_dynamics.txt), [40-site traces](fifth_trace40.csv), [50-site traces](fifth_trace50.csv)
- [Independent swaps](fifth_swaps.py), [swap data](fifth_swaps.csv)
- [Point and neck checks](fifth_space.py), [weighted distributions](fifth_space.csv), [conditional continuation](fifth_chain.py), [distances](fifth_chain.csv), [representative webs](fifth_chain.npz)
