# From the paper's volume operator back to four-port webs

25 December 2026 · Research note · [Full source](<../../01 Current Papers/Full/Entropic Scalar EFT.tex>) · [Plan](<../old/first networks, December 2026/Boundary growth 2026-12-25/BACKWARD_PLAN.md>) · [Previous model](VOLUME_DERIVATION.md) · [50-site test](<../old/first networks, December 2026/Boundary growth 2026-12-25/FIFTY_SITES.md>) · [Local source and junction](<../old/first networks, December 2026/Boundary growth 2026-12-25/ROOM_AND_VOLUME.md>)

**The geometric mean of adjacent volumes follows from one discretization of N.13.** It needs no identification of two independent physical modes. The same argument requires an inverse-volume correction. That correction matters at the beginning. A normalized resolution can carry the operator on the actual four-port web catalogue. It does not select smooth space.

## 1. A shorter derivation

Use $\hbar=c=1$, $V=V_{\rm ref} e^{3\alpha}$, $D=6\pi G_0$. N.13 near lines 16010–16032 gives the measure $e^{9\alpha}d\alpha\,d{\rm vol}_{\rm sh}$ up to normalization. This becomes proportional to $V^2dV\,d{\rm vol}_{\rm sh}$. Thus the paper's $\chi=e^{3\alpha}\phi$ already carries the flat dV norm. Its other half-density for flat dα is different.

Conjugating the original Weyl operator to dV, using $\partial_\alpha=3V\partial_V$ and $c_K=16\pi G_0/V_{\rm ref}$, gives
$$C_V=D\left[\partial_V V\partial_V+\frac{\tfrac83 A-\tfrac92}{V}\right],\qquad A=-\Delta_{\rm sh}.$$
This uses the original operator. Taking the rescaled constraint as the same clock generator would change the question. Since
$$\sqrt V\,\partial_V^2\sqrt V=\partial_V V\partial_V-\frac1{4V},$$
on a shape spectral component $\lambda$ we have
$$C_V=D\sqrt V\,\partial_V^2\sqrt V+\frac{D}{V}\left(\frac83\lambda-\frac{17}{4}\right).$$

Use N.15's ideal auxiliary clock with unit lapse and zero reference-energy offset. Add vacuum energy $LV$ as before. Keep $v=10V_{\rm site}$ from the ten-cell move with C.8's calibration. Put $V_k=kv$ for k starting at 1. A centered second difference between the square roots, with no lower link at the first packet, gives
$$H_{k+1,k}=\frac Dv\sqrt{k(k+1)},\qquad H_{kk}=\frac Dv\left[-2k+\frac{c_\lambda}{k}\right]+Lvk,\qquad c_\lambda=\frac83\lambda-\frac{17}{4}.$$

The first expression is the r=2 rule with k=n+1. The grid, packet, three-point discretization, domain and clock remain choices. The earlier calculation omitted the inverse-volume term. It vanishes for $\lambda=51/32$, below the strict $\lambda>27/16$ support of N.13's specified vacuum rigging formula. The threshold pertains to the clockless constrained theory. It does not automatically apply to a matter or auxiliary-clock evolution. The manuscript's distributional example $\lambda=5/2$ gives $c_\lambda=29/12$. It does not select our universe's shape state.

## 2. What survives

On smooth states with negligible boundary terms, kinetic and inverse-volume terms have the same scaling under dilation. For $U=\langle V\rangle$ and $E=\langle H\rangle$ the continuum commutator gives $U''=4DLU-2DE$. For prescribed L with $E'=L'U$, this implies $U'''=4DLU'+2DL'U$. For the expanding constant-positive-L branch the length exponent remains $\sqrt{8\pi G_0 L/3}$. Evolution near the origin can depend on the domain.

For a grid truncated at K with unchanged bulk diagonal put $y_k=\psi_k/\sqrt{k}$ and set $y_0=y_{K+1}=0$. The exact double commutator for one spectral component gives
$$U''=(4DL-v^2L^2)U+(v^2L-2D)E+\frac{D^2c_\lambda}{v}\sum_{k=0}^K |y_{k+1}-y_k|^2-vDLc_\lambda\sum_{k=1}^K |y_k|^2-\frac{2D^2}{v}K(K+1)|\psi_K|^2.$$
The last term is the upper truncation. The code checks the identity with random complex states including both boundaries.

For a smooth packet centered at V=20, D=1, L=0.1 and λ=5/2, reducing the step from 1/2 to 1/32 brought the absolute action error from 0.04553 to 0.000179, decreasing fourfold per halving. The old uncorrected error approached 0.123. The continuum acceleration error fell from 0.05864 to 0.000231.

Starting from just the first packet with D=v=1 and L=0.1 gave the following results.

| Shape input | Mean V at time 2 | Mean V at time 4 | First-packet probability at 4 |
|---|---:|---:|---:|
| Formal constant shape, λ=0 | 15.90 | 106.81 | 0.0093% |
| Earlier rule, λ=51/32 | 10.10 | 53.51 | 0.135% |
| Threshold diagnostic, λ=27/16 | 9.63 | 49.81 | 0.368% |
| Paper's example, λ=5/2 | 5.62 | 20.64 | 35.08% |

An initial 640-level run through time 6 hit the upper boundary and failed the analytic control. I restricted the comparison to time 4 and checked 1,280 and 2,560 levels. They agree to the displayed precision. The clock preparation does not establish a physical constrained initial state. For λ=5/2 the seed has positive mean geometric-plus-vacuum energy of 0.5167 in these units. Adding positive dust cannot bring that mean to zero.

[Code](<../old/first networks, December 2026/Boundary growth 2026-12-25/weyl_back.py>) · [Refinement](<../old/first networks, December 2026/Boundary growth 2026-12-25/weyl_refine.csv>) · [Time evolution](<../old/first networks, December 2026/Boundary growth 2026-12-25/weyl_seed.csv>)

## 3. A candidate tetrahedral postulate

**Share the collective volume current equally among the legal ordered placements at each parent. Use the same current in reverse.** Assume a common phase on this channel and no exported record that distinguishes routes. The [balanced channel](<../old/first networks, December 2026/Boundary growth 2026-12-25/TETRAHEDRAL_VOLUME.md>) and these assumptions are additions. The equal-amplitude result that missed the 3% test still stands.

Let F count placements. Put $T_{ji}=F_{ji}/\sum_jF_{ji}$. Given the seed reference distribution p, define $W_{ji}=p_iT_{ji}$, $p'_j=\sum_i W_{ji}$ and $q_i=\sqrt{p_i}$. The unique normalized matrix giving this edge current $q'_j B_{ji}q_i=W_{ji}$ is
$$B_{ji}=W_{ji}/\sqrt{p_i p'_j}.$$
Thus $Bq=q'$ and $B^\dagger q'=q$. Its entries are geometric means of forward and conditional backward fractions. This recovers the earlier constructive control. The reference p is computed in advance, never from the evolving quantum state. B is a contraction by conditional Cauchy–Schwarz. It need not preserve arbitrary shape information under a forced upward move. The complete Hamiltonian uses both B and its adjoint and is Hermitian.

As in Q.11a, separate the size strength from the normalized shift. Multiply B by $D\sqrt{k(k+1)}/v$. The selected q states then close exactly. This imports the target strengths. It does not predict them by counting. Computing p may require an entire catalogue, so microscopic locality remains open.

I checked every saved growth edge, including 2,705,215 distinct 40 → 50 pairs. The largest scaled residual was $3.15\times10^{-14}$. The positive operators $I-B^\dagger B$ and $I-BB^\dagger$ annihilate the respective q states and intertwine across their link. The former's gaps were 0.309 at 30 → 40 and 0.142 at 40 → 50. These are gaps of conditional geometry mixing. No identification with the continuum shape spectrum is derived. Their finite zero mode alone gives the formal λ=0 reading. A separate spectral input is needed for the paper's example.

| Sites | Mean busiest point | Weight at half occupancy | Weight with a two-link neck |
|---|---:|---:|---:|
| 30 | 14.95 | 99.02% | 2.94% |
| 40 | 19.47 | 89.43% | 6.45% |
| 50 | 23.43 | 69.29% | 10.05% |

The previous coherent-count rule gave 23.46 and 4.01% neck weight at 50. The new resolution matches volume by construction and increases the neck weight. These are weights in a selected shape combination at fixed size.

[Operator](<../old/first networks, December 2026/Boundary growth 2026-12-25/backward_lift.py>) · [Residuals](<../old/first networks, December 2026/Boundary growth 2026-12-25/backward_lift.csv>) · [Spatial checks](<../old/first networks, December 2026/Boundary growth 2026-12-25/backward_space.py>) · [Results](<../old/first networks, December 2026/Boundary growth 2026-12-25/backward_space.csv>)

## 4. Independent swaps

Direct joins omit many shapes. For a separate diagnostic on all 49,072 archived 10–30 shapes I held the incoming placement density per microscopic representative fixed on the direct targets and extended each column elsewhere by minimizing weighted squared differences along legal swaps. This harmonic extension uses conductance equal to the swap count divided by the source automorphism count. Convert back to class weights and normalize the columns.

With positive q, symmetric swap adjacency S and $C_i=(Sq)_i/q_i$, the operator $\operatorname{diag}(C)-S$ is positive semidefinite and kills q. Its quadratic form sums $S_{ij}q_iq_j |x_i/q_i-x_j/q_j|^2$ over unordered edges. The diagonal is unique once q, S and the zero eigenvalue are chosen. The strength of S remains open. I used $1/\sqrt{240}$ as in the earlier control and the shape factor $8D/(3V)$ from N.13, with a scalar λ offset as a diagnostic spectral input.

Direct evolution with joins and independent swaps matched the target probabilities through time 1 to $1.1\times10^{-14}$ for λ=0 and 5/2. The ordinary degree diagonal instead changed those probabilities by at most 0.00018 here. This differs from the earlier charge test because the reference states changed.

**Reject this as a literal local one-tick birth.** Only 1.47% of the 30-site weight lies on immediate targets. The mean distance to that set is 2.28 swaps. At 30 sites 99.985% of the weight still has 15 sites touching a point. Extending over the catalogue preserves the desired volume curve while leaving the spatial problem intact.

[Extension and evolution](<../old/first networks, December 2026/Boundary growth 2026-12-25/backward_swaps.py>) · [Time series](<../old/first networks, December 2026/Boundary growth 2026-12-25/backward_swaps.csv>) · [Shape audit](<../old/first networks, December 2026/Boundary growth 2026-12-25/backward_compare.py>) · [Point counting](<../old/first networks, December 2026/Boundary growth 2026-12-25/backward_measure.py>)

## 5. Decision

Keep the N.13 reduction, inverse-volume correction and normalized join as a conditional implementation. Preserve previous failed counts as controls. No change to C.8, matter renewal, the G calibration or the papers was required. Compatibility with full local constraints, Q.11b history weights, signed shape transport and the supply of new records is unproved. The [local source and junction study](<../old/first networks, December 2026/Boundary growth 2026-12-25/ROOM_AND_VOLUME.md>) identifies the obstruction at a real copying event.
