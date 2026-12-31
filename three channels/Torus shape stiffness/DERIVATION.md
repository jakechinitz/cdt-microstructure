# What a torus can tell us about gravitational stiffness

31 December 2026. Paper calculation and code audit only. [Draft decision rules](DRAFT.md)

**The classical coefficient ratio is −3/8 in the variables below. A positive effective ratio of 3/8 tests an extra assumption about coarse-graining.** Five global shape variables measure the homogeneous shear of a marked three-torus. A plane wave with a nonzero wave vector has a different mode count. This test cannot establish propagation, masslessness, two polarizations or quantization.

## 1. Metric, volume and the sign

Use coordinates of period one, proper time, zero shift and spatially homogeneous positive metric \(g=V^{2/3}h\) with \(V=\sqrt{\det g}\), \(\det h=1\). Write \(u=\log V\), \(D=h^{-1}h'\). Since \({\rm tr}\,D=0\),

\[
K^i{}_j=\tfrac12(g^{-1}g')^i{}_j=\tfrac13u'\delta^i{}_j+\tfrac12D^i{}_j,\qquad
K_{ij}K^{ij}-K^2=\tfrac14{\rm tr}(D^2)-\tfrac23(u')^2 .
\]

The Lorentzian ADM action integrates this with \(V/(16\pi G)\) per proper time. The same kinetic signs occur with \(t=-i\tau\), \(S_E=-i S_L|_{t=-i\tau}\), \(P\propto e^{-S_E}\), with the metric still real. The potential reverses sign. In \(\log P\) both kinetic signs reverse together. Reversing the convention for K leaves the square unchanged. With coordinate time divide the derivative terms by the common lapse. Boundary terms cancel for a periodic history. A further conformal contour rotation is a separate prescription.

The local paper, [full source](<../../../01 Current Papers/Full/Entropic Scalar EFT.tex>), N.10 near lines 15685–15724, gives the same five positive directions and one negative direction in the selected ADM Hamiltonian. It retains the constraint. The Hamiltonian uses the inverse supermetric. The velocity coefficients above come from the Lagrangian. J.11 near line 13645 uses a **measured** profile stiffness and a spherical width. Do not insert a torus width in that conversion.

A useful normalization check uses \(h={\rm diag}(e^q,e^{-q},1)\). Then \({\rm tr}\,D^2=2q'^2\), so the coefficient of \(q'^2\) is 1/2. The unit Frobenius coordinate is \(\sqrt2 q\), with coefficient 1/4. A pure change \(g=e^{2u/3}I\) yields \(-2u'^2/3\). The signed ratio is \((1/4)/(-2/3)=-3/8\) per unit coordinate. Summing five squared coordinates does not multiply the coefficient by five.

## 2. What is measurable in a Euclidean ensemble?

Let the fitted negative log probability of adjacent layers include

\[
\sum_t \bar n_t \left[c_V(\Delta\log n_t)^2+c_H d_t^2\right],\qquad
n_t=2N_3(t),\quad \bar n_t=(n_t+n_{t+1})/2.
\]

Here \(\sum n_t=N_{41}\), \(d_t\) is defined below, and slice times lie inside a given web. The Monte Carlo clock measures sample dependence. If using the common transfer convention \((n'-n)^2/[\Gamma(n'+n)]\), its leading \(c_V=1/(2\Gamma)\). A common-G sign-corrected model would give \(c_H=3/(16\Gamma)\). This assumes the same physical clock, volume conversion, smoothing and normalization of shape in both terms.

Toroidal CDT finds a **positive** effective volume kinetic cost upon integrating over the remaining geometries. The sign is opposite to the Euclidean minisuperspace reduction. See [Ambjørn et al., Four-dimensional CDT with toroidal topology, discussion of Eq. (18) and conclusion](https://arxiv.org/pdf/1705.07653#page=13). It does not measure the five-component ratio proposed here. Integrating everything except volume and shape may also differ from integrating everything except volume.

For example, write the effective coefficients as \(c_H=A/4+e_H\), \(c_V=-2A/3+e_V\) with \(A>0\) and coarse corrections \(e\). Positivity of \(c_V\) only implies \(e_V>2A/3\). A positive 3/8 ratio would additionally require \(e_V=4A/3+8e_H/3\). The sign change alone gives no such identity. A measurement probes that additional relation. An overall sign reversal of the entire bare action would destabilize shape. The bare constants cannot simply be read from equilibrium variances.

Define \(R=(8/3)c_H/c_V\) only for resolved positive coefficients. A minimal hypothesis is \(R=1\). If one further assumes the identical Einstein normalization apart from two renormalized couplings, \(R=G_V/G_H\), so the reciprocal gives the shape-to-volume Newton ratio. Unknown field normalization, entropy, nonlocality and constraints are alternative sources of a discrepancy. In an uncoupled local Gaussian limit the **per-component variance** ratio is the reciprocal \(8/3\), and the sum of five variances gives \(40/3\). Neither variance relation is the proposed estimator.

## 3. From winding energy to a metric

Let the harmonic one-forms \(\omega^a\) have integral periods equal to the identity on a common basis of three cycles. The October matrix is

\[
M_{ab}=\int\sqrt{g}\,g^{ij}\omega_i^a\omega_j^b\,d^3x .
\]

On a constant metric with a unit coordinate cell, \(\omega^a=dx^a\), hence \(M=Vg^{-1}=V^{1/3}h^{-1}\), \(\det M=V\) and \(h=(\det M)^{1/3}M^{-1}\). The determinant-free logarithm of M is **minus** the log shape. The paper's area cofactor is \(\mathcal C=(\det g)g^{-1}=VM\) in the same normalized continuum conventions. Determinant removal makes their shapes agree. This is a specific bridge to N.10 in the homogeneous regime.

On an irregular triangulation the symmetric positive matrix measures harmonic transport. Use \(V=N_3a^3/(6\sqrt2)\) for volume and \(g_{\rm proxy}=V^{2/3}h\) for a volume-matched effective metric. The identification of this proxy with the long-distance physical metric is a hypothesis. Record \(\det M/V\) as a diagnostic. A common scalar factor cancels in h. A shear-dependent response need not cancel. Never use \(\det M\) to supply both sides of the stiffness test.

For a single basis valid across a history, set \(A_t=M_t/(\det M_t)^{1/3}\). Then

\[
d_t^2=\sum_{i=1}^3\log^2\lambda_i(A_{t+1},A_t)
=\left\|\log(h_t^{-1/2}h_{t+1}h_t^{-1/2})\right\|_F^2 .
\]

Use a symmetric positive generalized eigenproblem. Inversion reverses log signs. A common integer unimodular basis change acts by congruence and leaves the generalized spectrum invariant. Removing a different modular transformation on each slice can create fictitious motion. For noncommuting matrices subtracting two log matrices gives a different distance. The five components of the relative log in an orthonormal basis are \((L_{11}-L_{22})/\sqrt2,\ (L_{11}+L_{22}-2L_{33})/\sqrt6,\ \sqrt2 L_{12},\sqrt2 L_{13},\sqrt2 L_{23}\). For cross-layer covariance, transport the tangent frames or use one fixed reference with an explicit small-excursion check.

## 4. Code audit and a practical simplification

* [t3_cdt_protocol.py](../../cdt_tt_protocol/t3_cdt_protocol.py), lines 44–67 and 532–590, constructs unit regular tetrahedron stiffness, solves the single-valued harmonic correction and returns energy, normalized energy and the trace-free logarithm. The packing already multiplies off-diagonals by \(\sqrt2\). [fast_moduli_proxy.py](../../cdt_tt_protocol/fast_moduli_proxy.py) averages all physical layers in a checkpoint before computing autocorrelation across checkpoints. That erases the time differences needed here.
* Transported principal-branch markers broke on 12/16 layers by 2,500 sweeps and all 16 at 3,500 in the [L6H1 log](<../../Graviton campaign 2026-12-10/chart_lifetime_evidence/L6H1_marker_health.txt>). The [December reconstruction](<../../Graviton campaign 2026-12-10/chart_from_geometry/RULE_33_RESULTS.txt>) recovered the global classes for the tested webs. Its full finite-wavelength instrument missed four gates at 6,000. Those are distinct issues.
* A zero-mode observable needs **only the winding classes**, with no wrapped coordinate chart, maximum-step cap or choice of phase origin. Reuse the integer classes before wrapping in [rechart.py](<../../Graviton campaign 2026-12-10/chart_from_geometry/rechart.py>). Separate the primitive periodic time class, then restrict the same three spatial columns W to every slice. Verify primitive periods on every slice, including the earlier shortcut for more than 40 distinct windings. Fix a vertex to remove the additive zero mode. For edge incidence B (head minus tail) minimize over vertex values F. Put \(Y=W+BF\), \(D_e=a\,{\rm order}(e)/(12\sqrt2)\), solve \(B^\top D Y=0\), then \(M=Y^\top D Y\). Each regular tetrahedron contributes \(-a/(12\sqrt2)\) off-diagonal to its stiffness. The edge formula agrees with the tetrahedron sum. Use an uncapped weighted solve, even if the original reconstruction used unit weights when selecting a basis. The [recent winding code](<../Spherical wave check/Boundary/winding.py>) already has the weighted correction, up to an overall factor.
* A global basis labels periods. It does not establish a smooth local frame for a passing wave. The benefit is a well-defined comparison of entire slices, even when no global pointwise chart qualifies.
