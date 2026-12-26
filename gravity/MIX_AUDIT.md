# What the three shift coefficients prove

25 December 2026 · Independent algebraic check of [Claude's mix.py](../checks/mix.py) and [consolidation](<../checks/WHERE WE STAND.md>)

[Full paper](<../../01 Current Papers/Full/Entropic Scalar EFT.tex>) · [Exact algebra](mix_exact.py) · [Birth rim and source audit](<../old/first networks, December 2026/Boundary growth 2026-12-25/BIRTH_RIM.md>) · [Claude's 20:20 corrections](../checks/LOG.txt)

Claude's later log agrees that the first route is a long-wave identity and that only the directed flow was exactly conserved. I also confirm spatial rotations suffice within the proposed family. The remaining distinction is whether one holds the connection fixed or transforms it along with the frame.

**Keep the continuum result.** The combination $(1/4,1/2,-1)$ is exact in the stated quadratic calculation. Two elementary rotations suffice to derive its ratios under a precise additional condition. The calculation does not yet take a primitive four-port history, obtain its hinge angles and derive the long-wave action. The new result is a useful dictionary and a test for candidate realizations.

## 1. Separate the inputs

* Q.11, near source lines 19990–20004, assigns $W_h=\exp(bN_h\delta_h)$, with $b=\ln 2/(2\pi)$. On the selected metric continuation, $A_h=A_{\rm ch}N_h$ and $\int R\,dV=2\sum_h A_h\delta_h$. Thus $I_E/\hbar=-b\int R\,dV/(2A_{\rm ch})$ on that host. The action coefficient is already the Einstein coefficient when those metric hypotheses hold.
* For the smooth comparison take an invertible coframe, a flat metric-compatible teleparallel connection, a specified real-time continuation and suitable boundary terms. The known identity is $R_{\rm LC}=-T+$ a divergence, up to sign conventions. See [Krššák et al., equations 143–145](https://arxiv.org/pdf/1810.12932#page=39). This is a change of gravitational variables. Boundary terms matter at cuts and on singular sheets.
* In mix.py the target y is explicitly built from the continuum linearized Einstein tensor G. The calculation generates no hinges, areas, angles, site counts, real-time phases or lattice spacing. The link basis matrix E is invertible. Sampling unrestricted B and q therefore spans the same continuum problem as using Cartesian components. A general four-by-four B supplies all ten metric perturbations through $h=gB+B^Tg$, plus six frame directions. A different nonsingular basis gives the same coefficient ratios.

The reported residual is a good implementation check. The substantive microscopic question is whether the admissible histories actually supply that smooth coframe, its connection, measure and action. In particular a displacement around an open square does not itself give an angular deficit.

## 2. Exact two-rotation proof

Work in an orthonormal frame, lowering the first coframe index with $\eta={\rm diag}(-1,1,1,1)$. Write
$$T_{abc}=q_b B_{ac}-q_c B_{ab},\quad V_b=T^a{}_{ab},\quad
(I_1,I_2,I_3)=(T_{abc}T^{abc},T_{abc}T^{bac},V_bV^b).$$

Take the bulk quadratic form $\alpha I_1+\beta I_2+\gamma I_3$. For this calculation q is the real derivative symbol in mix.py. The integrated action pairs opposite wavevectors. We suppress the common Fourier sign and boundary terms. Hold the inertial connection fixed at zero. Require an arbitrary infinitesimal antisymmetric change in B to drop out of the quadratic bulk action. It changes no metric because $h=B+B^T$ in lowered indices.

Choose a unit spatial wavevector along x. Two spatial rotations already give

| Only nonzero lowered entries | $I_1$ | $I_2$ | $I_3$ | Required condition |
|---|---:|---:|---:|---|
| $B_{yz}=-B_{zy}=1$ | 4 | −2 | 0 | $4\alpha-2\beta=0$ |
| $B_{xy}=-B_{yx}=1$ | 2 | 1 | 1 | $2\alpha+\beta+\gamma=0$ |

Hence $(\alpha,\beta,\gamma)\propto(1,2,-4)$. Setting the normalization of the first invariant to 1/4 gives exactly $1/4,1/2,-1$. The overall sign and strength require the action convention.

Sufficiency is stronger than the two necessary tests. With the derivative convention of mix.py the exact polynomial is
$$\frac14 I_1+\frac12 I_2-I_3=-\frac12 h^{ab}G^{(1)}_{ab}(h,q).$$
The accompanying SymPy check expands this identity with all 16 entries and all four components of q independent. The residual vanishes identically, including the cross terms between metric and frame changes. This verifies the normalization of the algebra in mix.py. In converting to a real Fourier action one must track factors of i, the Einstein–Hilbert prefactor and the divergence separately.

## 3. What H.9a does and does not imply

H.9a paragraph 1 explicitly includes a spatial frame and a link transport $g_{cc'}=R_cU_{cc'}R_{c'}^{-1}$. Changing frame convention and transforming transport consistently is a gauge symmetry. It is distinct from changing B while holding the connection zero.

For example, with $T^a=de^a+\omega^a{}_b\wedge e^b$, the simultaneous transformation $e'=\Lambda e$, $\omega'=\Lambda\omega\Lambda^{-1}-d\Lambda\,\Lambda^{-1}$ gives $T'=\Lambda T$. Each of the three contractions is separately invariant then, so even the first contraction alone passes that covariance test. This is the distinction behind the [covariant formulation](https://arxiv.org/abs/1801.05786) and [the general three-parameter family](https://arxiv.org/pdf/1810.12932#page=50). A spatial SU(2) frame also does not by itself establish the full Lorentzian metric ansatz.

A sufficient extra postulate, if desired, is that **at leading derivative order the bulk geometric action depends only on the metric, with no independent response to local frame orientation when the inertial connection is held fixed**. Equivalently here, the antisymmetric coframe perturbation must decouple in the bulk. Together with the three parity-even metric contractions this yields the proof above. Outside that ansatz, extra preferred directions, other fields, boundary terms and higher derivatives have not been excluded. Under the metric branch of Q.11 this postulate is natural, but then the two arguments share a premise.

## 4. A finite-link counterexample

This is a check on a tempting direct implementation. Claude claims a smooth limit. The following finite-step effect is compatible with that limit.

Use the same tetrahedron E as mix.py with link rows $(1/3,n_a)$. On a regular periodic history put all coframe components at a common site, use the backward link differences $D_a=1-P_a$ from grav2.py, and use their three quadratic contractions as an action density. A real action pairs each complex wave with its conjugate. In Cartesian coordinates the derivative covector for one wave is $d=E^{-1}D$.

Take link shift phases $(-1,-i,1,1)$, hence $D=(2,1+i,0,0)$. Let the lowered Cartesian coframe perturbation be the real part of the wave with complex antisymmetric amplitude
$$B_{zx}=1,\quad B_{xz}=-1,\quad B_{zy}=i,\quad B_{yz}=-i.$$
This is a pure spatial rotation. Its metric perturbation vanishes pointwise. Contraction of a mode with its conjugate gives
$$(I_1,I_2,I_3)=(-27,33/2,9/2),\qquad \tfrac14 I_1+\tfrac12 I_2-I_3=-3.$$
A real-part convention for one sinusoid adds a common factor of one half to the averaged expression. The result is still nonzero on a periodic domain, where a net boundary term cannot explain it.

For the continuous phase family $(z^2,z,1,1)$ with $z=e^{-ix}$ the same expression is
$$\frac{3i(z-1)^3(z+1)}{4z^2}=-12\sin^3(x/2)\cos(x/2).$$
The mismatch is of order $x^3$, subleading relative to a generic second-order kinetic term. This verifies the specific finite-scale failure and why a long-wave identity can survive it. The finite backward difference components generally have different complex phases. Replacing the real covector in a continuum identity by D twice omits the conjugate wave needed by the real quadratic action.

There is a constructive control. Centering all four differences gives a common factor i times a real vector of sines. The continuum polynomial then applies mode by mode with a consistent action sign. This prescription introduces additional zeros at the edges of the frequency zone and changes the causal update. It is a diagnostic, not a proposed replacement. The counterexample tests this particular direct squared-shift action. It does not test a finite Regge action built from actual metric hinges.

## 5. Source and strength

In four spacetime dimensions the Einstein equation with common minimal metric coupling gives $R_{\mu\nu}\propto T_{\mu\nu}-g_{\mu\nu}T/2$ by taking its trace. For stationary pressureless stock in the weak field the same trace reversal gives equal time and spatial metric amplitudes in the usual harmonic solution. No separate half-trace tuning is needed on that branch. The last part of mix.py solves the continuum Einstein operator in harmonic gauge. It still supplies the coupling to a symmetric conserved source. It does not derive how a microscopic turn deposits that source. See [the directed versus symmetric source check](<../old/first networks, December 2026/Boundary growth 2026-12-25/BIRTH_RIM.md>) for the remaining issue in test 67.

The normalization in the current Q.11 text is
$$\frac{\hbar G_0}{c^3}=\frac{A_{\rm ch}}{8\pi b}=\frac{A_{\rm ch}}{4\ln2}.$$
C.8 and Q.11 give $G_0/G_*=0.9975\pm0.0010$ on the stated calibration. Q.11 explicitly distinguishes the bare value from the renormalized coupling. The coefficient-ratio proof has no dimensionful input and provides no additional measurement of G. The extra nullity counts in mix.py are useful diagnostics. A count for a general alternative model still needs its constraints and gauge degrees of freedom identified.

## 6. Suggested research statement

> In the selected smooth metric continuation, the Q.11 angular action has the Einstein normalization. Its quadratic coframe form in the four-link basis has torsion coefficients proportional to (1, 2, −4). Among the three parity-even quadratic torsion contractions, decoupling local antisymmetric coframe perturbations at fixed zero inertial connection selects these ratios. The elementary sheet realizations and their continuum matching remain open.

The shortest further check is a derivation, on one actual finite patch, of its metric hinges, signed angles and measures under a pure frame rotation and a physical shear. A pure frame rotation preserving the metric must leave the metric action unchanged. The shear should have the predicted leading stiffness, including normalization. This is where the geometry of the particular cells can supply evidence beyond the continuum identity.

No simulations were run. The [symbolic calculation](mix_exact.py) uses exact rational expressions and the tetrahedral basis. Run it with Python and SymPy from this directory.
