# Does gravity change by the same amount at a boundary and in the bulk?

29 December 2026 | [Plan](PLAN.md) · [Catalogue check](seam.py) · [Counts](seam.json) · [Independent incidence check](joint.py)

**Conditional yes for the gravitational boundary term. Open for the entropy of a cut.** On any scale where the action has the paper's Einstein form, the metric has the usual fixed-boundary variation, and no extra term supplies a boundary derivative, the gravitational boundary and bulk terms must have the same Newton constant. A separate identification is required to measure that constant by counting channels at a cut. H.10 and Q.12 require this identification of a successful model. Q.11 explicitly leaves the renormalized step open.

The existing profile estimate was known. No measured gravity, widths, fitted coefficients, simulation histories or acceptance limits enter the calculations. The existing scores stand. Units are \(c=\hbar=k_B=1\).

## 1. What the paper already fixes

References use the [full source](../../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex), with line numbers as read on 29 December.

* Q.11, lines 19812–19888 and 19988–20024. One channel has angular tensor \(K(\theta)=e^{-b\theta}I_2\), \(b=\ln2/(2\pi)\). The same tensor gives the hinge weight and fixed-area replica trace. Thus \(G_0=A_{\rm ch}/(4\ln2)\).
* Q.11b, lines 20206–20268. Each specified encoded triangulation has the same gravitational coefficient on its interior deficits and exterior turns. The isometry transports the specified operators. Equality to sums of fine volume operators is open. Summing over other triangulations is another operation.
* N.7, lines 14778–14794, fixes the gravitational surface term for a metric held fixed at a stretched boundary. F.5, lines 5976–6024, counts entropy conditional on cut geometry. The first boundary is three-dimensional in spacetime. The entropy surface is two-dimensional.
* H.10, line 8905, and Q.12, lines 20292 and 20318, require common renormalized static-source, bulk and cut normalization. Matching the absolute \(G_*\) is a further test.

## 2. A finite gluing test

Allow coefficients \(b_I\) for an interior deficit and \(b_E\) for an exterior turn in the log weight, both per channel. When two regions join across a common marked triangulation \(g\), each hinge obeys
\[
 \psi_L+\psi_R=(\pi-\Theta_L)+(\pi-\Theta_R)=\delta.
\]
The ratio of the direct weight of the joined geometry to the product of the two open weights contains
\[
 \exp\left[(b_I-b_E)\sum_{h\subset g} N_h(\psi_{L,h}+\psi_{R,h})\right].
\]
If this expression varies with a filling, an intrinsic seam factor such as \(C(g)\) cannot absorb it for individual histories. This assumes a common angle and area assignment and sewing with only intrinsic seam data. Other terms must either add across the seam or depend only on its intrinsic geometry.

### Does summing over fillings remove the difference?

In a small exact example the difference survives. The catalogue is the marked staircase family and its specified neighbours in [slab_classes.py](../../../CDT%20angular%20normalization%202026-12-12/slab_classes.py). It contains 7,968 slabs in eight groups. Each group holds fixed both marked boundaries and the unoriented counts \(P=N_{41},Q=N_{32}\). I counted all triangle types and incident simplex angles a second way in joint.py. The total interior weighted deficit, the **sum** of the two exterior turns, and the four-volume are constant within a group. Thus every filling within each group has the same open geometric weight even with different \(b_I,b_E\).

Hold the left slab fixed. The right slab starts on the identical five-tetrahedron slice 0 with ten spatial triangles, one channel per triangle. Its far end is either 0 or the refined slice 1. Write \(m\) for the number of simplices with three vertices on the lower slice and two above it. Its lower exterior turn is
\[
 \Psi=10\pi-20\theta_{41}-m\theta_{32}.
\]

| Ends | P | Q | m = 5 | m = 6 | m = 7 |
|---|---:|---:|---:|---:|---:|
| 00 | 10 | 10 | 120 | 0 | 0 |
| 00 | 10 | 12 | 600 | 600 | 600 |
| 01 | 13 | 12 | 672 | 600 | 600 |

Divide each joined sum by its open product, cancel factors common to the two ratios, and put \(x=\exp[-(b_I-b_E)\theta_{32}]\). The remaining factors in the two \(Q=12\) rows are
\[
 F_{00}=(1+x+x^2)/3,\qquad
 F_{01}=(672+600x+600x^2)/1872.
\]
Their difference \(F_{01}-F_{00}\) is **\((1-x)(x+2)/78\)**. For a real Euclidean weight \(x>0\), equality requires \(x=1\). Every nondegenerate example has \(\theta_{32}>0\), so **\(b_I=b_E\)**. Keeping both ends 00 and comparing \(Q=10,12\) gives the same roots. This tests sewing with these marked restrictions retained. The restricted classes cover only part of the full unmarked sum.

For 00 and \(Q=12\), the variance of \(\Psi\) is exactly \(2\theta_{32}^2/3\). At \(r=5\) this is 0.035875 radians squared. The code computes dihedral angles from the inverse edge Gram matrix with \(\alpha=(1+3r^2)/4\), checking the regular simplex at \(r=1\). The proof uses only the positivity of the angle. In each of the 7,968 slabs the four spatial faces of a marked end tetrahedron define a four-channel cut. Its conditional second replica factor is \(1/16\) by Q.11. The code checks incidence and applies that identity. It does not simulate a replica geometry.

The counts rule out hiding a coefficient difference by normalizing each seam in this model. Neither effective coefficient has been measured.

## 3. Independent continuum check

Write the leading Euclidean action as
\[
 I=-B\int\sqrt g R-D\int_{\partial}\sqrt h K+\cdots,\qquad
 B=1/(16\pi G_{\rm bulk}),\quad D=1/(8\pi G_{\rm GHY}).
\]
Use a collar \(ds^2=du^2+a(u)^2 d{\bf x}^2\) with flat unit coordinate three-volume. Fix endpoint values of \(a\) and vary their slopes. With outward normals,
\[
 \int\sqrt g R=-6[a^2a']+6\int a(a')^2du,\qquad
 \int_{\partial}\sqrt h K=3[a^2a'].
\]
The boundary variation contains \(3(2B-D)[a^2\delta a']\). In the absence of another such term this forces \(D=2B\). If these conditions hold at every blocking scale, the changes obey \(\Delta D=2\Delta B\) and \(G_{\rm GHY}=G_{\rm bulk}\) throughout. If only the long-distance action meets them, the conclusion applies only there. The common value is free in this argument.

### How the argument can fail during blocking

Q.11b sews with the full intermediate geometry. If a coarse label hides several fine states \(g\), take the normalized positive sewing measure conditional on that label. For fixed outside data,
\[
 \langle T_L(g)T_R(g)\rangle
 =\langle T_L\rangle\langle T_R\rangle+
 {\rm Cov}(T_L,T_R).
\]
If the covariance relative to the product varies with outside data, a single intrinsic factor fails. Reflection-related real amplitudes give a variance, strictly positive whenever the amplitudes differ. The exact fine sewing identity alone supplies no theorem that the blocked action closes in the same form. [Jacobson and Satz](https://arxiv.org/abs/1308.2746) show how boundary conditions affect this balance when integrating out quantum fields. That example provides context only.

## 4. What a fixed channel count measures

Multiplying every member of a sum at fixed \(N\) by the same replica insertion gives
\[
 Z^{\rm insert}(n)/Z(1)=2^{(1-n)N}.
\]
The conditional capacity entropy stays \(N\ln2\) through any such sum. If the coarse label allows different \(N\), the corresponding insertion has first log derivative \(-\ln2\langle N\rangle\) at 1 and second derivative \((\ln2)^2{\rm Var}(N)\). These are exact source identities for unchanged fillings.

A physical replica experiment can alter the domain, the state and the metric. At fixed \(N\), define the residual factor by \(Z_n/Z_1^n=2^{(1-n)N}X_n\). If differentiable at one, its full replica entropy is \(N\ln2-\partial_n\ln X_n|_1\). F.5 specifies conditional capacity entropy. Adding geometry entropy to that definition would change the observable.

On a smooth low-curvature branch with a common metric, the leading cone identity is
\(\int R_n=n\int R_1+4\pi(1-n)A\) to first order, with volume measures understood. See [Fursaev and Solodukhin](https://arxiv.org/abs/hep-th/9501127). The Einstein term gives \(A/(4G_{\rm bulk})\). A surviving additional action \((n-1)\sigma A\) at a defect would give \(1/G_{\rm replica}=1/G_{\rm bulk}+4\sigma\). This illustrates what a proof has to exclude. The paper supplies no adjustable defect price. The usual fixed-period ensemble also lacks the capped thermal geometry of F.5.

**Sharp consequence.** If the physical cut retains the complete fixed-channel entropy, its measured area remains exactly \(N A_{\rm ch}\), and its coefficient equals the gravitational one, then \(G_{\rm bulk}=G_0\) in that regime. A common shift away from \(G_0\) requires an independently demonstrated change in the mapping to measured area or entropy, or a failure of another identification.

## 5. A prediction that can be checked without fitting the discrepancy

J.11, lines 13682–13712, gives \(R_{\rm prof}=0.076503\,\widetilde s_0^{4/3}/k_1\) in the nominal metric. This estimates a volume-mode coefficient. Define \(u_A=A_{\rm physical}/(NA_{\rm ch})\), \(u_S=S_{\rm physical}/(N\ln2)\), and \(u_V=V_3^{\rm physical}/V_3^{\rm nominal}\). If the profile reduction is valid with a common spatial ruler and the same relative time calibration,
\[
 G_{\rm cut}/G_0=u_A/u_S,\qquad
 G_{\rm vol}^{\rm physical}/G_0=u_V^{2/3}R_{\rm prof}.
\]
Equality therefore predicts
\[
 \boxed{R_{\rm prof}=\frac{u_A}{u_S u_V^{2/3}}.}
\]
A common length rescaling gives \(u_A=\ell^2,u_V=\ell^3\) and cancels. For the paper's complete conditional entropy \(u_S=1\). The prediction is then the ratio of the area calibration to the two-thirds power of the volume calibration. The coherent maximal-fusion correction in Q.11 already restores the additive area. Applying it again as a freely chosen correction would double count it.

**Next discriminating measurement.** Fix the family of surfaces, distance probe and matching volumes before examining gravity. Calibrate the area of the same surface independently of its channel count, for example from the radial derivative of volume for regular geodesic spheres using an independently calibrated proper radial ruler. Compare that area with \(NA_{\rm ch}\) on those very spheres, in spatial volume units. Check resolution, orientation and scale dependence on known geometries first. Compare the resulting prediction with a held-out volume measurement. A shortest cut between terminals need not be that same surface. Until the measurement exists, the ratio above is a consistency condition only. A direct static-source check of J.13 would still be needed to establish force gravity.

Reproduce the finite test from this directory with `python -B seam.py` and `python -B joint.py`. The first prints the counts in [seam.json](seam.json). The second compares those saved counts to an independent incidence reconstruction and checks both polynomial differences as rational numbers.
