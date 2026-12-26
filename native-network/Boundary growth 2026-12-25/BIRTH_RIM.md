# The edge of one birth and the field of a mass

25 December 2026 · Sol and Fable · Paper calculation only

[Claude's consolidation](<../Space from bits 2026-12-25/WHERE WE STAND.md>) · [Part 25 and rim notes](<../Space from bits 2026-12-25/LOG.txt>) · [Rim metric](<../Space from bits 2026-12-25/rim.py>) · [Weak-field code](<../Space from bits 2026-12-25/grav2.py>) · [Previous junction argument](ROOM_AND_VOLUME.md) · [Full manuscript](<../../01 Current Papers/Full/Entropic Scalar EFT.tex>)

**Verdict.** With the copied-sheet metric used in rim.py, the edge of a birth fails the tidal-field comparison. More generally, no choice of four sheet thicknesses in that metric can produce the stationary weak field of isolated ordinary stock. The obstruction survives changes to the speed, sign, shape and superposition of the sheets at linear order. It does not apply to the general symmetric ten-component perturbation in grav2.py.

## 1. Which holonomy does the web supply?

Use $\tau=ct$, $c=1/3$ in link-length and tick units, and $\eta={\rm diag}(-1,1,1,1)$. A link of family a has vector $E_a=(1/3,n_a)$, where $n_a$ are the four sign triples in rule.py divided by $\sqrt3$. Thus $g_{aa}=8/9$, $g_{ab}=-4/9$ for distinct families. Write $X=\sum_a E_a y^a$. The inverse is $y^a=3(\tau+n_a\cdot x)/4$.

In the earlier junction example the two paths from c to y are $c\to a\to x\to y$ using q,p,p and $c\to b\to y$ using p,q. Follow the first and reverse the second. Assigning the regular link vectors leaves a net $E_p$ around that five-edge loop. This is a single extra link across the cut. For a contour linking the common rim of two families p and q, the oriented net is instead
$$b_{pq}=E_q-E_p,\qquad b_{pq}^0=0,\quad b_{pq}^2=8/3.$$
The sign reverses with the contour orientation. These are different contours. Neither count specifies parallel transport of a vector.

Keeping the labelled frame parallel across links gives an identity linear holonomy with a translation in the developed loop. In this connection the signal is a dislocation, represented by torsion flux. A missing square alone does not even fix that connection. Compare [Carroll §3 on curvature and commutators](https://arxiv.org/pdf/gr-qc/9712019#page=83) and [the translation versus rotation distinction in defect geometry](https://home.iitk.ac.in/~ag/papers/RoychowdhuryGupta16.pdf#page=8). A path displacement affects scalar samples. A Lorentz transformation about a closed loop acts on vectors at a common event.

The paper already distinguishes these data. H.9a paragraph 1, near lines 7385–7394, includes an independent spatial transport $U_{cc'}$. Its loop product can be nontrivial with a closed base loop. It does not by itself specify the four-dimensional Lorentz connection at this junction. Requiring consistent updates does not require zero curvature. I leave the noncommuting shifts intact.

## 2. Give the birth the metric proposed in rim.py

Take a first-order sheet displacement of strength $\epsilon$ and use the Levi-Civita connection of its induced metric. This is a second geometric interpretation of the same cut, distinct from transporting a fixed labelled frame. Let
$$a_{\rho\nu}=g_{\rho\nu}\phi_\nu\quad\text{(no sum on }\nu\text{)},\qquad h_{\rho\nu}=a_{\rho\nu}+a_{\nu\rho}.$$
The background metric g in link coordinates is constant. Define
$$F_{\rho,\mu\nu}=\partial_\mu a_{\rho\nu}-\partial_\nu a_{\rho\mu}.$$
Direct substitution in the [linearized Riemann formula](https://arxiv.org/pdf/gr-qc/9712019) gives the entire tensor
$$R^{(1)}_{\rho\sigma\mu\nu}=\tfrac12\left(\partial_\sigma F_{\rho,\mu\nu}-\partial_\rho F_{\sigma,\mu\nu}+\partial_\nu F_{\mu,\rho\sigma}-\partial_\mu F_{\nu,\rho\sigma}\right).$$
This sign convention gives $R_{0i0j}=-\partial_i\partial_j U$ for a stationary perturbation $h_{00}=2U$. A full sheet depending only on its own coordinate gives $F=0$. It is locally a coordinate stretching.

For a birth at the origin, idealize the four half-sheets by
$$\phi_p=\epsilon\,\delta(y^p)\prod_{j\ne p}\Theta(y^j).$$
These distributions represent a thin-layer continuum approximation. One can first smooth the profiles and keep only linear terms. A literal one-link jump is not assumed infinitesimal at the lattice scale.

For distinct p,q and remaining families r,s the result is
$$F_{\rho,pq}=\epsilon(g_{\rho q}-g_{\rho p})\,\delta(y^p)\delta(y^q)\Theta(y^r)\Theta(y^s).$$
Thus the integrated translation has precisely the proposed $E_q-E_p$ direction. In the interior of this rim, the two-form in its normal plane gives
$$\boxed{R^{(1)}_{pqpq}=-\frac{4\epsilon}{3}(\partial_p+\partial_q)\!\left[\delta(y^p)\delta(y^q)\right].}$$
At the ends, the general formula also differentiates the step functions. The metric interpretation really does give curvature. Its support is on the rim and its intersections. Across the open rim this is a derivative of a delta function, whose integral over the normal plane against a locally constant test function vanishes. One cannot read an Einstein curvature angle directly from the net displacement.

## 3. Compare with the retarded field

At a regular point of the rim $X=uE_r+vE_s$ with $u,v\ge0$. The induced two-metric has determinant $16/27$ and both eigenvalues positive. At $t=u+v>0$ and radius R,
$$R^2=t^2-\tfrac83uv,\qquad \sqrt3\le R/(ct)\le3.$$
So even its slowest part lies outside the continuum light cone. A face of the tetrahedral front can touch the light sphere. Its edges cannot. This compares the regular background in the weak-field limit. An arbitrarily small metric perturbation cannot close this finite speed gap.

The scalar room perturbation alone does not fix a Riemann tensor. For comparison take the weak, isotropic, stationary-stock field used in the clock and spatial-stretch check. Behind the signal front use $h_{00}=2U$, $h_{ij}=2U\delta_{ij}$, $h_{0i}=0$, $U=m/R$, $m=GM/c^2$. For an ideal switched profile multiply U by $\Theta(\tau-R)$. The startup front would also need a specified conserved preparation. Away from that front and the source,
$$R_{0i0j}^{(1)}=-\partial_i\partial_j U-\delta_{ij}\partial_\tau^2 U
=\frac m{R^3}(\delta_{ij}-3\hat x_i\hat x_j)\quad(0<R<\tau).$$
The radial and two transverse eigenvalues are $(-2,1,1)m/R^3$. The trace vanishes in the exterior vacuum and the tidal field persists there. The ideal retarded signal is zero outside the cone. A pulse instead of persistent stock also has no support on the spacelike rim in the continuum retarded problem. At finite spacing Claude's scalar stencil has tails. The comparison here concerns the long-wave metric it aims to reproduce.

**The mismatch is invariant at linear order.** In an open region behind the front, off the stock, the rim metric has zero Riemann while the stock solution has nonzero tidal eigenvalues. At the spacelike rim the two supports are reversed. Neither a gauge transformation nor a normalization fixes this. This conclusion does not depend on interpreting the total energy of a compact perturbation.

## 4. Can another arrangement of those sheets work?

Here is a constraint on the whole proposed class $h_{ab}=g_{ab}(\phi_a+\phi_b)$, with arbitrary functions $\phi_a$. Keep the four background directions of the same regular web. Set
$$A=\tfrac14\sum_a\phi_a,\qquad v_i=\tfrac14\sum_a n_{ai}\phi_a.$$
Transform the metric perturbation to $(\tau,x,y,z)$ using the inverse given in section 1. The sign triples of the tetrahedron give
$$h_{00}=-2A,\qquad h_{xx}=h_{yy}=h_{zz}=2A,\qquad h_{0i}=2v_i,\qquad h_{yz}=2\sqrt3\,v_x$$
with cyclic partners. These equalities use $n_{ai}^2=1/3$ and $n_{ay}n_{az}=n_{ax}/\sqrt3$. They apply to all linear combinations, including signed sheet changes.

**Static source obstruction.** For any static Fourier component with $\mathbf k=(k,0,0)$, $k\ne0$, the linearized Einstein tensor satisfies
$$G^{(1)}_{00}+G^{(1)}_{yy}=\tfrac12 k^2(h_{00}+h_{yy})=0$$
for every thickness-only configuration. The trace terms cancel and all 0 and y derivatives vanish. Einstein's equation instead requires $8\pi G(T_{00}+T_{yy})/c^4$. For ordinary stationary stock, $T_{yy}$ is negligible and the mass density has nonzero long-wave Fourier components. The contradiction applies even if every off-diagonal component allowed by the sheets is used. For a stationary isolated conserved stress with sufficient falloff, the integrated spatial stress vanishes by integrating $\partial_i(yT^{iy})$, while total energy is nonzero. The obstruction therefore persists near zero wave number for ordinary isolated sources.

Equivalently, in a stationary comparison $h_{00}+h_{yy}$ is unchanged by infinitesimal gauge shifts for that Fourier mode. The argument is about the field equations, not a preference between coordinate descriptions. Moving the rims, changing the number of sheets or adding positive and negative copies inside this ansatz cannot solve it. It assumes a weak perturbation on the fixed four background directions with a regular stationary limit. A separate source of metric response, tilting the frame, a nonlocal projection or nonlinear averaging would change the ansatz.

**Wave cross-check.** For a continuum vacuum null wave along x, the plus amplitude $h_{yy}-h_{zz}$ vanishes identically. The vacuum Einstein trace at null wavevector requires $h_{\mu\nu}k^\mu k^\nu=0$. Since $h_{00}+h_{xx}=0$, this forces $h_{0x}=0$, hence $h_{yz}=0$ as well. So neither transverse polarization along this axis is carried by changing the four thicknesses alone. This is consistent with two polarizations in the larger ten-component system. The two state spaces differ.

## 5. Smallest static escape already in the paper

Allow the local clock to respond separately from spatial scale. In the static isotropic sector of N.11, near lines 15745–15752, the manuscript uses $ds^2=-N^2d\tau^2+W^2d\mathbf x^2$ and $N=\sqrt{1-s/S_\infty}$. A common thickness A gives $N=W=1+A$ at linear order. A positive A would speed the clock up. Keep the spatial part and allow $N=1+A+\ell$. The required stationary weak field then has
$$W=1+A,\qquad N=1-A,\qquad \ell=-2A,\qquad s/S_\infty=2A,\qquad u=3A.$$
Here u is fractional extra spatial volume. In link coordinates the additional metric term is $-2\ell/9$ in every entry. One extra clock response suffices for the static sign. This does not derive the value of A from stock, supply tensor shear, or propagate newly created cells causally. Adding the clock only on the old spacelike rim still leaves the support problem. Keep the clock and spatial deformation separate in any candidate weak-field birth rule.

## 6. Two qualifications before using test 67 in a paper

**Wave counting.** For any nonzero complex null difference covector D, the map $H^{ab}\mapsto D_a H^{ab}$ on the ten symmetric components has rank four. For example choose a vector w with $D_aw^a=1$ and use $H=w\otimes v+v\otimes w-(D\cdot v)w\otimes w$ to reach any v. Residual gauge variations $D^a\xi^b+D^b\xi^a-g^{ab}(D\cdot\xi)$ are in the kernel and have rank four. A vanishing variation first gives $D\cdot\xi=0$ by tracing and then $\xi=0$ by contracting with w. This proves $10-4-4=2$ algebraically for nonzero on-shell symbols. The zero covector is exceptional. Mode count alone does not establish undamped propagation or positive physical norm at every lattice wavelength.

**The field tested for conservation differs from the metric source.** In [conserve.py](<../Space from bits 2026-12-25/conserve.py>) and part (b) of grav2.py, near-end booking makes the first-index divergence of $J^{ab}=L^a p^b$ telescope after accounting for startup. Here L is the one-hot outgoing link current. This is a valid improvement over my earlier density-only source. In parts (c,d) the code explicitly takes the symmetric part. The earlier residual does not cover that operation.

A counterexample occurs before the breakup. Take the resting segment with $p^a=P/4$ for all four link indices. At an ordinary turn with incoming link 0 and outgoing link 1, only the previous occupied site contributes to the incoming sum. For $D_a=1-P_a$,
$$D_aJ^{ab}=0,\qquad D_aJ^{ba}=P\,\delta^b_1-(P/4)\delta^b_0.$$
Thus the symmetric part has divergence $P/2$ in component 1. This is a local source identity for the rest path in the code. It is independent of the initial impulse subtraction and does not assert a particular numerical error in the far field. A trace-reversed metric in harmonic gauge needs a conserved symmetric source. The reported precision belongs to the directed current with the initial pulse accounted for. A symmetric conserved deposition or a derivation of the missing stress would be needed to transfer the claim to the metric.

## 7. Cross-check against Claude's new slip matrix

The later [sheets.py](<../Space from bits 2026-12-25/sheets.py>) allows a general coframe perturbation B with $h=gB+B^Tg$. The following calculation makes contact with section 5 without fitting a source. In the link basis, write J for the matrix of ones. The time projector is $P_t=J/4$ and the spatial projector is $P_s=I-J/4$. A common spatial scale perturbation A and clock perturbation n are
$$B=A P_s+nP_t=A I+(n-A)J/4.$$
Even expansion in conformal time gives $n=A$, hence $B=AI$. For the stationary weak field put $n=-A$. This yields
$$\boxed{B=A(I-J/2).}$$
This is exactly Claude's matrix. Each diagonal entry is $+A/2$, and all twelve off-diagonal entries are $-A/2$. The stationary solution requires just one linked pattern of slips. The general tensor response has more degrees of freedom. The normalized matrix $I-J/2$ is an orthogonal reflection, but the actual perturbed coframe is $I+B$. Orthogonality of the pattern alone says nothing about unitarity of an update.

For a general small B in this fixed slicing, the first-order fractional changes are
$$\delta\ln V_4={\rm tr}B,\quad \delta\ln N=\tfrac14\mathbf1^TB\mathbf1,\quad\delta\ln V_3={\rm tr}B-\tfrac14\mathbf1^TB\mathbf1.$$
An individual slip $B^a{}_b=\epsilon$ with $a\ne b$ has zero four-volume change, clock change $+\epsilon/4$, and spatial volume change $-\epsilon/4$. In the mass pattern the diagonal pieces alone supply $3A/2$ of spatial expansion. The slips supply the other $3A/2$. Together the clock changes by $-A$, spatial volume by $3A$ and four-volume by $2A$. These are metric volume elements. The determinant calculation does not count new primitive sites.

The map from 16 B entries onto 10 metric components is surjective for invertible g, since $B=g^{-1}h/2$ works for every symmetric h. Six frame directions are redundant at this order. Reproducing the two tensor modes with this enlarged representation is therefore a consistency check. It leaves the microscopic rule selecting B open. The angular result in Q.11 uses a metric hinge and an angle. The five-link translation alone provides neither an area-angle prescription for the new hinge nor a Lorentz transport. Those are required before assigning it that weight.

**Consolidation decision.** Retain the regular operator identity and qualified polarization count. Keep the measured clock and moving-field comparisons as numerical diagnostics. Close the four-thickness-only route to a stationary mass field under the assumptions above. Keep the independent clock and shear components as candidates. No simulations were run for this note.
