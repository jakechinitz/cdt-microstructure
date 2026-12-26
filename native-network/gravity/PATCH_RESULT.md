# Tetrahedral relationships and the angular action

25 December 2026 · Research note · [Manuscript source](<../../01 Current Papers/Full/Entropic Scalar EFT.tex>) · [Paired interface proof](PAIRED_INTERFACE.md) · [Angle calculation](PATCH_ANGLES.md) · [Checks](<patch verification/verified.txt>)

## Finding

**There is a constructive weak-field route from connected four-port cells to the paper's gravitational action.** It works on a selected regular history with matched coarse metrics. The new pieces are a full-rank eight-cell interface, its extension to larger face bundles, a local rule for reading the 15 diagonal lengths from ten fields and a treatment of whole channels. The paper supplies the spin sector, angular weight, normalization and target continuum coefficient.

**The decisive microscopic distinction is between an exact channel count and the area a coarse geometry reads.** An exactly sharp count for every hinge cannot realize even this flat Euclidean reference at any scale. Holding the counts fixed while bending the metric gives the wrong quadratic sign. A specific two-sector packet resolves the leading weak-field problem if its mean is the geometric area. The packet prescription and the choice of regular metric histories are extra assumptions.

This result licenses a conditional action calculation. A simulation of a growing universe still requires a choice of admissible changes of history, a causal rule and a measure. No new growth runs were made.

## What the paper already provides

| Manuscript location | Input used here | Limit |
|---|---|---|
| H.9a, paragraphs 1, 2f, 4–6 | Four-port spatial architecture, relative transport, closure, metric shape matching and the angle construction | The diamond cage with skew hexagons differs from the auxiliary simplices. A local rotation alone supplies no lengths. |
| H.12 | Spin-three primitive invariant and the exact 13-state sector for paired cells | The interaction protects a supplied coarse dynamics. |
| N.10 | Six spatial area readings determine the spatial metric | A history needs time and relative registration as well. |
| N.11–N.15 and Q.11a | A count basis, normalized shifts, paired terms and a selected kinetic rule | The identification of a microscopic legal flip with a particular collective coordinate needs a map. |
| Q.11, Q.11b and Q.13 | Per-channel angle factor, half-turn gluing, normalized connected interfaces and a specified CDT realization | The fixed-length CDT realization has its own face counts and history domain. The regular event complex below is a different choice of host. |
| C.8 and Q.11 | The bare conversion between channel area and gravitational strength | The present calculation does not independently measure Newton's constant. |

For example N.10 reads $C_{ii}=r_i^2$ and $C_{ij}=r_{ij,+}^2-(r_i^2+r_j^2)/2$ from the three axes and three bisectors, then $\gamma=\sqrt{\det C}\, C^{-1}$ for a positive definite cofactor matrix. With lapse $N$ and shift $\beta$, one possible completion is
$$ds^2=\sigma N^2 d\tau^2+\gamma_{ij}(dx^i+\beta^i d\tau)(dx^j+\beta^j d\tau).$$
Here $\sigma$ sets the signature. A single spatial slice cannot determine all four additional readings. The alternative below reconstructs the full metric using triangles of a history, including mixed triangles.

## A complete conditional construction

1. **Choose the history and its resolution.** On the four-direction event lattice, use the auxiliary 24 ordered simplices per event cube. Keep one length reading per displacement and endpoint, with four primary directions and eleven composite measurements. The latter consume no extra graph ports. The [angle calculation](PATCH_ANGLES.md) gives a local linear lift and the exact polynomial identities protecting frame and displacement symmetry around flat space. This supplies a concrete alternative to the finite-spacing torsion prescription that failed in [the earlier audit](MIX_AUDIT.md).

2. **Represent each face by a bundle.** The [eight-cell construction](PAIRED_INTERFACE.md) uses only four-port cells and the paired ground sector. A seven by seven minor equals 9218 modulo 10007, proving full rank over the rationals. The construction extends to any nonempty same-parity quadruple of bundle sizes by composing these blocks. In an even sector one face can gain two channels by reconnecting two existing bonds, with four distinct neighbors retained. No new primitive cell or material source is assumed. This is one way to use already available capacity, with the cost of a finite routing reserve.

3. **Keep a shared hinge register.** Each triangle has one count label shared around its entire ring. For each incident tetrahedron use the corresponding four counts in its normalized Q.11b isometry. Choose a unit packet for that sector and glue with its adjoint. Require the invariant space to exist for every retained combination. The strict polygon inequalities of a nondegenerate reference tetrahedron permit bounded rounding errors for sufficiently large bundles. A face count alone leaves shape freedom. This construction selects matched coarse lengths and identical packets across each interface. It does not identify every sharp sector with a classical metric.

4. **Read the metric.** Use the register means to obtain the ten triangle areas of each Euclidean simplex. The Jacobian of their normalized squared values has determinant $-128/27$ at the reference. Invert on the local branch, demand agreement on the six lengths of each shared tetrahedron, then compute the dihedral angles. Alternatively generate matched areas forward from the lift. In real time a single simplex has rank eight here. Ten non-null measurements across a common affine block recover rank ten. These are geometric checks, with no interpretation of a timelike area as an integer Euclidean spectrum.

5. **Sew before summing the counts.** In a fixed sector the interior angular weight is $\exp(b n_h\delta_h)$ with $b=\ln2/(2\pi)$. At a cut keep the register open and use Q.11b's half-turn factors. The sector amplitude at preparation and its adjoint at closure contribute only once. Summing independently at each wedge would define a different action. Retain the volume term and boundary exterior angles when the chosen history requires them. The following checks isolate the closed curvature term.

### The extra area assumption

Let $\mu_h=A_h/A_{\rm ch}$ be the reading of a geometric packet and impose that its mean count equals $\mu_h$. In the even sector take the smallest possible count variance. This fixes the weights uniquely. Put $m=2\lfloor\mu_h/2\rfloor$, $p=(\mu_h-m)/2$. For any allowed even count $n$, $(n-m)(n-m-2)\ge0$. Taking its expectation proves
$$\operatorname{Var}(n)\ge4p(1-p),$$
with equality precisely on the adjacent counts $m,m+2$, of probabilities $1-p,p$. Thus a normalized packet has amplitudes $\sqrt{1-p}$ and $e^{i\phi}\sqrt p$. The angular operator is diagonal so the phase drops out of this matrix element. The dynamics of the phase is unspecified. The amplitudes can be prepared reversibly by a two-state rotation of angle $\arcsin\sqrt p$ in a direct sum of two encoded states. The inverse rotation undoes preparation. This kinematic possibility supplies no physical rotation speed.

Take independent count labels for different closed hinges conditional on the matched coarse geometry, with normalized conditional packets on the incident tetrahedra. Then
$$W_h=(1-p)e^{bm\delta_h}+p e^{b(m+2)\delta_h},$$
$$\log W_h=b\mu_h\delta_h+2b^2p(1-p)\delta_h^2+O(|b\delta_h|^3).$$
This is an exact matrix element and its expansion. The logarithm is linear in the angle inside each sharp sector, in accordance with Q.11. The summed packet has a new correction. At an integer threshold the small-angle bound stays uniform even if the choice of adjacent pair changes. For a genuinely changing geometry off-diagonal dynamics would require more than this diagonal expectation.

Mean-area matching, minimum variance, independent conditional registers and reading angles from the mean geometry are **postulates of this completion**. The whole-history rule alone does not imply them. They use normalized state components and do not count extra routing choices as new histories. A theory insisting on exact metric area separately for every sharp integer label would exclude this construction.

### Why the leading action survives

On the regular metric branch an affine first-order metric field has zero linearized deficit. Constant terms are flat and linear terms are generated by quadratic vertex displacements. In backward differences this follows by using the usual constant linearized Christoffel coefficients as the Hessian of the displacement and correcting its constant metric offset by a linear displacement. The exact lift carries these to vertex motions. Locality then gives $\delta_h^{(1)}=O(q^2 h)$ for smooth waves. Hence the variance correction starts at four derivatives in the quadratic action, while the mean term gives two. This conclusion also holds for bounded short-range count covariances. It need not hold for singular long-range correlations.

Direct differentiation of the discrete angles gives the Einstein quadratic tensor in all 1,000 metric and momentum coefficients, with no fit. The preceding count argument preserves this leading result. Using the paper's convention $\int\sqrt{g}R=2\sum A_h\delta_h$ on the piecewise flat metric, the leading Euclidean curvature term is
$$\frac{I_E}{\hbar}=-\frac{b}{2A_{\rm ch}}\int \sqrt g R\,d^4x,\qquad
\frac{\hbar G_0}{c^3}=\frac{A_{\rm ch}}{4\ln 2}.$$
The reported $G_0/G_*=0.9975\pm0.0010$ enters through C.8. The rank and Hessian calculations neither recalibrate it nor identify $G_0$ with $G_{\rm R}$. The known shift coefficients discussed in [MIX_AUDIT.md](MIX_AUDIT.md) describe this leading smooth action under that note's conventions.

## Two failure tests and one control

**Sharp integer obstruction.** The same flat Euclidean block contains areas $(C/2)\sqrt{2/3}$ and $C/2$, where $C=4\ell^2/3$. Their ratio is irrational. No nonzero common area unit makes both integers. This obstruction is specific to this regulator and reference metric. It leaves the paper's chosen CDT branch intact.

**Frozen-count sign.** For any differentiable matched metric path on the closed Euclidean patch the simplex angle identity gives $\sum A\,\delta'=0$ at every parameter. Write $S=\sum A\delta$. At a flat reference,
$$S''(0)=\sum A'(0)\delta'(0),\qquad
\left(\sum A(0)\delta\right)''_{0}=-\sum A'(0)\delta'(0).$$
Even freezing the exact unrounded reference areas reverses the Hessian. Nearest-integer rounding typically freezes the counts for sufficiently small perturbations at fixed resolution. The small-field and large-count limits need care.

[Direct angle and count evaluation](channel_check.py), $C/A_{\rm ch}=100$, four phase classes, normalized curvature log weight per block, volume term omitted. The entries are second differences at shear amplitude $10^{-8}$.

| How the hinge is read | Response |
|---|---:|
| Continuous metric area | −2.0000000000 |
| Exact reference area kept fixed | +2.0000000000 |
| Nearest even count | +1.9816421264 |
| Independent minimum-variance packet | −1.9929724462 |
| Shared-threshold correlation control | −1.9999999912 |

This is a finite-wavelength shear. The independent-packet difference of $+0.0070275538$ agrees with the variance term. At fixed shear 0.01, as $C/A_{\rm ch}$ goes from 100 to one million, the independent packet's log weight divided by the continuous log weight moves from 0.99679464 to 0.99999971. These are exact finite sums evaluated numerically. They give no growth probability.

For the final control only, one common uniform threshold per ordered mask pair selects upper or lower counts across all translations. The code integrates the sorted threshold intervals exactly up to numerical precision. At flat background count fluctuations are constant across translates for each type. Their contraction with the first-order deficits vanishes because those deficits sum to zero separately for every type on a periodic patch. This explains the control's agreement at quadratic order. It requires global correlations and is excluded from the proposed local prescription.

## A finite change with the same exterior

[local_history.py](local_history.py) builds two actual metric fillings. The first is the regular Euclidean web. For the second set $h_{01}=h_{10}=0.01$ at the origin in event coordinates and zero elsewhere. All four single-link squared lengths remain fixed. The polynomial lift changes 27 composite squared lengths. Enumerate every chain containing one of those edges. This gives 328 simplices across 16 cubes, on 88 vertices at levels $-4$ through $3$. It is a finite region of a history, spanning several ticks.

All simplex Gram matrices are positive definite. All 616 internal tetrahedra match in length by construction. The code checks the six lengths of each of the 408 boundary tetrahedra and finds no change. Exterior simplex metrics are identical. Boundary bending is free to change, so every touched triangle is included. The unchanged exterior wedges cancel when taking the difference from the zero-deficit background. The code also verifies that every affected area has a complete incident ring.

| Reading at amplitude 0.01 | Result |
|---|---:|
| Touched triangles | 1,150 |
| Changed areas | 262 |
| Changed deficits | 962 |
| Both | 238 |
| Changed lower even count | 90 |
| Continuous curvature log weight relative to flat | −0.00181618557 |
| Two-sector curvature log weight relative to flat | −0.00179471115 |
| Change of four-volume in units of $C^2$ | +0.00280051650 |

The packet calculation uses $C/A_{\rm ch}=100$ and the same coarse angles. At amplitude 0.001 the two-sector change in log weight falls to $-0.00001801904$. The full log ratio would also include $-\lambda\Delta V$. This is a prescribed local deformation, with no increase in the number of event sites.

For each changed ring prepare its packet with an orthogonal transformation $U$ consisting of adjacent rotations from a common reference slot. The map between selected packets is $U_{\rm new}U_{\rm old}^{T}$. It acts on the shared register once. Its inverse is the transpose. The largest component error in either direction is $2.23\,10^{-16}$ or less. The code checks all adjacent count combinations for spin closure at each endpoint. The conditional packet encoding of the tetrahedra can be undone before the rotations and reapplied afterward using the normalized isometries. This is an existence construction for the selected states. The numerical check concerns count rotations and metric matching, without contraction of the entire routing network. Intermediate states need not be matched classical metrics. The reverse is the inverse map between the same two fillings. A negative shear is a third filling.

The short [output record](<patch verification/local.txt>) includes the edge list. A weight ratio between fillings is distinct from a transition probability or a unitary matrix element.

## Where the result ends

The previous regular web now has a conditional action one can evaluate directly on a finite patch. In the standard Lorentzian subdivision 24 of 50 hinge types are null. The apparent poles cancel in the assembled normalized Hessian. A second subdivision containing no null triangles gives the same leading tensor. These statements concern the weak-field bulk kernel. Strong-field continuation, a stable causal time step, propagation on an irregular growing web and the physical choice of a history measure remain open.

A four-port rewiring at one interface changes a count. A complete geometric event must transport the changed register around the hinge, preserve neighboring shape matches and allow the inverse. The fixed supply used here can record such a change without adding event sites. The proof does not show how fresh event sites appear. It also does not turn the connected spin-network patch into a literal spatial ball of regular tetrahedra. There is no de Sitter or spontaneous growth claim.

The new example resolves the finite deformation problem on a supplied lattice. For growth the corresponding comparison needs two fillings of a common exterior with **different event counts**, a common causal interpretation and a defined map of the extra registers. A change in metric volume at fixed event count does not answer that question.

## Reproduction

[Plan](PATCH_PLAN.md) · [Angle derivation](PATCH_ANGLES.md) · [Spin proof](PAIRED_INTERFACE.md) · [Stencil](angle_stencil.csv) · [Direct hinges](patch_hinges.csv) · [Full rerun](<patch verification/verified.txt>) · [Signed checks](<patch verification/signed.txt>)

Use a fresh directory with copies of the eight scripts below to keep previous tables intact. The verification used Python 3.13.2, SymPy 1.13.3, NumPy 2.4.6 and mpmath 1.3.0. The second and third commands write the two CSV tables. Reproduction in a separate directory yielded identical hashes for both tables.

~~~text
python -B patch_exact.py
python -B patch_continue.py
python -B patch_angles.py
python -B paired_square.py
python -B patch_bridge.py
python -B channel_check.py
python -B signed_areas.py
python -B local_history.py
~~~
