# What survives putting the balance at points

24 December 2026 · Independent review of [POINT_RULE.txt](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/balance%20at%20points/POINT_RULE.txt)

**Keep the six-point law. The proposed vacuum equation still fails on both complete one-pocket lists.** The most promising alternative I found is to derive conditions on the outgoing state from the joining action. The original six points survive, so information can stay there while fourteen new point variables are prepared. I built a finite reversible example and an explicit test where the same idea fails if one freezes the conditions after birth.

[Spatial checks](point_test_checks.txt) · [Four-dimensional checks](point_cap_checks.txt) · [Joining and interference checks](point_mixture_checks.txt) · [Earlier cell test](LOCAL_SIZE_OPERATOR.md)

## 1. Is this the right bend?

Let $t_v$ count true T corners and $m_v$ count M positions. Each T meets three faces, each M meets two and each face identification exchanges T and M. Thus $3t_v=2m_v$, so the total number of cage positions at a point is $h_v=5t_v/2$. The spherical link has $2+t_v/2$ incident edge ends by Euler counting, and the sum of their ring lengths is $3t_v+2m_v=6t_v$. For the equal-length, fixed $\pi/3$ cage angles of H.9a,

$$
q_v=\sum_{e\ni v}(1-\ell_e/6)=2-t_v/2=2-h_v/5,\qquad
b_v=q_v/2,\qquad \sum_v b_v=\#\text{rings}-2N .
$$

The integer is $q_v$. The energy uses $-\beta q_v/2$ to keep the previous $\beta=0.26893$. This factor of two matters.

Splitting each edge deficit equally between endpoints follows if the lapse on an equal-length hinge is linearly interpolated between its endpoints. Each endpoint gets half the integral. This is a natural spatial discretization. Q.11 in the [full paper](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex) gives an angular weight at hinges. The uniform-lapse sum alone cannot distinguish this discretization from the cell sum. The four-dimensional action also needs hinge areas and the angles of the actual filling. The step to an independent equation per point is still an assumption.

**Exact insertion law.** The closed pocket has 20 points with $t=2$ each. Its six cut points are matched bijectively to the original six. Each such point acquires two T corners, so $q$ drops by one. The fourteen other pocket points have $q=+1$. Everything else is unchanged. Thus $(-6+14)/2=4$. This is local even on arbitrarily long rings. It also explains why my earlier cell result and Claude's result can both hold. They localize the very same integrated scalar differently.

I checked the link identities on all points in the four saved geometries, and the face incidences on all 19,956 incident pairs. Each pair shares three original points. I explicitly rebuilt both orders for a pair at a most heavily occupied point in each web, checking the entire equivalence relation on old slots and exact deletion. The all-pairs conclusion follows from the counting law. I did not simulate 19,956 pairs.

An important limitation is visible in the data. A zero at a point can hide large opposing hinge deficits.

| Web | Points with $q=0$ | Of those, incident lengths $(4,4,8,8)$ |
|---|---:|---:|
| Flat 54 | 54 | 0 |
| a5 | 456 | 89 |
| a8 | 406 | 64 |
| g1 | 272 | 238 |

Keep the individual hinge data for shape and ripple tests. Also, when a swap splits or merges equivalence classes, a representative cell corner follows only one descendant. An old point's identity through all swaps requires a transport rule. The next argument avoids picking any such identity.

## 2. The one-exit argument can be replaced

**A maximum-amplitude test.** At fixed size consider the draft's vacuum equation at each point of web $x$,
$$
0=\sum_{y}t_{xy,v}(\psi_x-U_{xy}\psi_y)-(\beta/2)q_v(x)\psi_x .
$$
Each local swap weight is nonnegative and each phase has modulus one. This even allows separate phases at different points. Work in per-web amplitudes before the normalized orbit basis change. If a class has multiplicity $m_x$, divide its normalized coefficient by $\sqrt{m_x}$ to compare per-web amplitudes. The stored reverse multiplicities pass the detailed balance check.

Choose a web where $|\psi_x|$ is largest. Multiply by $\psi_x^*$ and take the real part. Every swap contributes at least
$$
t_{xy,v}|\psi_x|\left(|\psi_x|-|\psi_y|\right)\ge0.
$$
At **any point with $q_v<0$** the bend contributes strictly positively if the maximum is nonzero. The equation cannot hold. The point may be completely different in each web. Arbitrarily many exits and complex phases are allowed. The proof extends to internal vectors with norm-preserving transports by Cauchy–Schwarz.

Claude's [enumerator](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/exact%20small%20webs/en.cpp) stores the largest $h_v$ in every class. A value above 10 suffices. I read the archived rows, checked row degrees, connectivity and reverse multiplicities, and rebuilt the initial pocket geometry for every list.

| Host cells before birth | Listed classes | Smallest value of the largest $h_v$ | Unlisted target IDs |
|---|---:|---:|---:|
| 16 | 10 | 15 | 0 |
| 24 | 331 | 15 | 0 |
| 36 | 9,750 | 15 | 18,034 |
| 54 | 4,481 | 15 | 36,422 |
| 128 | 86 | 15 | 479 |

All 14,658 listed classes have a negative point. The first two lists are closed under the enumerated swaps. The last three have missing targets and cannot settle the untruncated problem. This audits the archives, without independently re-enumerating the class spaces.

**Add one reversible size gateway.** If empty flat has one positive difference link to the inserted sector and no other active terms, the flat row sets $\psi_{\rm flat}=U\psi_{\rm entry}$. That size difference then vanishes at both ends. The proof applies unchanged to the full fixed-size sector with all its swap exits. In this model even a bare flat ket fails at the entry row. This is a missing vacuum solution, not evidence of vacuum stability.

Multiple inequivalent size exits, other kinetic orderings, signed local decompositions, a different measure with non-difference terms, non-normalizable solutions, or different postconditions require a fresh test. A useful screen in a finite variable-size extension is that at a global maximum, each negative point requires $\sum_{\rm size}h_{xy,v}\ge\beta |q_v|/4$ for positive size differences. This follows because each subtracted difference can supply at most $2h_{xy,v}|\psi_x|^2$. A point with no size support fails immediately.

## 3. Are joint hops forced?

**For distinct faces already present, the old obstruction disappears.** Mark a binary slot per such face. Let $n_f$ count occupancy and $L_f=I-X_f$ where $X_f$ flips it. With fixed strength $h_f$ independent of other occupations, the old point operator is
$$
C_v=-\beta q_v^0 I/2+\sum_{f\ni v}(\beta n_f/2-h_f L_f/6).
$$
Every old point uses the same operator for a given slot. Different slots commute. Thus all these old operators commute even for overlapping faces. This establishes more than testing the diagonal losses alone. It does not give a common zero. For one slot the nonconstant block has determinant $-\beta h_f/12$. Adding the bare new-point bend $-\beta n_f/2$ gives a commutator of magnitude $\beta h_f/12$ with an old point.

**A second face can be born inside the first pocket.** In the 54-to-64 example the 19 internal faces include seven with no point on the original seam. I inserted on every one of the 19 faces and searched all two-bond cuts of the resulting 74-cell graph. In every case only the inner ten cells can be the last ordinary pocket. The other cut separates twenty cells. For a disjoint example take the original (0, port 0) and then (55, port 3) to (63, port 1) with map 3021.

In a common enlarged space, with a new point's equation zero before birth, use states empty, outer, outer-plus-inner. Pick one original seam point and one on the disjoint inner face. Their single-hop operators have a commutator from the first to the last state of magnitude $h_1 h_2/36$. There is only one intermediate in this marked channel. Fixed-size swaps cannot change that two-hop entry. Under a strong requirement that a spatial displacement preserve cell count, this implementation fails.

The two orders test has a restricted domain. An equation born at the intermediate step need not act on the initial slice. One can instead transport earlier conditions along the join, as in section 5. This is why I would not infer a compulsory simultaneous double insertion from the nested example.

## 4. Three stationary fillings of the very same pocket boundary

I went ahead with a restricted version of the spacetime calculation. Take the [earlier trial cap](../pocket/cap.py), a cone over the faceted ten-cell sphere. Its boundary has 20 cage points, 20 face centers and 10 cell centers. There are 240 four-simplices. Each has an apex and one tetrahedron of the triangulated boundary. I fixed the intrinsic boundary lengths, varied **all 50 squared distances to the apex**, used Euclidean signature and omitted a cosmological volume term. The dimensionless action below uses areas in units of $d^2$ and angles in turns,
$$
S=\sum_{\rm interior}A_h(1-\sum\theta_h/2\pi)
 +\sum_{\rm boundary}A_h(1/2-\sum\theta_h/2\pi).
$$
For each interior squared length $s_i$, solve $\sum_{h\ni i}\delta_h\,\partial A_h/\partial s_i=0$ with deficits in turns. The boundary term and interior equations are the usual [Regge variational problem, equations 3.1–3.4](https://arxiv.org/pdf/1108.1974#page=12). I located symmetric solutions in three variables and checked the resulting gradients independently on the full 50-variable assembly. All simplex Gram matrices were positive definite. Direct action finite differences agreed within $3.5\,10^{-9}$. The numerical Hessian was nonsingular in each case.

| Trial | Apex distances to point, face center, cell center in $d$ | Bare $S$ | Negative / positive radial Hessian directions | Boundary momentum per original squared cage edge |
|---|---|---:|---:|---:|
| A | 0.85552, 0.82342, 1.19503 | 8.03815 | 20 / 30 | 0.12959 |
| B | 1.24122, 0.67023, 0.82387 | 9.54667 | 29 / 21 | 0.13561 |
| C | 1.23884, 0.74942, 0.39146 | 9.61568 | 44 / 6 | 0.09325 |

These are numerical saddles. I have no uniqueness or exhaustiveness result. The same final point counts and intrinsic lengths allow different outgoing momentum data. A spatial bend table cannot select between them. A test of a full history has to sew these momenta to the neighboring slab or sum the contributing histories with a specified measure. A seam-only subtraction constant at fixed boundary cannot affect the interior equations. The table reports the bare cap, before sewing.

**What the six old points communicate to the fourteen new ones.** As a probe, change boundary squared lengths by $l_{ij}^2\mapsto e^{u_i+u_j}l_{ij}^2$ and differentiate the stationary action after allowing the radial lengths to readjust. This probes length variations of a metric regulator. The native fixed-area model may restrict them. The reduced Hessian is
$$
J=S_{uu}-S_{us}S_{ss}^{-1}S_{su}.
$$
With auxiliary center scales fixed, take the six old seam values $x$ and the fourteen new values $y$. The mixed block $B=J_{xy}$ has rank six in every trial. Its smallest singular values are 0.2151, 0.1452 and 0.1276. All fourteen columns respond. The projected boundary momenta on the twenty points are uniform within each trial and different between trials, 0.46229, 0.72038 and 0.63287.

At linear order the new momenta satisfy
$$
p_y-g_y-J_{yy}y=B^T x.
$$
Knowing $x$ gives fourteen relations. Eliminating $x$ leaves eight independent combinations on the new variables alone. The six old inputs can be recovered from the joint response in this example. If the old face center gets an independent scale as well, rank rises to seven and the count on the fourteen alone falls to seven. These counts depend on the variables retained. They do not count physical gravitons or establish a fundamental number of clocks.

## 5. A reversible joining rule that carries earlier conditions along

The six old values actually survive. Keep them in the output. For one action branch, with $S_*$ its stationary boundary action, the formal generating function gives
$$
p_x^{\rm out}=p_x^{\rm in}+\partial_x S_*,\qquad
p_y^{\rm out}=\partial_y S_* .
$$
The fourteen outgoing conditions $p_{y_i}-\partial_{y_i}S_*=0$ commute because the mixed derivatives agree. They describe which new momenta this preparation supplies. They differ from the draft's local energy constraints. A phase $e^{i S_*}$ formally solves the corresponding first-order equations in units with $\hbar=1$, but a pure phase over unrestricted real $y$ is not normalizable.

**A finite test.** I used the second-order boundary action at each saddle, chose two probe values $\pm0.01$ per point and used $\phi=\ln(2)(d^2/A_{\rm ch}) S_*$. This is an illustrative phase choice using the angular scale. No Lorentzian continuation is derived here. For $M=2^{14}$ define
$$
V|x\rangle=M^{-1/2}\sum_y e^{i\phi(x,y)}|x,y\rangle .
$$
This is an isometry because the old data are retained and the prepared vector at each $x$ has unit norm. Given fourteen blank registers, a uniform preparation followed by a diagonal phase $U$ extends it to a unitary circuit. If $X_j$ flips new bit $j$, the fourteen conditions $(I-U X_j U^\dagger)V=0$ hold together. This construction uses the same phase for all of them. It works for *any* phase, so passing it is a consistency check of the mechanism, not evidence for a particular action.

I checked all 64 old strings and 16,384 new strings per branch. A superposition was recovered by the adjoint within $6\,10^{-17}$. All fourteen residuals were below $1.5\,10^{-16}$. An orthogonal excitation of a new register had reverse projection norm below $3\,10^{-17}$. Arbitrary records acquired afterwards must be retained or exported. A blank register is an explicit resource assumption.

For two initially available faces the diagonal phases compose in either order with uniform independent preparation. For a nested second move, the second phase $U_2$ depends on six first-pocket variables. **Carry a previous condition $C$ to $U_2(C\otimes I)U_2^\dagger$.** Keeping it frozen gave residuals 0.00265–0.00417 on the chosen child string. Transporting it gave residuals below $1.2\,10^{-16}$. This shows how a new relation can change the expression of an earlier condition while preserving its content. It also explains why testing two insertions in a fixed background can miss the important case.

**Many pasts exposes a further choice.** A coherent equal sum $(V_A+V_B+V_C)/\sqrt3$ had norm squared between 2.86769 and 2.87189 depending on the old string. Even a different single overall factor cannot normalize every input. Conditional normalization fixes the finite example but changes relative weights and generally requires a nonuniform preparation. A distinguishable branch record makes the branches orthogonal and changes interference. Neither remedy follows from Q.11 alone. The actual sum needs its measure, phases, choice of saddles and physical inner product. I would use the observed seam dependence as a test of that derivation.

## 6. Labels and momentum

I disagree with the claim that the three spatial conditions have been discharged. H.13 explicitly tests an infinite flat **metric regulator**. Its generator changes edge lengths with a factor $e^{ip\cdot d_e}-1$. Renaming the endpoints of an edge leaves its length unchanged. For a nonconstant displacement the two operations have different effects. Summing over graph isomorphism classes establishes a discrete invariance. A derivation connecting that quotient to the full spatial displacement identity remains necessary.

[Höhn's linearized calculation](https://arxiv.org/abs/1411.5672) gives the four generators for a particular move around a flat simplicial background. [Dittrich and Höhn](https://arxiv.org/abs/1108.1974) show how data introduced by one move can be constrained later. [Bahr and Dittrich](https://arxiv.org/abs/0905.1670) exhibit loss of exact displacement symmetry in curved Regge examples. The first result cannot be assumed for a curved ten-cell insertion. Conversely, these examples do not rule out an emergent symmetry of the native model.

## Verdict and next discriminating test

Keep the point localization and the exact hinge records. Drop the claim that every energy and spatial condition now follows. Try sewing the stationary boundary momenta to an actual allowed neighboring slab, including the six old points and all shared auxiliary geometry. Require cancellation of the internal boundary derivatives, compatible reverse amplitudes and an incoming-state-independent norm in the derived measure. A free, unsewn four-ball does not settle that test. The ontology and the supplied action do not yet prescribe which triangulated fillings are native histories, the volume term, or a physical lapse and phase measure. This is why the calculations do not decide vacuum boiling, ripple speed or the source of unused capacity.

### Reproduction

From this folder run Python with bytecode disabled. Scripts use NumPy, SciPy and the existing independent geometry helpers. They read the archived lists without modifying them.

- [point_test.py](point_test.py) checks the positional identities, actual insertions, nested cuts, operators and archived class counts.
- [point_cap.py](point_cap.py) searches for the three saddles and checks individual radial equations, Hessians and boundary responses.
- [point_join.py](point_join.py) tests finite preparation, reversal, transport and the three-branch sum. [Full output](point_mixture_checks.txt) includes the additional normalization control. [Initial output](point_join_checks.txt) is preserved.
