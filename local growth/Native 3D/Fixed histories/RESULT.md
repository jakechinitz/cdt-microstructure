# Fixed four-dimensional pieces and the first change of neighbors

25 December 2026 · [Short proof and handoff](FOR_CLAUDE.md) · [Initial scope](PLAN.md) · [Numerical checks](numbers_20261225_222622.txt)

**The strict proposal cannot locally unfreeze the regular web.** The obstruction comes from five consecutive ticks, two-sided face gluing, a regular past and four distinct primitive neighbors in each time direction. Fixing lengths by itself is compatible with motion under other rules. I found a fixed-piece exchange under a relaxation of the neighbor condition. Its information transfer passes a limited reversible wave test. No cosmology was run.

## 1. What the paper licenses

I used [the full manuscript](<../../../../01 Current Papers/Full/Entropic Scalar EFT.tex>), in particular H.9a paragraph 4a, H.10, I.2, I.5, Q.11b and the later common-cone discussion. The text explicitly calls the face-wise reading a premise. The equilateral simplicial branch has a fixed spatial edge and two causal simplex types. A five-rank chain simplex with four span-dependent squared lengths is a different host. The same local area rule requires a dictionary here. Small triangle areas have irrational ratios, so one exact common area unit with positive integer counts cannot reproduce all of them. See the earlier [metric and area calculation](../../PATCH_ANGLES.md).

Q.11b lines 20248–20273 sum over history relabeling classes with W, volume fugacities and an inverse symmetry factor 1/C. The host, volume treatment and symmetry factors are choices. Boundary sewing has a matching C. Equal bare W for different histories does not imply equal contribution whenever C or the relevant volumes differ. A Monte Carlo move sequence adds no separate multiplicity. For a finite number of unmarked fixed simplices, fixed boundary conventions and no unconstrained external labels, there are finitely many combinatorial gluings. The unrestricted sum over number of pieces remains another question.

## 2. Independent spike check

[Claude's calculation](<../../../Space from bits 2026-12-25/rule/spike.py>) · [Five rank types at 55 decimal digits](spike_check.py)

The flat Euclidean step Gram is (4/3)I − (2/9)11ᵀ. In a chain simplex, elevate rank k by h perpendicular to the original four dimensions. In intrinsic coordinates this adds h² dλ_k dλ_k to the metric. For the flat barycentric gradient Gram U, the updated entry matrix is U − h² U[:,k]U[k,:]/(1 + h² U[k,k]). The volume ratio is sqrt(1+h²U[k,k]). The five diagonal entries are 9/8, 3/2, 3/2, 3/2, 9/8. There are 24 copies of each type. A triangle containing k gains h² times the opposite squared edge divided by four in its area squared.

With b = 0.04593 as in the supplied script, the local action change is the sum of the new triangle areas times the old minus new dihedral angles, including boundary triangles. All unaffected pieces cancel. My results for a background of 768 event volumes are

| Height | Log weight change at fixed total volume |
| ---: | ---: |
| 2 | 1.017154 |
| 16 | 21.194363 |
| 64 | 81.572473 |
| 1,000 | 546.882203 |
| 10,000 | 1,831.243909 |

Before rescaling the leading coefficient is 1.601570639 h. At fixed total volume the area multiplier is sqrt(768/(763 + Σ sqrt(1+h²U_kk))). The result is asymptotic to **18.436530416 sqrt(h)**. A fixed cosmological volume term cancels. The coefficient inherits the script's area conversion.

One divergent path has zero measure by itself. Here the example extends to the ordinary unconstrained continuous length integral as follows. Pick one original unraised edge to fix scale temporarily. Work in the other squared-length ratios. All Gram entries are polynomials of order at most h². The deformed Gram in each original simplex is a fixed positive matrix plus a positive rank-one update. Its smallest eigenvalue stays bounded away from zero in this chart. Determinants, inverse entries, area factors and their derivatives are bounded by powers of h. The sines in the angle derivatives also have inverse-polynomial lower bounds, from positive Gram minors and the polynomial upper bounds. Therefore boxes of sufficiently small inverse-polynomial radius about the integer heights remain valid and retain a positive multiple of sqrt(h) in the exponent. They are disjoint in an elevated-edge ratio. Restoring fixed volume by a common scale gives just power factors, including the scale Jacobian. Their positive integrals diverge for measures with an inverse-polynomial lower bound there. The argument requires independently variable lengths, this full-support family, and the stated sign. It excludes neither hard shape cutoffs nor support on a constrained lower-dimensional set, extra exponential penalties or cancellations in a real-time sum.

The [Dittrich, Kamiński and Steinhaus paper](https://arxiv.org/abs/1404.5288) concerns local triangulation-invariant measures for **linearized** 4D Regge theory. Its theorem has different hypotheses. Neither argument singles out a particular fixed shape as unique. The earlier classical solver evolved initial data without integrating over free lengths.

## 3. Clocks and a separate gauge calculation

[Clock arithmetic](clock_check.py) · [Earlier wave identity](../../ROOM_AND_VOLUME.md)

In I.2 lines 10991–11018 the product diamond × time has a same-site temporal edge and spatial diamond bonds. Mixed loops are squares, spatial loops hexagons. Leading isotropy gives a_t/d = (4/3) sqrt(1+ρ), hence 4√2/3 for equal transfers. I.5 explicitly calls for rematching another complex. Its quadratic value 1.8736401483 is a separate approximation.

In the event web, the four steps have simultaneous spatial displacement ℓ n_i and time τℓ, with n_i·n_j = −1/3 for different directions. The chosen wave circuit has long-distance speed 1/3 in spatial-step units per tick. Identifying that speed with c = 1 sets τ = 1/3. A chain of m distinct steps has Euclidean squared length in units ℓ²

$$q_m=m(4-m)/3+m^2\tau^2.$$

This gives 10/9, 16/9, 2, 16/9. The 24 orders are congruent. Real-time continuation gives 8/9, 8/9, 0, −16/9. The individual one-tick displacements are spacelike under this interpretation. A microscopic route and the physical front require separate treatment.

If d = ℓ, a single product step takes 4√2 event ticks at that calibration. No integer blocking matches exactly. If one equates both steps and both spatial units, the product equation requires ρ = −15/16, outside the positive heat-time model. This is a real inconsistency of that identification. No contradiction follows between independently defined clocks without a dictionary.

I also tested an explicit alternative. Use just the six equal elementary event plaquettes, with the same quadratic weight for each. Electric area vectors are τ(n_j − n_i), magnetic area vectors n_i × n_j. The outer-product sums are (16/3)τ² I and (16/9)I with vanishing mixed sum. Their bare match needs τ = 1/√3. Equal event plaquettes alone therefore fail the wave-clock match. This is a new diagnostic, not the paper's chosen product action or a measurement of a renormalized photon.

## 4. Smallest exchanges and the rigidity theorem

[Proof](FOR_CLAUDE.md) · [Local enumeration](rigidity.py) · [Output](rigidity_20261225_222324_012667.json)

Use a simple 4D simplicial manifold, no folded or repeated simplices. Ticks are intrinsic vertex labels and every simplex covers five consecutive ticks. Each interior tetrahedron has exactly two incident simplices. For the strict version, the one-tick edges are exactly the four primitive routes in and four out. The induction in the short proof starts with a completed regular past, enough to expose all four-step flags, and no temporal boundary inside the replacement. The word enumeration independently peels 64 possible length-three words to 36 then 24, and 256 length-four words to 108 then 48 then 24. For each of four missing directions, exactly one parent set survives among 220 candidates. The alternatives require seven different parents if merged. Since each parent has four outputs and needs all four labels, they must also agree on the identity of each target. No unexplained new events can appear when every event must have predecessors. Once all links are fixed, repeated directions are excluded, and each exposed facet forces its next simplex. The induction repeats. This excludes any finite local physical change out of this seed under these assumptions, apart from relabeling. Small quotients identifying nearby sites, unrelated initial webs, global sectors without a regular past, or extra types of faces are outside the statement.

### Minimality counted across both sides

Color by tick modulo five. Cancel common simplices of the two fillings. The difference mod 2 is a nonempty closed set of five-tuples, with even counts when any one entry is omitted. Slice by a color. There are at least two nonempty slices, each an even array in one fewer coordinate. Induction gives at least 32 changed simplices total. At equality there are exactly two vertices per color and all 32 choices occur. The support is the boundary of the five-dimensional cross polytope. A single ordinary 4D Pachner flip has only six simplices across both sides and cannot qualify.

[Search](moves.py) · [Certificates](verify.py) · [Table](check_20261225_222117_105118/table.csv) · [Explicit fillings](check_20261225_222117_105118/catalogue.json)

For a 32-support ball exchange anchored on a regular simplex, follow every possible old-side neighbor across a tetrahedron. There is one candidate reflected vertex. Track up to two choices per color. Check the induced old subcomplex, including lower-dimensional intersections with the outside, and allow fresh vertices consistent with consecutive ticks. Both sides have verified shelling orders with no stray lower-dimensional intersections. The 270 rooted cases count clock assignments and placements relative to one marked flag. They are not 270 inequivalent histories. None preserves degree. The count is for connected ball exchanges with unchanged outside and no extra named vertices, at minimal total support. A fresh vertex in such an exchange has at most two neighbors in the previous rank.

| Refill | What is possible |
| --- | --- |
| 1 ↔ 31 | Tick-compatible ball. Creates a local source or sink. |
| 2 ↔ 30 | Can replace the central tetrahedron of a double cone by 15, adding four middle events. New events have one or two neighbors on each side. |
| 6 ↔ 26 | Smallest old side with no fresh event among minimal-support regular refills. Adds at least three primitive links. |
| 10 ↔ 22, 15 ↔ 17, 16 ↔ 16 | Abstract ball pairs with identical one-tick link sets on suitable nonregular boundaries. No regular exterior or fully causal completion is asserted. |

The last row is a warning about the state definition. If the link graph is the entire state, the auxiliary fillings might have to be identified. They cannot simply be counted independently without a physical distinction. See [examples](check_20261225_222117_105118/summary.json). As a weaker independent lower bound before using induction, removing a primitive regular edge requires all 24 incident flags. Two disjoint removals across the same cut are necessary for a nontrivial degree-preserving exchange at fixed events. Projecting away the two endpoint colors leaves sets of 24 triples with overlap at most two by exhaustive translated-star comparison. Each projected triple requires at least four changed flags by even parity. This gives 184 total. **The induction supersedes that bound.** Searching larger ordinary patches under all strict assumptions cannot evade it.

## 5. A conditional escape keeping four amplitudes

[Geometry and routing](channels.py) · [Exact 6 ↔ 26 patch](mixer_20261225_222432_676054.json) · [Spin-preserving circuit](light_bridge.py) · [Periodic tests](repeat.py)

The proposed replacement keeps the same ten vertices and four independent complex channel amplitudes per event. It adds three primitive graph edges. Some events now reach or receive from **five distinct neighbors**. This violates a literal four-neighbor rule. It requires a collective gate across wires from two events. It is a proposed change to the model.

The old side comprises masks 0, 2, 6, 14, 30, 31 in the accompanying coordinates, with bit i choosing the alternate vertex of color i. The new side is the other 26 masks. Both sides have 20 boundary tetrahedra. In the tested 18 rooted six-piece examples with three new links, both the earlier and later parts of each affected vertex link collapse to a point by elementary free-face removals. This checks local time behavior. All simplices have the proposed span lengths. The example adds 20 simplices of volume 0.0427667 each. With the continuous geometric weight and b above, its change in log W is −0.355956 before a volume term or symmetry factors. A fixed four-volume ensemble would need compensation. This number is not a transition probability. The old flat coordinates label the graph. The added edges would not have the required lengths as straight segments in that old flat embedding.

The preliminary two-wire real rotation in channels.py checks support only. The following stronger rule uses three occupied sides of each routing square. Restrict Claude's tetrahedral spin isometry to those three rows W. Its rank is two. A unitary phase on the perpendicular combination gives

$$U=I+(e^{i\phi}-1)[I-W(W^\dagger W)^{-1}W^\dagger].$$

With φ = π/2 the new path has nonzero amplitude. All three old paths remain. U† undoes U and UW = W. In 54 gates the maximum inverse error was 4.45 × 10⁻¹⁶ and the uniform spin error below 2.84 × 10⁻¹⁶. The phase is chosen, not derived. This is a one-particle channel calculation. It does not supply the quantum amplitude for selecting the geometry.

Repeat the example once per periodic spacetime cell. Spatial translations are L times the differences between each of the first three directions and the fourth. After N ticks recenter by (N/4) in all four lattice coordinates. Compute the full unitary period F(k) in the original Bloch chart. At k = 0 the uniform two-spinor plane returns exactly to numerical tolerance. Project i ∂F/∂k divided by N from that plane onto the whole eigenvalue-one subspace. The result agrees with σ/3 to 1.34 × 10⁻¹⁰ at a centered momentum increment of 10⁻⁵, including the test for mixing into other resonant states. The error decreases quadratically with step size in the tested range.

| Spatial period | Ticks | Phase-one dimension before | After |
| ---: | ---: | ---: | ---: |
| 3 | 8 | 52 | 49 |
| 4 | 8 | 44 | 41 |
| 3 | 12 | 60 | 57 |
| 4 | 12 | 4 | 2 |

These are period resonances including folded modes. They are not counts of fundamental species. One passage scatters amplitude outside the uniform spin plane at nonzero momentum. The tested first-order speed uses the old chart. No arbitrary inhomogeneous light cone, speed in a reconstructed curved metric, photon action, many-body unitarity or de Sitter expansion is certified.

## Reproduction

Use Python with NumPy and mpmath in this directory. Run spike_check.py, clock_check.py, rigidity.py, verify.py, channels.py, light_bridge.py and repeat.py with python -B. The certificates are timestamped. The scripts reference no previous run files. No paper or previous simulation has been edited.
