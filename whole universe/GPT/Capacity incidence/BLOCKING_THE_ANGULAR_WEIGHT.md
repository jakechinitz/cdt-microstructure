# Does grouping cells change the asymmetry coefficient?

Paper calculation for Jake and Claude. No simulation, phase boundary, fitted target or earlier large-volume outcome enters the choice of maps. The two families below are restricted exact sums with a specified coarse skeleton. They do not enumerate the full theory.

## 1. What the present paper fixes

The regulator has a fixed microscopic area scale and a particular encoding of coarser interfaces. Those are compatible.

* C.8 (full source lines 5213–5237) counts two labels per site on average after sharing. One layer of N spatial sites contains N/2 four-label renewal records on the balanced reading. The site volume is v_ev/(2L_*), the corresponding regular spatial edge is about 2.53 L_* and the spatial face has one channel. A tetrahedral site, a renewal and a four-simplex are distinct objects.
* For example, on an ordinary closed sliced geometry there are N₄₁/2 spatial tetrahedra summed over slices. Identifying every slice interval with one native tick and each tetrahedron with one site would give N₄₁/4 records. These are extra identifications. Even this hypothetical count differs from N₄₁ + N₃₂. J.10–J.12 keep the conversion open, and the slab volume clock depends on composition.
* The maximal-fusion result (4224–4249, 4310–4326, 7467–7484 and Q.6, 19188–19232) takes m aligned spin-three facets to spin 3m with additive physical area m A_ch. The theorem fixes the coherent face map. It explicitly leaves open the summation over fluctuating four-dimensional interiors. See also line 8364.
* Q.11b (20115–20259) constructs particular encoded tetrahedral interfaces at one spatial and three mixed channels. A four-cell chain and a six-cell cycle are normalized maps. The paper cautions that the cycle need not be a geometric tetrahedral ball and the block volume need not be the sum of unmodified fine volumes. No marginalization of the equal-length ensemble to that construction is proved.
* J.9, J.12 and J.14 distinguish a volume ladder from a change of resolution. The large runs keep the same interface, spatial area and couplings. Increasing N₄₁ is allowed at fixed bare parameters even if the interface is composite. A running effective coupling would be defined by changing the observation scale. There is no rule Δ = Δ(total size) from these premises.

## 2. Definitions and domain

Use the layered, closed S³ × S¹ sector with unit bulk inverse symmetry counting and the usual division by residual automorphisms. In the following formulas absorb the symmetry division into the history measure, writing only the action weight. Use

    n = N₀,    A = N₄₁ (both orientations),    B = N₃₂ (both orientations),    M = A+B.
    log W = K n − μ M − Δ A,     K = κ₀+6Δ,     μ = κ₄+Δ.

Here μ is the full coefficient of M in this convention. No particular critical or fitted value is used. For r = 1, K = ln 4 and Δ = 0 by J.10. The linear coefficient μ includes the curvature contribution per simplex and any common volume fugacity. The fixed-count version below eliminates it entirely.

This restriction is important. The general unsliced one-channel model includes other simplex types and may have triangles with nonzero clock circulation. It then lacks the two global counts used here. Making that entire model flow into a sliced ensemble would require a further map, or a proof that nonlayered configurations decouple.

An exact blocking prescription needs a kernel P_b(C|F) normalized over coarse outcomes C for each fine history F. With symmetry orders g, the blocked weight is defined by

    W_b(C)/g(C) = Σ_F P_b(C|F) W₁(F)/g(F).

Logarithms of these sums need not close on n, A and M. If one fits a two-coupling action one must specify the projection and check its residuals. A term depending on arrangements at identical counts cannot be represented by changing κ₀ or Δ. Q.11b also gives an exact time-only operation by sewing b slabs, or raising the symmetrized transfer matrix to power b. This keeps the spatial boundary resolution fixed and does not define a spatial blocking map.

For the explicit examples, work relative to a fixed coarse triangulation with its vertices ordered consistently on shared faces. Keep the refinement skeleton as blocking data and forget the added interior vertices when coarse-graining. Independently choose refinements on the allowed sites, never an ordering of those choices. Counts are relative to the skeleton fixed pointwise. With a remaining coarse symmetry group, summing over subsets divided by the group order equals the orbit sum with inverse stabilizers. The construction is a deterministic projection on this hierarchical domain. It is not a proof of unique decoding of arbitrary unmarked fine webs. One cannot use the number of possible skeleton markings as a physical entropy.

## 3. Explicit scale-b map with coherent boundaries

Let b be a positive integer linear subdivision factor. Inside each ordered coarse simplex use b times the standard simplex in cumulative barycentric coordinates

    0 ≤ y₁ ≤ y₂ ≤ y₃ ≤ y₄ ≤ b.

In each integer cube take the simplices made by adding the four unit directions one at a time, retaining the order-compatible paths. Equivalently the five barycentric numerators are y₁, y₂−y₁, y₃−y₂, y₄−y₃, b−y₄. Put one level's vertices first in the order, using the same spatial order across neighbors. The sum on that side is y_p, with p the number of its vertices. Hence every small simplex crosses precisely one fine time interval. The construction respects common faces because restricting to a face sets one numerator to zero and gives the same lower-dimensional subdivision. The periodic seam uses the time order of its own slab.

Assign primitive equal lengths after rotation. This is a combinatorial refinement with a new piecewise metric. It does not subdivide a regular Euclidean 4-simplex isometrically into smaller regular 4-simplices. Interior diagonals of the coordinate construction need not have unit length before the reassignment.

Each spatial or mixed coarse triangle contains b² elementary triangles. A mixed triangle's fine triangles straddle adjacent levels. Thus the coherent counts are m = b² and n_mix = b², the ratio n_mix/m stays one, and α stays one. At b = 2 this gives (4,4), not (1,3). This map changes the observed area scale. The spatial edge inferred from additive area is b a. The registered three-channel interface keeps its spatial face at one channel.

### Exact counts

There are b⁴ small simplices per parent, by the unit path-simplex coordinate volumes. Write c = (b⁴−b²)/2. Fine counts are

    M_f = b⁴ M,
    n_f = b² n + (b⁴−b²) M/24,
    A_f = b² A + c M.

To derive n_f, a k-face has binomial(b−1,k) lattice points in its relative interior. Sum against the coarse face vector. Closed incidence, Euler characteristic zero and the vertex-link Euler equation give N₁ = 3n+M/2, N₂ = 2n+2M, N₃ = 5M/2. Substitution gives the result.

For A_f count spatial tetrahedra. Each is incident to two fine 4+1 simplices. A 4+1 parent has one outer spatial base with b³ small tetrahedra and at internal levels k = 1,…,b−1 it has k³ small spatial tetrahedra, up to time reversal. A 3+2 parent has a product of a triangle and a segment at level k. The three interleavings of their paths give 3k²(b−k) small tetrahedra, up to reversal. Summing the internal tetrahedra gives

    h₄₁ = Σ k³ = b²(b−1)²/4,
    h₃₂ = Σ 3k²(b−k) = b²(b²−1)/4.

The whole closed web has b³ A/2 outer base tetrahedra, counted once. Thus A_f = 2(h₄₁ A+h₃₂ B)+b³ A. At b = 2, each 4+1 parent gives 10 fine 4+1 pieces out of 16, while each 3+2 parent gives 6 out of 16. The counts agree at b = 1.

Substitution in the action gives the pullback along this one-refinement-per-parent rule:

    K_b = b² K,    Δ_b = b² Δ,    κ₀,b = b² κ₀,
    μ_b = b⁴ μ + c Δ − (b⁴−b²) K/24.

In particular the one-channel input gives (κ₀,b, Δ_b) = (b² ln 4, 0). This is a scaling identity for a selected refinement. No entropy of unresolved interiors has yet been included.

## 4. Sum over legal fine interiors

The following calculation uses the same sign, no choice of target coefficient and one allowed kind of extra refinement. At a fine spatial tetrahedron insert an interior spatial vertex, cone its four sub-tetrahedra to the old past and future apices, and obtain the familiar 2→8 replacement. It adds one vertex, six 4+1 pieces and zero 3+2 pieces. The old boundary of the two-piece star is unchanged. Each fine 4+1 simplex has exactly one spatial base, so two different base sites have disjoint star interiors. For this one generation every subset is legal, their order is irrelevant, and all new edges incident to a new vertex are distinct. Old macro triangle counts are unaffected.

At r = 1 the ratio for one replacement is z = exp(K−6μ) = 4 exp(−6μ). The two possibilities per site sum to 1+z. Put L = ln(1+z) > 0. If H = p A+q B eligible sites are integrated out, the exact additional log weight is H L, by summing all 2^H subsets. This gives

    K_b = b² ln 4,
    Δ_b = (q−p) L,
    κ₀,b = b² ln 4 − 6 Δ_b,
    μ_b = b⁴ μ − (b⁴−b²) ln(4)/24 − q L.

**I. Keep every coarse tetrahedral interface fixed.** Sum only the sites internal to each macro simplex. Here p = h₄₁ and q = h₃₂. This is the natural conditional interior calculation when complete boundary triangulations are prescribed. It gives

    Δ_b = + b²(b−1) L/2.

**II. Keep the coarse triangle boundaries fixed and also sum the interface interiors.** The b³ A/2 shared spatial-base sites are now integrated once each. Here p = h₄₁+b³/2 and q = h₃₂. This gives

    Δ_b = − b² L/2.

At b = 2 the two sums give +2L and −2L. The same ratio of spatial to mixed boundary channel counts, the same fine weight and the same local replacement give opposite signs. At b = 1 the second prescription alone still performs a decimation, so it is an extra integration step rather than the identity at scale one. Use the unmodified input for b = 1 and compare the two prescriptions at b ≥ 2.

These calculations are exact for the specified conditional sums. The first leaves out configurations included by the second. They are not two different answers for an identical kernel. If an interface is left explicit at one step and summed later with the same weight and no other restrictions, the two stages give precisely the second answer. A physical conclusion requires specifying which data survive in the coarse state. Neither sum includes other fine moves or all compatible fillings. Neither is claimed to be a closed, iteratable renormalization group for the unrestricted ensemble.

## 5. Check at fixed fine volume

Fix coarse M, the scale b, and exactly j ≥ 1 extra replacements. Every resulting fine web then has M_f = b⁴ M+6j. Since the primitive volumes agree, even the fine geometric volume is common. At fixed coarse n the weight of a marked family is proportional to

    binomial(H,j) 4^j.

At b = 2 the two site counts are H_I = 3M−2A and H_II = 3M+2A. More generally their slopes in A have opposite signs. Compare admissible coarse count sectors with equal M and n and differing A. Wherever both have enough sites, binomial(H,j) increases with H. Thus model I assigns lower per-skeleton total weight at larger A, and model II higher. The sign reversal persists without any μ. If n differs, divide out the known factor exp(b² ln(4) n) to isolate this contribution.

There is generally no constant Δ_b after exact conditioning. The finite difference −Δ ln[binomial(H,j)]/ΔA depends on the starting A. The sign argument concerns the relative contribution of these refinements, not the multiplicity of coarse triangulations in each sector. A real fixed-total calculation that also allows coarse M to vary must set j = (M_f−b⁴ M)/6 where feasible and zero the contribution elsewhere.

### A pair of actual coarse histories for the fixed-count comparison

Use four time intervals in the staircase product of the boundary of a four-dimensional cross-polytope with the time circle. There are eight vertices and sixteen tetrahedra per spatial level. Each tetrahedron times an interval yields two 4+1 and two 3+2 pieces. Thus the seed has (n,A,B) = (32,128,128). The arguments concern the ordinary layered causal domain with labeled skeleton held fixed. No extra parity or capacity-label filter is imposed on neighboring spatial cells.

* Coarse history X. Take two spatial tetrahedra with common triangle abc and opposite vertices u,v from an antipodal pair, so uv is absent. Order their five vertices so that a is the first and c the last in both tetrahedra. Their future cones then have the same apex c on the next slice and their past cones the same apex a on the previous slice. Replace the two bases by the three tetrahedra around uv and cone again to both apices. The exterior is unchanged. This is a 4→6 replacement with (n,A,B) = (32,130,128).
* Coarse history Y. From the original seed choose a tetrahedron with ordered vertices 1,2,3,4. Use subscripts 0 and 1 for the two times. The central pair in its staircase shares the wall {1₀,2₀,3₁,4₁}. The opposite vertices are 2₁ and 3₀. Their edge is absent since a lower vertex connects only to upper vertices at the same or later position in the order. Replace the pair by the four simplices around this new edge. Each new simplex contains both endpoints plus three of the four wall vertices and hence has a 3+2 split. This 2→4 replacement gives (n,A,B) = (32,128,130).

Both have M = 258. At b = 2 allow exactly one extra 2→8 replacement. The two corresponding fine families both have M_f = 4,134 and n_f = 258. Their common angular factor and common volume controls cancel exactly. With prescribed interfaces, X and Y have 514 and 518 choices respectively. With interface interiors also summed, they have 1,034 and 1,030 choices respectively. Thus the finite log slopes for this pair are ln(518/514)/2 > 0 and ln(1030/1034)/2 < 0. These are relative to fixed coarse skeletons. They exclude how many different coarse histories have the specified counts. This witness uses only simplex incidence and the preceding formulas.

## 6. Does this produce the registered three-channel theory?

No identification is obtained. At b = 2 both explicit entropy calculations have K_b = 8 ln 2, whereas the registered r = 3 action has K = 6 ln 2. No integer b gives b² = 3. Matching one Δ would miss this independent coefficient, the channel ratio and the volume prescription. At a general coherent block with m spatial and n_mix mixed channels, the layered hinge count gives K = 2 n_mix ln 2 before unresolved-interior corrections. Extra degrees of freedom can renormalize more than one coefficient.

A related check concerns whether an unequal grouping of time and space is automatically allowed by the two-length geometry. If one insists on preserving the *Euclidean orthogonal heights* of both parent types under a spatial scale b and a single height scale t, a 4+1 height squared in units of a² is α−3/8, and a 3+2 height squared between the span centers is α−7/12. The subtractions are the squared circumradii of a unit regular tetrahedron, or the sum for the unit triangle and segment. Starting at α = 1 would require simultaneously

    α' = 3/8 + (t/b)²(1−3/8),
    α' = 7/12 + (t/b)²(1−7/12).

Their only common positive solution has t = b and α' = 1. This is a conditional obstruction to that simple affine interpretation. It is not a theorem against anisotropy generated by a fluctuating, non-affine geometry.

**For the project.** An increasing total size at the old fixed resolution does not prescribe a running bare Δ. A scale-dependent effective action can appear without any imbalance in face-channel counts. Its direction is not fixed by the cited ontology or by fusion. For a future test define the retained geometry and boundary state first, normalize the blocking kernel, and test whether differences of log refinement sums at matched coarse counts are small enough for a two-coupling description. Any comparison to a phase boundary must use the same blocked ensemble and scale convention.
