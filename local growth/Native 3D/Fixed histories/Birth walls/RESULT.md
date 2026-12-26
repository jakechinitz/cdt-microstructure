# Filling one copied sheet in four dimensions

**Finding.** One local G1 birth admits a simplicial history that keeps the entire directed copying graph and all of its four outgoing relationships. The smallest delay needed at the rim is two ticks on a primitive relationship. Four extra time patterns suffice. All use the original Euclidean simplex up to permutation. With one explicit continuation the light-like walls pass and the intrinsic excess three-volume grows quadratically. The timing of that response and the collision of two fronts limit the result.

[Calculation log](certificate_20261225_224022_240640.txt) · [Construction](birth.py) · [Volume](volume.py) · [Overlaps](repeat_birth.py) · [Fold audit](walls.py)

## What failed

I withdraw the 6 ↔ 26 patch as a causal move. Among 21 internal tetrahedra on four successive ticks it has 6 without a past completion and 4 without a future completion. All 270 rooted examples in the previous catalogue have at least 6 such failures on the replacement side. Contractibility of the earlier and later parts of a vertex link misses this. For the uniform spin frame W, unitarity and UW=W give W†U=W†. The projected first-order position difference is then independent of the mixer. Agreement at first order was built into that test. The phase tests are parked.

## Exactly what changes

Use Claude's local G1 rule in the Space from bits log, part 35. Choose the origin and direction j, written last. Denote an old event by (x,h) with x an integer triple and h the j-coordinate. Set P(x) to true when all three coordinates are nonnegative. The birth copies the part of the h=0 sheet reached from the origin by its three tangential arrows. It inserts Y(x) between (x,0) and (x,1) for P(x). Join each Y to the copies one step ahead on the sheet. Keep all other arrows.

Take an edge x→x+e crossing into P. The two paths from (x,0) to (x+e,1) now have lengths two and three. A common integer clock with strictly positive steps cannot put one tick on every arrow. Keep the history as early as possible, respecting the old past. Then

    T(x,h) = sum(x) + h + 1[P(x) and h≥1]
    T(Y(x)) = sum(x) + 1.

These are the pointwise earliest times. Each delayed old event is downstream of an insertion, and the displayed labels obey all the inequalities. The old tangential arrows entering P at h≥1 take two ticks. The other arrows take one. Thus four outgoing arrows survive, while four outgoing one-tick links fail. A clock tied to every elementary transfer would need additional physics.

## The pieces

Triangulate a tangential unit cube in the six orders of its three axes. For one chain x₀,…,x₃ write Aᵢ=(xᵢ,0), Bᵢ=(xᵢ,1) and Cᵢ=Y(xᵢ) on the copied suffix, Cᵢ=Aᵢ elsewhere. If r is the first copied index, with r=4 for none, fill the slab by

    A₀ … Aᵢ Cᵢ … C₃     for r ≤ i ≤ 3
    C₀ … Cᵢ Bᵢ … B₃     for 0 ≤ i ≤ 3.

A tangential tetrahedron has 4 old pieces and 8−r after the birth. Use the usual 24 chains per cube outside that slab, with their new times. This choice collapses the lower prism on the uncopied side. Collapsing the upper prism creates an undesired one-step arrow into a copy.

A proof of the filling uses a drawing with A at height 0, Y at 1/2 and B at 1. Interpolate C linearly on each tetrahedron. The two prisms partition the old region. The staircase subdivisions agree on shared faces because they restrict to the same vertex order. Zero-volume flags at C=A are omitted. Drawing heights do not set physical lengths. All consecutive pairs in the flags follow primitive arrows except the crossing A_pre→Y_post, which factors through A_post. Longer diagonals also factor, and the old two-tick tangential arrows have no alternate intermediate. The cover graph, obtained by discarding transitive edges, is therefore exactly G1. The finite check rebuilds it independently.

The ordered tick gaps are **1111, 2111, 1211, 1121, 1112**. Each mixed tangential chain crosses P only once. There are no equal-tick vertices in a simplex. Once the sheet has passed, the interior has ordinary flags.

## Shape and time orientation

Keep the original Euclidean squared length q(m)=2m(6−m)/9 through m=4. Extend it to m=5 with q(5)=10/9. This value is forced if the same Euclidean shape is retained. The multiset of squared lengths lacks just one 10/9 edge. A stronger argument gives the full isometry. Each piece uses five of the six ranks 0,…,5. Start immediately after the missing rank and read cyclically. Since q(6−m)=q(m), the entire distance matrix agrees with the ordinary piece. The cyclic order is only for verifying congruence. The clock still runs in increasing order.

**Additional metric premise.** Continue with q_L(m)=q(m)−2(m/3)², retaining the tick coordinate τ=T/3. In the successive-step basis let d be the gap vector, s its sum. The Gram matrices times nine are

    9G_E = 12 diag(d) − 2 d dᵀ
    9G_L = 12 diag(d) − 4 d dᵀ.

A positive diagonal minus a rank-one term has at most one negative eigenvalue. The determinant lemma gives det(9G_L)=12⁴ product(d)(1−s/3). Hence all pieces have one time direction. The norm squared of the gradient of τ is s/(12−4s), giving −1 and −5/8. Every time slice inside a piece is spacelike. Both sides agree on the induced face metric and time function. A tetrahedral wall with span 3 is null by the same determinant formula in three dimensions. Spans 4 and 5 are timelike side walls. Only the null walls have the before/after condition, as on the original lattice.

In the auxiliary drawing use time equal to the coordinate sum with the lifted integer j-coordinate (shift old B and higher vertices by P, put Y at 1). The staircase cells still tile, now between piecewise-linear graph heights. A span-three wall need not itself be a constant-time surface. A direct orientation test is as follows. In a simplex with a span-three facet, the retained three steps all have gap 1. In the lifted drawing each is a distinct positive coordinate unit step. The omitted step has positive component in the one unused axis by nondegeneracy. A second incident simplex on the opposite side therefore extends in the opposite time direction. This proves the null-wall rule even when one completion skips a tick. Along the drawing the lifted coordinate is strictly increasing off collapsed regions. The physical light cones come from G_L.

In the largest finite audit 31,104 ordinary pieces become 32,154. There are 64 copies, 8,440 primitive arrows including 144 delayed ones, zero wrong arrows, and 25,170 internal null walls with zero folds. All internal tetrahedra have two incident pieces and external ones have one. The audit includes pristine, fully copied and partial sheet controls. These are open boxes, with no claim about closing a torus.

## What actually grows

On the infinite chart the lift (x,h)→(x,h+1[P and h≥1]) with Y at (x,1) is a bijection back to the integer lattice. At each fixed tick added events are exactly offset by delayed old ones. This is a local cancellation of a finite difference even though the background is infinite. Across a cut t→t+1 there are 3 binomial(t+1,2) extra arrows in flight for integer t≥1, carried over from the preceding tick.

The Euclidean simplex volumes are equal. The Lorentzian magnitude of the four-volume doubles for a skipped piece. To measure intrinsic three-volume at a slice multiply the four-volume density in τ by the magnitude of its gradient. Relative to the ordinary piece this gives the factor 2√(5/8)=√(5/2). The response is concentrated at the propagating changes in the clock. It depends on the metric continuation.

For real tick z, in units of clean spatial volume per event, subtracting the infinite clean background locally gives the exact answer for this construction

    ΔV₃(z) = (√(5/2)−1) [(z+3)₊³ − (z−1)₊³] / 8.

Here x₊=max(x,0). For z≥1 this is (√(5/2)−1)(3z²/2+3z+7/2). Extra volume is already present for −3<z<0. The original parent is at 0, the first copy at 1. Flags can start at −3 and contain the new vertex. A simulator that has finalized spatial geometry through time 0 cannot make this insertion retroactively. A history sum can include the whole block. An online rule would need to schedule the birth ahead or retain a revisable layer. Neither resolves propagation speed by itself.

### Derivation of the slice formula

For a mixed chain let a=sum(x₀) and r=1,2,3. The last coordinate to enter P starts at −1. Of the other two free coordinates those earlier in the order may start at −1 and the rest must start at zero or higher. The multiplicity is 6 max(0,a+r+1). Each adds 4−r ordinary flags at a. At every start tick ≥a it replaces four ordinary flags by r flags missing rank r+1 and 4−r missing rank r. This includes the old slabs above the copy. Fully copied columns simply translate and refill. The count is checked against explicit flags in repeat_birth.py.

For the five rank values R in a simplex the tick density of uniform four-volume is 4 Σᵢ (z−i)₊³ / product over j≠i of (j−i), i,j in R. This follows by integrating the linear tick over barycentric coordinates. Translate by the starting tick, sum with the multiplicities above, and divide by 24 clean flags per event. The regular contribution is the negative of the skipped contribution before the gradient and volume factor. The exact rational check in volume.py verifies both cubic polynomials separately on each initial interval. Beyond interval 3 the coefficients depend quadratically on the integer interval number, so three successive intervals suffice.

## Can it repeat?

Parallel births whose fronts are separated can use this construction. For example put them in successive old j slabs with tangential thresholds (0,0,0) and (1,1,1). The minimum tangential coordinate changes by at most one in a unit cube. Each cube sees at most one moving boundary, and completed layers give ordinary translations. This gives a restricted family, with the geometry of a chosen family of sheets.

Two parallel births aligned at the same tangential origin expose an obstruction to arbitrary repetition. Above both the same old transverse arrow enters both delayed regions. It now takes three ticks in the earliest clock. A simplex made of comparable events containing that primitive cover spans at least six ticks. The five-rank pieces above cannot include it. Blind extension of q gives q(6)=0 for distinct events. The two-front check enumerates the upper slab where this occurs. This is a limitation of this clock and piece set. It does not prove all possible collisions impossible.

**Status.** The construction answers the one-birth filling question under an explicit delay and continuation rule. It does not derive a probability, establish a common matter cone, settle overlapping births, or demonstrate de Sitter expansion. No cosmology simulation was launched. The main papers and old results were left intact.

To reproduce use Python with NumPy in this folder and run `python -B check_all.py`. Keep the two previous catalogue inputs in the parent directory as in the archive. The script writes a fresh timestamped certificate.
