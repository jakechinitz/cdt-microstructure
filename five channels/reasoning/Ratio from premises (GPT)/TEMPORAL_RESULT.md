# Which temporal arrangements does complete renewal require?

27 December 2026. Analytic result, two exact examples and an audit of archived configurations. No change to the paper, sampler, live replays or release rule.

## Conclusion

Complete renewal constrains how a given cell's old information is exported and how its shared bonds are prepared. The explicit vacuum construction in Q.11b gives no relative preference between the two orders of joining identical intervals constructed below. Both have spatial manifolds, a global periodic clock, one past and one future incident piece per spatial cell and perfect face pairing. One shows exact alternating four-dimensional crowding. This remains true on the layered three-channel branch. No finding here fixes the equilibrium frequency of such histories or rules out the emergence of a smooth phase.

## What the manuscript actually fixes

Line numbers refer to the full source with SHA256 4c008a8200853b56f3182da427bb9fb96b68d2499f02db80dd7cc1b6fd11e1ab.

* Section 24.1, line 2617. The label configuration on a spatial tetrahedron is the cell data. Four triangles supply four ports, with two owners per spatial triangle. The geometric simplices provide a regulator. Assigning a fresh register to every incidence at a geometric point would be an additional identification.
* Q.9 around lines 19500–19510 and 19586–19602. The one-step vertex contains an explicitly supplied geometric tensor G_v followed by the finite capacity and record factors. The complete finite transfer alone does not select the geometric tensor.
* P.8 around 17900–17919, Q.11 around 19848–19862 and Q.11a around 20066–20087. A joint reset restores the correlated vacuum and exports the old state. Direct export of graph-specific bonds can mark the path. The common-frame construction preserves graph coherence for a supplied geometric operator. The graph connection, locality and extension to different event records remain substantive conditions. An intermediate wedge in a triangulation has no automatic interpretation as an extra irreversible record or a separate tick.
* Q.11b around 20213–20260. With the specified normalized coherent packets each interior tetrahedron contracts to one. The exponent sums hinge angles and volumes. The history domain and count conventions are supplied. Q.12 around 20282–20295 contains further conditions on a physical completion. No test of a full Lorentzian transfer or a general matter-decorated measure is claimed here.

## An exact counterexample to automatic suppression of stuttering

Take the five tetrahedra on the boundary of a four-simplex as each spatial three-sphere. Use 12 periodic intervals. Triangulate each tetrahedral prism by the same staircase. For sorted tetrahedron F and split index i from 0 through 3, include F[0..i] below and the image of F[i..3] above. The upper vertex identification can be any of the three permutations

    I = identity
    R = (0 4)(1 3)
    S = (0 4)(1 2).

Each acts on the whole sphere. Compare the following two cyclic words.

| Order of identifications | Maximum four-simplex order per spatial sheet |
|---|---|
| R I R I R I R I S I S I | 20 32 20 32 20 32 20 32 20 32 20 32 |
| R R R R S S I I I I I I | 20 32 32 32 32 32 32 20 20 20 20 20 |

Both products are identity. The closed topology is the product of the three-sphere with a circle. All subintervals are isomorphic when their boundary names are free. Every layer has five spatial cells and every point touches four spatial tetrahedra there. Each spatial tetrahedron has exactly one incident four-simplex on each side. The ordinary signed-cone checker passed both webs at α = 1 and α = 7 and found zero clock defects. They have 60 points, 240 four-simplices with 60 of each oriented layered type, 600 triangles and the same multiset of individual vertex orders.

For a vertex with local rank j, the outgoing interval contains it 16−3j times. In the incoming interval it occurs 4+3i times if the upper permutation carried i to j. The total is 20+3(i−j). An identity join has constant order 20. R and S each take 4 to 0 and reach 32. This proves the sequences above. The alternating Fourier amplitude divided by the sum is 0.231 versus zero. The grouped example still has a broad concentration of high orders. Neither is an example of de Sitter space.

The signed edges distinguish the five ranks by outgoing time degree 5,4,3,2,1. A signed automorphism must rotate the cycle of connected spatial components and preserve each rank. Neither word has a shorter period. Both signed automorphism groups therefore have order one. They cannot be related by a global relabelling, also evident from the peak sequences.

The angular weight depends on the sum of full-turn terms over hinges and the sum of wedges over pieces. Identical spatial and mixed triangle counts and identical simplex types make those sums equal for both length assignments. Their volumes and symmetry divisors agree. The normalized Q.11b vacuum packets add no distinction. Even a factor depending only on each spatial geometry or the multiset of individual slabs would give the same product. This covers a particular pair. A transfer with extra retained physical data across adjacent intervals could behave differently.

There are only two perfectly alternating placements in the 924 rooted ways to interleave six identities with the ordered list R R R R S S. This restricted combinatorial example illustrates why equal individual weights do not imply equal frequencies of macroscopic behaviour. It does not give the probability in the native ensemble.

## Why a shared bond need not have one geometric tip

A single four-simplex in the five-type catalogue contains at most one spatial tetrahedron. Thus the two owners of a spatial triangle cannot both be full spatial tetrahedra of a single four-simplex. Even requiring the same future tip for every neighbouring pair is too strong. Equality propagates along face adjacencies. An entire closed spatial component would have one tip. Its tetrahedra give a closed three-dimensional collection inside the link of that tip, with no open triangles. In a manifold the link is a connected triangulated three-sphere. Closure under triangle adjacency makes the collection the entire link. All incident time edges of the tip would then have one direction, violating the required two time directions. The same argument applies to a past tip.

For each spatial triangle its cyclic link has two spatial vertices (the two owners) and a nonempty past and future arc. On each arc the two endpoint tetrahedra meet the same tip if and only if the arc has one vertex. Count the edges internal to both arcs as extra wedges. A K12 piece supplies one, K22 supplies two, K23 supplies one and K13 and K14 supply zero. Equivalently the counts of spatial triangles per piece are 5,4,4,2,1 in order 12,13,14,22,23. Subtract the four endpoint wedges per spatial triangle and use S = K12 + K13 + K14. The total is K12 + 2 K22 + K23. This is geometry around a face. It does not count resets.

## Check on the original 8,192 runs

The final third of each ten-interval start supplied 167 archived frames. Every one of the 577,248 spatial tetrahedron observations had one past and one future incident piece. Every one of the 1,154,496 spatial triangle observations had two owners assigned to the same sheet. The direct-tip test and extra-wedge identity agreed exactly. Percentages below pool the two directions, with one observation per triangle per direction.

| Original start | Same tip | One extra wedge | Two or more extra wedges | Most extras |
|---|---:|---:|---:|---:|
| Even, strong stutter | 55.97% | 27.02% | 17.01% | 16 |
| Humped, weak stutter | 55.63% | 27.26% | 17.11% | 11 |

At a point, partition the incident four-simplices into the two per incident spatial tetrahedron containing it, those for which it is the opposite tip, and those containing no spatial tetrahedron. These are disjoint and exhaustive. The counts include all sheets at the point. The globally busiest point always had spatial cells on only one sheet.

| Mean at the busiest point | Attached to its own spatial tetrahedra | Opposite tip | No spatial tetrahedron | Total |
|---|---:|---:|---:|---:|
| Even | 288.7 | 199.1 | 770.4 | 1,258.2 |
| Humped | 180.8 | 74.8 | 394.1 | 649.7 |

The stutter statistic T compares sums one and two sheets from the busiest sheet via their log ratio. Hold the original winning points fixed. Compute T on the base incidences alone. Add the other two groups in each possible order, averaging the two marginal contributions of each group. This is an accounting convention. The original T is reproduced frame by frame.

| Mean T | Base | Opposite tip contribution | No spatial tetrahedron contribution | Total |
|---|---:|---:|---:|---:|
| Even | −0.070 | −0.171 | −0.082 | −0.323 |
| Humped | +0.301 | −0.036 | +0.010 | +0.275 |

The tip contribution on the even start stays negative in either order (−0.262 or −0.081). The other contribution ranges from −0.172 to +0.009. These terms are correlated. The base includes all spatial incidences at the selected points, slightly different from the single-sheet count in REASSESSMENT.md. There are only about six effective observations of total T on the even start. This assesses the geometry of two particular runs, not equilibrium or a causal explanation.

## Decision

A rule forbidding intermediate wedges would violate the manifold and cone requirements. A change of edge ratio cannot distinguish the exhibited pair, though it can change the full ensemble. The open physical question is whether the record-preserving transfer correlates the two sides of a spatial cell beyond the normalized vacuum construction. That would need an explicit operator and a check of history distinguishability and composition. No extra numerical penalty or move is justified by this audit.

Use python -B sewing.py for the exact examples and python -B temporal.py for the archive check after sheet_check.py. The analysis reads the original archive only. The examples were developed after the incidence check. The incidence plan is TEMPORAL_PLAN.md.
