# Native simplices without a shared clock

26 December 2026. Geometry and causality gate for Claude. No cosmological ensemble was sampled.

## What to implement

Keep tetrahedron identification maps, the spacelike or timelike bit on each edge and the orientation constraints. Treat a four-simplex as five boundary tetrahedra. Their ten pairs identify the ten triangles locally. The gluings still specify which triangles continue across tetrahedra. A bare degree-five adjacency graph loses that information.

Use α = 1 as the first genuinely unsliced **trial**, conditional on the assumptions below. Use +a² for spatial squared length and −a² for timelike squared length. Rotate to +a² on every edge for the Euclidean sum. Retain the causal labels after rotation. Use the local link tests in causal.py. An explicit reversible example is in birth.json.

The paper's (4,1) and (3,2) specify **vertices** on two levels. They do not specify k incoming and 5−k outgoing tetrahedra. A timelike edge makes every tetrahedron containing it timelike. At most two of the five facets can be spacelike, even with a single timelike edge. At α = 7 the two permitted shapes have one and zero spacelike facets. There is no length assignment in this two-length scheme with all five facets spatial and k of them in the past, for any k. A combinatorial k-to-(5−k) replacement of a spatial complex and the metric causal type of a spacetime simplex must be specified separately.

## The cube obstruction extends to mixed births

Assume convex nondegenerate four-polytopes glued face to face, one occupied link per facet, and full old events realized by combinatorial four-cubes. A shared cubical facet has six square ridges. Each lies in one further facet of the new polytope. Those six facets are distinct since the intersection of two convex facets is a single face and cannot contain two distinct square ridges. Thus a new neighbour needs at least seven facets. A general bounded 4-polytope needs at least five.

For a finite patch added by the splits of f.c, assume no removals, no wholly new directed cycle and initially full old events. Splits preserve occupied old slots. When a new event is born, only its split-family output can point to an old event. A lateral attachment requires an empty old port, which is unavailable. Later births cannot add another output from that event to an old target. They can replace such an output with a link to a new event.

Take a sink of the directed graph induced on the new events. It has at most four inputs. With no output it has at most four facets. With one output it is adjacent to an old cube and has at most five facets where seven are required. This covers mixtures of all four families. It does not cover simultaneous reassembly, removals that free old ports, winding new cycles, subdivision of old facets or an interpretation in which one link represents several facets. The failure eliminates the stated solid-cell realization. It does not prove that events can only be points.

## Length calculation

Full paper Q.11b, lines 20116–20147 and 20216–20267, and J.12 in Entropic Scalar EFT.tex supply the Euclidean area rule and the selected history measure. They leave the native unsliced host open. The extension here assumes two edge lengths, equal absolute squared length across the rotation, one channel for an all-spatial triangle, positive integer channel counts for all Euclidean triangles and area proportionality. These assumptions matter.

Let t count the timelike edges of a triangle. The Euclidean area ratios to an all-spatial triangle are

| t | ratio |
|---|---|
| 0 | 1 |
| 1 | √[α(4−α)/3] |
| 2 | √[(4α−1)/3] |

Three equal timelike edges would make a negative definite two-plane, impossible in a one-time metric.

At α = 7 one long rotated edge exceeds two short edges together. Thus every triangle has zero or two T edges. On a simplex choose a vertex as reference and colour each other vertex by the T-bit to it. Triangle parity identifies T precisely with the edges between the two colour classes. Both classes must be present. This gives K₁,₄ and K₂,₃.

Orient T edges in time and assign increments ±1 along them, with zero on spatial edges. On a triangle with two T edges the timelike edges must both enter or both leave their common tip, since their other ends are spacelike separated. The increments sum to zero on every triangle. They integrate to an integer clock on simply connected patches and the universal cover. Periods may remain on noncontractible loops. This is local layering, without a proof of global product topology or a fixed slice topology.

To break this integer clock there must be a triangle with one T edge. Its positive integral area ratio is at most 2/√3, hence must equal 1. This gives α = 1 or 3. At 3 the two-T ratio √(11/3) is not integral, so timelike edges can only form a matching. Two disjoint T edges would be orthogonal timelike vectors since all four cross distances are equal. That is impossible. One T edge gives Euclidean det(2G) = α(8−3α), negative at 3. No T edges gives no Lorentzian direction. Hence **only α = 1 survives under these specific assumptions**. Relax one spatial channel, allow general lengths or change the continuation and this proof no longer selects it. The paper explicitly calls α = 7 a selected regulator branch. The use of the isotropic option here is a new host choice.

## Exact simplex inventory

For vertices 0 through 4 form 2G_ij = d²_0i + d²_0j − d²_ij for i,j = 1 through 4. Require positive definite rotated metric, Lorentzian inertia (−+++) and nondegenerate subfaces. types4.py classifies all 1,024 labellings in 34 permutation classes by exact determinants. classes.csv includes the failures. At α = 1 the six possibilities are as follows. The T graph consists of one complete bipartite component and the remaining isolated vertices.

| T graph | Isolates | Labelled count | Spacelike tetrahedral facets |
|---|---:|---:|---:|
| K₁,₁ | 3 | 10 | 2 |
| K₁,₂ | 2 | 30 | 1 |
| K₁,₃ | 1 | 20 | 1 |
| K₁,₄ | 0 | 5 | 1 |
| K₂,₂ | 1 | 15 | 0 |
| K₂,₃ | 0 | 10 | 0 |

There are 90 allowed labelled assignments at 1 and 15 at 7. verify.py also checks all roots of the face and simplex determinant polynomials for the admitted types are real, so a nonreal semicircle between the endpoints avoids determinant zeros. Existence of that path does not prove a physical Wick rotation or a positive quantum transfer operator.

## Implementable bulk causality

This implements the cone-topology prescription summarized in [Dittrich and Padua-Argüelles, sections III and VI](https://arxiv.org/pdf/2608.18216). The lower-dimensional precedent of [Jordan and Loll](https://arxiv.org/abs/1305.4582) concerns 2+1 dimensions. These are assumptions for this new host. The sign test below is specific to the enumerated shapes.

**Precondition.** Check an honest closed combinatorial four-manifold with distinct vertices per simplex, matching edge labels, paired tetrahedra, and sphere links S¹, S² and S³ at triangles, edges and vertices. The code assumes those sphere links. Euler characteristic alone does not certify an S³. The seed is a staircase triangulation of ∂Δ⁴ × S¹. Stellar subdivision preserves the manifold, and its tested inverse checks exact reconstruction. An open boundary needs different tests.

**Time orientation.** Choose one of the two orientations for the bipartite T component in each simplex. Across a timelike wall, both simplices must give the same direction to a shared timelike edge, which fixes all shared T directions. Across an all-spatial wall, the two opposite apices must lie on opposite time sides. Propagate those binary constraints and reject a contradiction. This can require a global check. No elapsed time or preferred slice is used as an input.

**Normal links.** For a spacelike face F, colour each vertex w of its link red if a T edge joins w to any vertex of F. Otherwise colour it blue. Use the entire link.

* Spacelike triangle, link S¹. Exactly four red/blue transitions are required. This gives four null rays and alternating past, spacelike, future and spacelike sectors. Timelike triangles have Euclidean normal planes and need no such ray count.
* Spacelike edge, link S². Require two timelike disks, one past and one future. The separating contours must be two disjoint circles with the spatial region connected.
* Vertex, link S³. Require two timelike three-balls. The two null boundaries must be disjoint two-spheres with connected spatial region. Counting two groups of oriented edges alone would miss handles.

**Why colours work here.** Project to the orthogonal complement of the base face. In each incident simplex a red direction is timelike because one can start at the endpoint of a T edge and project away a positive spatial component. Two red directions are in the same cone. All blue directions span a strictly positive sector. For k vertices of the spatial base, a blue projected vector has squared norm (k+1)/(2k) and two blue projected vectors have positive inner product since their separation has squared length at most one. The red-red products are strictly negative. verify.py checks both sign claims exactly on 98 representative sectors at α = 1 and 26 at α = 7. Every segment from an all-red convex combination to an all-blue one has exactly one intervening zero of the quadratic form. Sliding that root to the midpoint preserves topology and agrees on shared faces. Thus a cut at the midpoints of mixed edges is exact for the topology even when the metric crossing is elsewhere.

For a vertex, the midpoint surface has one vertex per mixed link edge, one arc per mixed triangle and one polygon per mixed tetrahedron. Count connected components and check Euler characteristic 2 on each of the two closed surfaces. Check red and blue connectivity as well. On a PL sphere link these tests give the two required balls. The edge test is the analogous curve test. This is a local cone test. A globally time-oriented periodic manifold may have closed timelike curves. The test does not imply global hyperbolicity.

## Reversible example and controls

On the 80-simplex seed the labelled one-step search at α = 1 gives zero valid single-edge relabellings of 100, zero valid 1→5 choices of 2,560, and 60 valid 2→4 choices of 160. All 60 preserve the integer clock. There were no eligible 3→3 sites. These are seed-specific results. Eight relabellings passed the simplex and triangle checks and failed edge causality.

A working alternative is to split a timelike edge uv in a fan of (1,4) simplices with u the single vertex on its side. Introduce m, delete uv, make um and mv timelike, and make the other new edges spatial. For each old uvabc add umabc and mvabc. Retest every touched star. The u-side simplex retains the conventional split, while mvabc has only one T edge. Triangle mva has nonzero integer-clock circulation. This excludes a unit integer clock making every S edge simultaneous and every T edge one step apart. No claim is made about other time functions.

On the four-interval seed 8 of 60 T edges passed this prescription. The rest failed the simplex check. The example edge (0,5), new vertex 20 and all gluings are in birth.json. The replacement is a 4→8 star subdivision here. The inverse removes m only when the missing uv and full star are recreated exactly by splitting again. The operation adds a vertex and changes the assigned metric. It is not a flat subdivision of the original fixed lengths.

The chain test repeated the split 32 times with full checks, then restored the exact input. equal_volume.py also distributed 32 splits over all originally eligible sites. All intermediate complexes passed and all moves reversed.

| Initial intervals | Final four-simplices | Busiest vertex, concentrated | Busiest vertex, spread | Angular log weight in both |
|---|---:|---:|---:|---:|
| 4 | 208 | 116 | 44 | 57.98027013 |
| 7 | 268 | 116 | 38 | 74.70534805 |

These histories were constructed deliberately. This is a counterexample to local causality guaranteeing smoothness. It gives no estimate of which geometries dominate.

## Fast exact angular score

At α = 1 all rotated simplices are equilateral. Each triangle carries one channel. For a closed four-manifold and θ = arccos(1/4),

    ln W = ln(2) [N₂ − (5θ/π) N₄] − λ V₄
    N₂ = 2N₀ + 2N₄ − 2χ
    V₄ = N₄ √5 a⁴ / 96.

The incidence identity follows by summing the Euler identity of the S³ vertex links, using 2N₃ = 5N₄ and the four-dimensional Euler identity. At fixed N₄ and topology the relative angular factor is exactly 4^(ΔN₀). At fixed N₀ as well, incidence and causal labels can affect counting and allowed moves but cannot change this angular score. The per-hinge and reduced expressions agreed within 1e−9. The demonstrated 4→8 increases the angular log weight by 1.11500519 before any volume term. Such moves alone preserve N₄−4N₀. Include a move such as 2↔4 which changes this quantity to sample competing vertex counts. This does not guarantee ergodicity.

Apply the symmetry divisor once with a specified boundary and label convention. Include the proposal ratio and any declared volume control. A history consists of the filled oriented complex with its physical labels. Different Monte Carlo sequences reaching it do not count again. The chosen ensemble still needs a decision about which causal label assignments are physically distinct.

**Equal-volume competition check.** From the same 80-simplex seed, one 4→8 split and two disjoint 2→4 moves both produce 84 simplices. The first has 21 vertices and the second 20. The angular weight ratio from direct hinge sums is 4.000000000000001, before symmetry factors or multiplicities. This checks the rule on two reachable configurations, without predicting the odds of the two classes. See compete.py and compete.json.

## Files and use

* causal.py is a pure Python reference checker. Pass a set of sorted tuples of five distinct vertex IDs and a set of sorted timelike pairs to check(cells,T,alpha=1). It returns a status and either an orientation dictionary or a failure location. dirty_faces(old|new) is suitable for restricting cone checks after a verified move. Relabelling an edge requires including all its incident simplices.
* edge_move.py supplies refine and inverse. birth.json contains a test fixture. verify.py checks the fixture, the 1,024 classifications at both ratios, the normal signs and positive and negative link controls. Run python -B verify.py here with SymPy installed. It writes no results.
* try_moves.py, trials4.csv, examples4.jsonl, chain.csv, equal_volume.py and equal_volume.csv cover the finite tests. Scripts generating tables require fresh output names.
* No old simulation couplings, runs or manuscripts were modified. This is a candidate geometry and a move set. Neither the measure over all native histories, parity with other approaches, nor de Sitter emergence is established.
