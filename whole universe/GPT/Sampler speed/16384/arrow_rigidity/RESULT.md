# Why one-vertex arrow updates have zero acceptance

27 December 2026. This concerns the paired native ensemble only. The argument is about the state space and proposal support. There is no adjustment of the weight or measurements.

## The obstruction

Take a closed simplicial four-manifold with a connected dual graph, the current signed-simplex and causal-link tests, and the current two-owner condition on every spatial triangle. A spatial simplex here has zero time labels on all of its edges. In this model the five allowed local time graphs are K12, K13, K14, K22 and K23, with orientations. These assumptions are more specific than the paper alone.

1. Each spatial edge belongs to a spatial triangle. Its link test requires a nonempty connected neutral part. A neutral link vertex supplies the third point of such a triangle. Each spatial triangle belongs to exactly two spatial tetrahedra. Thus the spatial edges are precisely the edges of the spatial tetrahedra.
2. Keep the underlying triangulation fixed and allow changes of any labels on edges incident to one vertex x. Every tetrahedron not containing x retains its spatial status. For a tetrahedron xF, its opposite triangle F is unchanged. If F is nonspatial, xF cannot be spatial. If F is spatial, count its other spatial tetrahedra. None contains x since the only possible tetrahedron on these four vertices is xF itself. Their count cannot change, and the total must be two at both endpoints. This fixes the spatial status of xF as well.
3. By step 1 the spatial edge set is now fixed. In particular the sampler's block update, which changes at least one spoke between time and space, is impossible. This holds even for a simultaneous exchange of different time and space spokes at x.
4. Even pure sign changes are fixed up to global time reversal. Each simplex's nonempty connected bipartite time graph has exactly two orientations consistent with the local sign test. Across a shared wall containing a time edge, that edge fixes the next orientation. Across a spatial wall, the two tips must be on opposite sides. This fixes the next orientation too. Dual connectivity propagates the choice. A global reversal cannot be confined to one vertex, since each other vertex must have both a past and a future neighbour and the graph is simple.

The two-owner assumption follows in this catalogue from the triangle cone check and the exclusion of K11. In a spatial triangle's cyclic link the two time signs have one connected arc each and cannot be adjacent. The four transitions give two nonempty runs of neutral vertices. Two consecutive neutral vertices would make a simplex with just one time edge, K11. Hence each neutral run has length one. See also Capacity incidence/FINDING.md. The identification of every such spatial triangle as a two-owner face is an extension in this model.

## Consequences for the program

The ordinary tent split creates a simplex with just one temporal edge for every triangle of its separator. The three separator vertices are mutually spatial and spatial to both copies of the centre. K11 is excluded, so the ordinary split cannot end in the paired state space. Its merge requires precisely such a separator in the initial geometry. The distinct contact move in bridge.h assigns additional time labels, and is outside this argument. A legal contact round trip was verified in tests/whole/inverse88800.

The main sweep in Volume transfer/exchange.h chooses the ordinary tent for 4 of 48 slots, the one-centre arrow block for 6, and the ordinary step for 32. The latter picks the one-edge relabelling with probability 0.02. Its attempt also falls under the theorem. This totals (4 + 6 + 32 × 0.02)/48 = 133/600, approximately 22.17 percent of the main proposal choices. The separate batches and transfer trials are outside the denominator. This fraction is neither a measured CPU fraction nor an estimate of acceleration. Rejected moves can still consume random numbers and update internal storage order.

The state-independent null branches contribute self-loops. Reallocating them to a fixed mixture of already reversible kernels can preserve the stationary law. It cannot connect previously disconnected sectors merely by attempting the same moves more often. A genuinely new fixed-triangulation relabelling must change a set of edges that do not all share a common endpoint. A connectivity-changing move can evade the theorem too. A worthwhile next test is to exhibit a legal move and its exact reverse on an already stuttering web and measure whether it changes the high-order structure, before running a new chain. A move selected according to vertex order would require its actual proposal ratio.

## Checks

Run `python -B arrow_rigidity/check.py` from the 16384 directory. It reads the six saved 8,192 webs used for the earlier paired/reference audit and the four initial 16,384 geometries. It reconstructs the spatial incidences from edge labels and checks coverage, paired faces, orientation propagation, dual connectivity and past/future incidence. All ten checks passed. Both previous builds recorded zero acceptances on the same 129,724 directed-adjacency/sign attempts per implementation. The proof explains this without relying on sample size.

This does not prove that other moves fail to rearrange the web, that stuttering is caused by the sampler or that changing the physics is warranted. No production program or queue was changed.
