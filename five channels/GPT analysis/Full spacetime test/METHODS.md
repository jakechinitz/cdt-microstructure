# Methods and reproducibility

[Initial plan](PLAN.md) · [Dense-region follow-up](CORE_PLAN.md) · [Paired cuts follow-up](PAIR_PLAN.md)

The calculation reads saved four-dimensional triangulations. It makes no change to the simulations, couplings, geometry or scores. The spatial study and volume result were already known. No fitted dimension, profile parameter or gravity calibration was supplied to the operators.

## Population

Use the same 30 histories as the one-layer diagnostic in [Bottlenecks across scales](../Bottlenecks%20across%20scales/RESULT.md). Take the first, fifth and last of the ten checkpoints per branch in that study. These are measurement sweeps 110k, 150k and 200k for the 16k and 32k pair, 109800, 149800 and 200000 for the fresh 64k branches, and archive IDs 910800, 950800 and 1000800 for C15, C15B, C40 and C40B. The latter have different starting histories and volume control. The targets count (4,1) and (1,4) simplices. All calculations here also include (3,2) and (2,3) simplices. Layers have periodic time. History labels correlate across size and time, so standard errors across the histories would misstate precision.

## Geometry and cuts

Check two adjacent time labels per simplex modulo the period, two four-simplices per tetrahedral facet, five distinct neighbors per simplex and connected dual graph. A dual edge crosses one shared tetrahedron. A complete empty boundary has five vertices with all five facets present and the simplex absent. Enumerate candidates from common triples, remove their five edges and count connected components. A joined four-dimensional reference tests this algorithm directly.

For the additional periodic time check, independently reverse the vertex order and enumerate again. XOR the five edges with all dual edges that cross the time wrap. A graph edge set is a cut if binary labels of its endpoints differ exactly on those edges. Propagate labels from a root through a spanning tree, then verify **all** edges. Success means this boundary has the same mod-two winding class as the time seam. For every pair, XOR the two partitions. The common time cut cancels. This gives a partition with at most ten crossing edges. Choose the pair with greatest smaller-side fraction and recount crossing edges. A side may contain several components. This procedure makes no claim of globally minimal area.

## Two diffusion operators

Use a continuous-time reversible walk with symmetric weights \(W\), diagonal mass \(M\) of mean one and generator in symmetric coordinates
\[
 L=M^{-1/2}(\operatorname{diag}(W{\bf 1})-W)M^{-1/2}.
\]
Normalize the stationary mean number of transitions per unit time to one. In the graph test each neighbor has weight 1/5 and every mass is one. The sensitivity test uses simplex four-volume and the common tetrahedron's three-volume divided by distance between unfolded barycentres. Within a layer squared edge length is 1 and between adjacent layers it is 19. Compute shared facet Gram matrix, two tip projections \(p_i\) and orthogonal heights \(h_i\). For facet volume \(A\), incident volumes are \(A h_i/4\). The distance is \(\sqrt{\|p_1-p_2\|^2+(h_1+h_2)^2}/5\). These walks measure Euclidean connectivity. The finite-volume choice is an additional diagnostic with no claim of uniqueness or of physical light propagation.

For each operator filter two random fields with the constant removed and two with slab means projected out at each iteration, at diffusion time \(3\sqrt{N_4}\). Sort each field and search whole-history cuts containing 1/3 to 2/3 on each side. Also test all contiguous time intervals and enforce a nearly half-mass split in each slab for the two projected fields. In each family keep the lowest conductance sum found. The unrestricted search also includes the other families. All cut searches supply upper bounds on the best value in the stated class. Scaled interface weights use \(5\sum W_{ij}/N_4^{3/4}\) for edges across the cut. Only the equal-rate numerator counts faces. Time content is the fraction of indicator variance explained by slab means.

For each cut set \(u\) to its centered indicator times the square root of mass, scaled to unit norm. Report \(u^T\exp(-\sqrt{N_4} L)u\) computed on the full graph. Projection is used in finding a transverse signal and is removed during this evaluation. The time scale is ordinary diffusion time for a four-dimensional rescaling of a fixed shape. Different aspect ratios remain a limitation. There is no fitted conversion between the two operators.

## Dimension

Dual distances use 96 uniform origins without replacement. Fit log mean ball size against log radius on the two volume windows in the plan. Invert the mean curve by interpolation at fixed fractions for a separate size comparison. The graph-ball exponent and the spectral dimension can differ. Neither is an estimator of the Einstein coupling.

For heat trace \(T(t)=\operatorname{Tr}[\exp(-tL)]\), estimate \(D_s(t,2t)=-2\log_2[T(2t)/T(t)]\). This would give four for a return proportional to \(t^{-2}\). Use 16 random signs per site, reused at each time. SE columns give first-order probe error for a ratio using this covariance, excluding history variation and finite-scale biases. A trace below ten flags late-time sensitivity to the few slowest modes. The threshold is a screen only.

The operator \(S=I-L/\rho\) for maximum escape rate \(\rho\) has spectrum in [-1,1]. The heat operator is evaluated by Chebyshev recurrence with exponentially scaled modified Bessel coefficients. The sum of retained coefficients is checked to \(10^{-10}\). The trace uses doubled-angle identities to reduce work. On a 1,944-simplex reference, [dense diagonalization](validation.json) checks the polynomial and independent half-time implementations on the **same** signs. Their agreement tests implementation. The trace of the full spectrum in the last column shows the remaining stochastic error.

For the extra test of starting region, take the final checkpoint in each branch, use the most populated complete slabs accounting for at least half of all 4-simplices and leave every path available. For sign vector \(z\), the expected squared value of \((e^{-tL/2}z)_i\) equals the diagonal heat entry at \(i\). Sum or average over the desired origins. This provides a separate estimate using fresh random signs and the equal-rate walk. For this test the trace screen is applied to the contribution of the selected region alone.

## References and execution

Flat references use 24 ordered simplices per periodic unit hypercube at 6, 7 or 8 sites per axis. The ordered subdivision imposes some lattice anisotropy. A second family repeats the regular 600-cell at 12, 24 or 48 times with a globally consistent ordering and four 4-simplices per spatial tetrahedron per slab. Matched pinched products have two 600-cells connected by excising a spatial tetrahedron in each and identifying their boundaries. A separate artificial example joins two 12-slab products after excising one 4-simplex in each. The last is a detector test only. Several of these references have a very different global shape from the measured histories.

To reproduce in a fresh sibling directory, copy the Python files and retain the two earlier sibling study directories and the original saved geometries. With Python bytecode disabled, use these commands in order.

    python -B run.py controls
    python -B run.py sample 0 1
    python -B core.py
    python -B timeline.py
    python -B pairs.py
    python -B results.py
    python -B figure.py

The sample invocation may be split into 0 2 and 1 2 for parallel work. The stored JSON files use exclusive creation and a completed file is skipped. The first attempts caught sparse-edge ordering and time-label ordering assumptions before producing affected observations. Both were corrected. Core.py explicitly verifies that earlier reference grids had monotone time labels under the original ordering. The artificial joined reference was processed with the corrected general ordering. An import omitted in the paired-cut script was fixed before its first output file.
