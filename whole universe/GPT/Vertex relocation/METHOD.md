# Relocating a vertex in a signed four-dimensional mesh

## Question

Can the existing grouped sampler with both volume transfers explore broad changes in the volume profile faster if it is allowed to move a vertex and a larger neighborhood together? Use the same four previously saved replica endpoints. Equal lengths, paired spatial faces, net period ten, free shortest loop, target 1,024. The physical log weight stays n ln 4 − 0.8 M − 0.02 (M − 1024)² for n vertices and M four-simplices. A Monte Carlo relocation is a proposal to change the sampled history. It is not a microscopic law of birth or an elapsed time in the universe.

## From one mesh to another

1. Pick a four-simplex and one of its 20 ordered edges xy uniformly. Require a spatial edge with k = 10, 12 or 14 incident simplices. The two vertices must each occur in the same two intervals. Require link(x) ∩ link(y) = link(xy), matching signs and consistent integer lifts at all common neighbors. Skip a merged link larger than 256 tetrahedra.
2. Identify y with x. The k incident simplices disappear. All remaining simplices at y continue to x. Check the intermediate mesh with the existing legality code. Keep the side of the merged link inherited from y for reversal. Use the same local cut screen on that partition as on all candidate partitions.
3. In the common smaller mesh, choose a vertex v uniformly. Its link is a three-dimensional triangulation. Make a graph with one node for each link tetrahedron, joining neighbors that share a triangle. Use Wilson's loop-erased walk algorithm for a uniform spanning tree, and cut one of its edges uniformly. This gives an unordered partition of tetrahedra. The interface consists of the triangles shared across the partition in the original graph.
4. Require two occupied intervals for v and a link size at most 256. Require k interface triangles, a connected interface with every edge of degree two, one circle at each vertex, and Euler characteristic two. The interface must have both time directions. The new seam may not create an all-spatial four-simplex. Each spatial triangle containing the new edge must have two incident spatial tetrahedra. These are inexpensive preliminary tests. The full geometry and orientation checks remain necessary.
5. Take the first locally passing partition in up to 64 independent proposals, counting failures. Only after this selection require the two intervals to be disjoint from the donor pair. Apply the odds below once. There is no second draw after a separation, odds or full geometry rejection.
6. Split v, placing a copy y on one side and filling the interface by adjoining both v and y to each of its triangles. Signs are inherited, vy is spatial, and the new vertex uses the same lift as v. The moved vertex's original lift is a coordinate choice. The audit restores it on the inverse. Reject illegal endpoints. Otherwise n and M have returned to their original values. The move changes which vertices occur in each interval and can change both terms of the volume decomposition.

## Probability accounting

Let G be the parent link dual graph at a given site, with m nodes. For a partition into connected sets I,J with k separating edges, let τ count spanning trees of an induced graph. The probability conditional on the site is

    q = k τ(I) τ(J) / [(m − 1) τ(G)].

Each compatible tree is a tree on each side joined by one of k choices. The separating edge is then the one that must be cut. Cofactor log determinants give the three log counts. The native code uses grounded Laplacian elimination. The independent reader assembles the matrices separately and uses NumPy slogdet.

With n−1 sites, suppose a raw draw passes the local tests with probability p. A particular passing partition gets probability q/(n−1) times the sum of (1−p)^j for j = 0 through 63. The parent, k, local tests and retry limit are identical in both directions, so this unknown factor cancels. Moving the separation test into the retry loop would generally invalidate that cancellation. Each ordered donor edge occurs k times among 20M incidences. Reverse contraction has the same k. The endpoint weight also cancels. Accept with min(1,q_old/q_new).

Partition probabilities count unordered sides. Root choice in the tree only fixes which side keeps the old vertex ID. The argument is on meshes modulo relabeling with the inherited inverse-symmetry measure. Equivalently choose side names fairly and pair the marked paths. Marked edges and bridge partitions are counted before taking the quotient. This is not an argument for uniform probabilities over unlabelled classes. At unequal lengths or with matter weights the endpoint factor must be recomputed.

## Checks and limits

* study.py screens 512 single proposals per donor per method on the 73 preselected contractions. The tree control picks a uniform vertex. The template method picks a parent simplex corner, a root on the smaller side and a vertex matching, then propagates across shared faces. It checks the inverse match. The single-draw screen tests a destination split before applying the disjoint donor contraction. Treat its yields as preliminary. It does not establish accepted transitions in a running chain.
* pilot.py tests actual common parents, lift recovery, exact vertex support changes, the original cone and pairing checks, and measured volume movement. Its Python preliminary screen includes extra cone checks. Native odds use the native screen in both directions.
* relocate.h and driver.h implement the native proposal. The forced test undoes each successful transition on the evolving web, checks the parent digest, recomputes inverse odds, restores the original signed web including the lift and then replays the proposal. replay.py independently reconstructs each accepted path from logged tetrahedra, checks the signs, lifts, incidences and period, and compares against the saved endpoints. For timed resets the native checks recompute phases and geometry counts. analyze.py independently checks each arm's initial and last saved geometry and the weight and harmonic of every reset.
* These checks give finite examples of reversibility. They cannot prove reachability of the full ensemble. Topology uses the inherited manifold inputs, the edge link condition and embedded spherical interfaces. The proposal does not change the target action. It could affect computational efficiency.
* Time-edge and simple vertex transfers alone previously stalled. The mixed comparison includes both of them in both arms, with ordinary grouped sweeps. Freezing part of a web under an individual move is not evidence of an obstruction to the mixed chain.

## Reproduction

Use a new sibling directory for fresh outputs. Keep the original relative locations of Coupled transfer, Volume transfer, Replica exchange and their dependencies. With Python including NumPy, Zig cc, and OPENBLAS_NUM_THREADS and OMP_NUM_THREADS set to 1, use these commands. The first three are the exploratory stages. Native files copied from Volume transfer are checked for equality by build.py.

    python -B study.py
    python -B pilot.py
    python -B analyze.py pilot
    python -B build.py <path-to-zig.exe>
    python -B run.py qa
    python -B replay.py
    python -B run.py mixed
    python -B analyze.py

The initial independent Thin smoke test used 3,000 attempts with seed 2288. It is excluded from every comparison. The measurements use the predeclared schedules in PLAN.md, PILOT.md and NATIVE.md. Trial timing depends on machine load and compiler. The saved reference runs and papers were left untouched.
