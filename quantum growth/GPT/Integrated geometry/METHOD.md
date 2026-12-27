# What is integrated and what is assumed

26 December 2026 · [Report](RESULT.md) · [Run instructions](RUN.md) · [Original gate](PLAN.md)

## Scope and data flow

The state is a vector of region counts. Their amplitudes evolve with the nearby-rank Hamiltonian. Given a snapshot, an added decoding rule constructs tetrahedra from the present counts. Graph measurements are functions of that snapshot. All the spatial links can be reconstructed each time. The Hamiltonian sees the region counts and their fixed coarse adjacency, but no property of the decoded tetrahedra. This is a one-way interface.

The rigorous limitation is simple. Let F and G be any two deterministic spatial decoding rules. Attach a graph register by the isometry |k⟩ ↦ |k⟩|F(k)⟩. On the image the encoded evolution intertwines exactly with the count evolution. The same holds for G. As long as H is unchanged on counts, all count probabilities agree at all times. A geometric observable evaluated on F(k) need not equal its value on G(k). The comparison supplies a quantitative example. Choosing one decoding rule would be an additional postulate. Neither the success of one choice nor the failure of another measures the weight of microscopic geometries.

### Assumption ledger

| Layer | What was used | What remains open |
|---|---|---|
| Coarse starting structure | Periodic cubic graph of 27 marked regions with six neighbours each, or a two-region benchmark with one neighbour | Selection of the coarse relationships and evolution of that adjacency |
| Renewal | No measurement of occupied slots, common background in the decoded frame | Variable-size microscopic implementation and history storage, as in [First export](../First%20export/DERIVATION.md) |
| Dynamics | One addition or removal, reciprocal amplitudes, aligned contributions of different gaps, half strength for supported lateral ports and the fixed diagonal price | [Port construction](../Port%20returns/RESULT.md) is conditional. A full spacetime vertex and calibration to vacuum energy are absent |
| Initialization | Broad aligned Gaussian packet with alternating phase in the original basis, no boundary energy filter, finite unitary evolution | Neither unique nor implied by minimal history. The time parameter is dimensionless |
| Decoding | One count unit becomes a marked point, with seeded reference locations, a periodic 3D topology and one of two tetrahedral fillings | A point is not a four-face cell. Each decoded tetrahedron is a cell for the purpose of the probes. The number of cells added per point varies. No microscopic channel-area, edge-metric or four-dimensional causal audit is claimed |
| Measurement | Unit graph steps and equal conductance, tetrahedron count as a volume proxy | Physical lengths, competing shapes at one count, clocks and a geometry-dependent transition amplitude |
| Numerics | Product variational approximation for the 27-site screen, full finite-state pair reference, repeated low-rank compression on two sites | Correlated evolution on many sites, finite-size scaling and continuum control |

The paper's vacuum term could not be inserted independently without postulating its conversion into the port generator. The earlier [homogeneous bridge](../GROWTH_BRIDGE.md) and [local classical action](../Local%20expansion/METHOD.md) describe different state spaces. They are not added to the Hamiltonian. The control r=1 turns off only the residual port price. It cannot be advertised as a physical Λ=0 calculation. This mismatch is a failed integration requirement. It would be easy to obtain a desired expansion by evolving an additional scale variable with its own equation.

## 1. Evolution

Use g=1 and dimensionless time τ. In the parity-transformed basis the operator and insertion amplitude are

    H = −2r V + C+C†,    V = Σ_i (k_i+1)
    C|k⟩ = Σ_i a_i(k) |k+e_i⟩
    a_i(k) = [k_i+1 + ½ Σ_{j~i} min(k_i+1,k_j)] / (1+z/2).

This is the original −A convention conjugated by (−1)^V. Spatial measurements are diagonal and unchanged. There is no target expansion rate, rate estimator, friction or fitted smoothing term inside the updates. The original price is r=0.99. The r=0.85 comparison is an explicitly different Hamiltonian. Their durations are different, so compare ratios within each case.

At t=0 region i has transformed amplitudes proportional to exp(−(k−K_i)²/(4 K^(2/3))). For the uneven periodic start, K_i=K(1+0.12 cos(2π(x+y+z)/3)). A one-site product ansatz has p_i(k)=|f_i(k)|² and u_i(k)=2 Re[f_i(k+1)* f_i(k)]. The energy functional has a diagonal −2r term per unit and a sum of u_i(k) times the neighbour-averaged a_i. Its complex derivative gives a tridiagonal hopping

    h[k+1 + ½ Σ_{j~i} Σ_l p_j(l) min(k+1,l)],     h=1/(1+z/2),

and a diagonal

    −2r(k+1) + (h/2) Σ_{j~i} Σ_l u_j(l) min(l+1,k).

The second term is the response when another site moves. Subtract each local generator's expectation to remove its scalar phase. Time integration uses DOP853. The possible local states at each region retain all heights to the cap. The product manifold discards entanglement. With this initialization the 27 region vectors reduce exactly within the product ansatz to three classes of nine. Each site sees three members of each other class. The two-region validation uses degree one and no replication. This symmetry only explores the chosen modulation.

For the entangled reference the two-site generator is built from [seed.py](../Three%20dimensional%20growth/seed.py) with a triangular cap on total extras. Exponentiation uses Chebyshev polynomials and Bessel coefficients on a spectral row-sum enclosure. The shifted energy origin is a removed global phase. Checks include norm and energy, comparison to the saved earlier means and cap 320 vs 448. At 448 the basis has 101,025 states. Reported rank and height correlations refer to this finite model.

If X and Y are the two counts, exchange symmetry gives Corr(X,Y)=(Var(X+Y)−Var(X−Y))/(Var(X+Y)+Var(X−Y)). Large fluctuations in total count can coexist with nearly matched neighbouring counts. The reduced solver can then make the geometry appear far quieter than the entangled calculation.

## 2. Reversible spatial decoding

The main arena is a unit periodic cube split into 27 reference subcubes. Each has its own stream of uniform random marked points. The seed, regional address and local rank fix the coordinates. Occupation takes a prefix of the stream. In the pair control the cube has two equal halves. The seed remains fixed across sampled times. These are standard spatial tetrahedral complexes with four distinct neighbours across the four faces of every tetrahedron. They have not been certified against the stronger paper-specific decorated web constraints.

* **Refill.** Periodic Delaunay reconstruction. An insertion replaces the cavity of tetrahedra whose circumspheres contain the added point. The code rebuilds deterministically. With continuous marks degeneracies have probability zero.
* **Split.** Freeze a common initial Delaunay core. In a fixed rank order replace the containing tetrahedron by the four cones over its faces. A worklist locates each further point. All old boundary faces survive. The count-only test freezes the original population. The 27-region diagnostic freezes eight vertices per region so counts can fall as well as rise. A lower cutoff on core size limits this second rule's domain. No main evolution is reflected at that core.

Reversibility means that adding a regional mark and then removing it recovers exactly the canonical triangulation of the original marked set. It is checked by a fingerprint invariant under periodic translations and simplex order. The inverse may require rebuilding later insertions. No claim of a single reversible local four-dimensional filling follows.

Periodic copies are included until the largest radius of a retained circumsphere is below the padding width. For locating new points in translated core tetrahedra twice that radius is required. A circumcentre in the fundamental cube selects one representative. Tests check unique periodic representatives for the core, face multiplicity two, four distinct neighbours, connectivity, coverage of all marks, total reference volume, zero Euler characteristic and three independent windings. Topology comes from periodic Delaunay followed by subdivision. Summed reference volume is a coverage check and is identically one. A physical expansion in that coordinate volume is never claimed.

## 3. Measuring length through relationships

The dual graph has one vertex per tetrahedron and one undirected bond per face. All bonds have unit weight. No Euclidean edge length is read by either probe.

1. Mean hop distance averages shortest paths from 48 uniformly sampled dual vertices to every vertex, including the source.
2. For each periodic direction a label W_e records the integer image shift when crossing each face. With oriented incidence B, solve BᵀB φ=−BᵀW. Then D=(W+Bφ)ᵀ(W+Bφ)/N is the minimized winding cost per tetrahedron. Changes of representative add an exact gradient to W, which the minimization removes. Each eigenvalue λ gives an effective diffusion length 1/√λ up to a common constant. Report their geometric mean and longest/shortest ratio. This is a static long-wavelength transport measurement. It neither simulates a graviton nor determines light speed.

For matching counts compare ratios of means over three seeds. The target is the cube root of the ratio of mean tetrahedron counts. For a broad distribution of counts this differs from the mean of the per-outcome cube roots. Both are reported in the pair diagnostic. A 3D exponent is expected in the refill construction from the prior placement rule. Comparing to the face-preserving rule tests sensitivity to that assumption. Neither test derives spatial dimension from unstructured capacity.

## 4. Sampling and compression

The 27-region diagnostic couples marginal samples across time with the same regional uniform variates and three seeds. The exact pair diagnostic draws 24 stratified quantiles of the joint distribution, sorted by total then second height, at three times for each r. The same quantile and reference seed are used for a given sample across times. These are coupled snapshots, not individual measured paths or unitary histories. Ratios of length means have sampling error. The reported tiny point estimates at the original setting do not resolve a nonzero sign.

For a pair with amplitudes ψ_kl, extend by zero beyond the total cap, compute a singular value decomposition, and retain the first D terms. The sum of their squared singular values is retained probability weight before the triangle is reimposed. The snapshot test uses the exact solution at every time. The restart test propagates from the previously compressed state, forces the triangular support, normalizes, and repeats. The mask can increase matrix rank. D is the number of stored terms plus a known mask, not a theorem on the Schmidt rank after projection. Between checkpoints the full matrix is propagated. The compression is a numerical approximation and is not itself exactly reversible or energy conserving.
