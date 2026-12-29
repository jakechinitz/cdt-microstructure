# Where the capacity labels can live
26 December 2026. Read-only audit of the existing equal-length webs.

## The two weights in the full paper

Section 24.1 (line 2617) identifies a cell with boundary data on a spatial tetrahedron. Its four spatial triangles carry labels and each belongs to two cells. J.1 (13223) protects this with a foliation filter. Section 24.2 and J.2 (13229–13238) describe a joint geometry and capacity measure. Each face label has base measure 1/7. With E the closure energy plus collision penalty, the centered multiplier is

    exp(β μ N_cells) E_uniform[exp(−β Σ_c E_c)].

The reported implementation uses a soft collision penalty 3, an unoriented shared label, and measures μ by thermodynamic integration. Strictly distinct labels are a separate hard limit. For the sliced construction N_cells = N₄₁/2. In the current unsliced code that identity cannot be imported. At fixed total N₄ the number of candidate spatial tetrahedra varies. Even a constant per tetrahedron can affect relative odds.

J.10 (13568–13641) gives κ₀ = 2 ln 2, Δ = 0 at equal lengths. It reports the sliced bare test failing its volume-pair criterion at N₄₁ = 40,000 with a reference passing. It flags the capacity measure as an open alternative. The same curvature coefficient does not make it the same ensemble as the unsliced calculation. Q.11b (20115–20252) and J.12 (13815–13823) also give a distinct normalized construction in which the vacuum packet contractions are unity and the angular and volume weight is complete for the selected geometry. Its connected integer-channel example has α = 7. Multiplying the J.2 decoration into every model as a mandatory correction is unjustified. The last control measured only the bare equal-length angular branch.

## Local diagnostic for the unsliced extension of 24.1

Suppose all spacelike tetrahedra host cells and all their triangles must be shared by exactly two such cells. Assume the existing six-type simplex catalogue, a closed manifold, and the sampler's existing causal cone check. For a spatial triangle f let d(f) count those tetrahedra. Let b(f) count incident 4-simplices with exactly one timelike edge, opposite f. The latter type is K₁₁, called K11 in the data.

**d(f) = 2 + b(f).**

Take the cyclic link of f. A link vertex is blue when it makes a spatial tetrahedron with f and red otherwise. The four sign transitions required by normal_test give two blue runs. A run of length n contributes n−1 blue-blue edges. Hence the number of blue-blue edges is d(f)−2. Both endpoints of each such edge are spacelike to f. The simplex cannot be all spacelike, so its only timelike edge joins those endpoints. Conversely every K₁₁ has a unique opposite spatial triangle and contributes one blue-blue edge there. This proves the local formula. Summation gives

    4 N_spatial_tet − 2 N_spatial_tri = N_K11
    2 N_spatial_tet = 2 N_K11 + N_K12 + N_K13 + N_K14.

Thus excluding K₁₁ is necessary and sufficient for exactly this triangle incidence condition on the accepted class. A proposal starting from a legal web can test only the added simplices. This says nothing yet about connectivity of the remaining move graph, lower-dimensional links within the spatial subcomplex, a preferred clock, or a globally valid slice. If another rule selects only some spatial tetrahedra as cells or identifies entire runs, the counting problem changes.

## What the saved data show

The local identity passed for all 13,136 spatial triangle instances across the initial and final webs in Counting control. The summed identity passed at all 7,212 logged checkpoints. All 12 starts had the two-cell property. All 12 runs violated it by the first recorded ten-sweep checkpoint. Only 26 of 7,212 checkpoints satisfy the property, including the 12 starts. None of the 12 final webs satisfies it.

| Endpoints | Spatial triangles with more than two tetrahedra | Total extra incidences per web |
|---|---:|---:|
| Counting only, six webs | 26–54 per web | 28–64 |
| Angular weight, six webs | 163–238 per web | 276–350 |

One full-weight web has ten tetrahedra at a single spatial triangle. Even a threefold incidence cannot be repaired simply by pairing all participants. In this setting an isolated five-tetrahedron label calculation is a useful motif check. The adjacent tetrahedra may also depend on the same labels. An independent price per neck would require a factorization proof.

Next check whether the existing moves can leave a sliced seed and change shape while preserving the two-cell condition. Do that before any coupled sampling. Keep the counting and full controls separate and check whether orientation defects survive. A locally admissible example alone will not prove sufficient mixing.

Sources are the current full paper, the Counting control archive, Simplex without slices/causal.py and Claude's Weight or counting/labels.py. Run incidence.py then test_rule.py in a fresh sibling of Counting control to regenerate the two CSV files without running the sampler.
