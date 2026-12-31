# Can renewal and path entropy select three channels?

Independent audit, 31 December 2026. Covers the second and third passes of [Claude's note](../NOTE.md). No use of gravity, phase, stuttering or volume-profile outcomes to select a value. The current paper and running simulations were left untouched.

**Verdict.** Complete renewal is compatible with a one-channel mixed face. The paper maximizes label-path entropy conditional on a specified marginal. Choosing the regulator that admits the most distinct geometries per physical four-volume is an extra principle. For that proposed principle there is a direct counting inequality, independent of the calibration runs. It favors the smallest admissible ratio, including one if allowed.

## 1. A renewed face with g = 0

C.8 (5213–22) counts complete records. A balanced four-port graph with N cells has 2N shared faces covered once by N/2 owners. H.8 (6982–7004) replaces the present register, exporting the old data reversibly. In Q.11 (19811–26, 19848–62) the correlated version is explicitly defined on a given graph Γ. For an external reference X, a purification of the fresh state implements

\[
 |\psi\rangle_{XA}|\Psi_{\Gamma,*}\rangle_{FR}|0\rangle_H
 \longmapsto
 |\psi\rangle_{XH}|\Psi_{\Gamma,*}\rangle_{AR}|0\rangle_F .
\]

This is a register permutation on the stated input subspace. The new present A factors from X. H retains the old state and its correlations with X. Each new link carries the whole correlated one-copy pair, with reduced state \(I_2/2\) on a half-link. Resetting the two ends independently would destroy this state. The construction consumes fresh logical resources and history storage as in P.9. Their physical source remains open. The input and output have identical port counts and incidence. Even if the fresh register is called a new cell, it replaces an old one. This supplies no additional exposed facet.

For a patch with t mixed faces and c independent internal cycles, the incidence count gives

\[
 4+t(r-1)=4V-2E,\quad E=V-1+c,\quad V=1+t(r-1)/2+c .
\]

For a tree, \(g=(V-1)/t\) is the mean number of extra encoding nodes per mixed face. It counts neither replacements nor elapsed ticks. With r = 1 all tetrahedron types use one primitive node and the same seven-dimensional spin-three intertwiner space. The patch map can be the identity, so the Q.11b normalized interface contraction is one. A ring of m regular Euclidean four-simplices has one-channel factor \(2\exp[-bm\arccos(1/4)]=\exp[b\delta]\), \(b=\ln2/(2\pi)\). No extra face channel is needed for the trace.

### Finite example

Take the boundary of a four-dimensional cross-polytope, a spatial three-sphere with 16 tetrahedra. Each tetrahedron selects one signed vertex on each of four axes. Across the face missing axis j, flip that sign. Each cell has four distinct neighbours. The parity of the four sign bits partitions the dual graph into two sets of eight owners and partners.

Take the product with an interval. Give each tetrahedron the same axis order. At interface k its first k vertices are on the lower boundary and the others on the upper. Consecutive tetrahedra in this construction have a five-vertex union, producing the four simplices of each prism. The common axis order agrees on all prism walls. Both spatial boundaries are closed. The intervening stepped interfaces are Euclidean bookkeeping cuts. They carry no assumption of an extra Lorentzian time slice or a tick per cut.

| Check | Result |
|---|---:|
| Four-simplices | 64 |
| Tetrahedral walls incident to one simplex, all on the two boundaries | 32 |
| Walls incident to two simplices | 144 |
| Mixed triangles with a single cycle of length 4 / 6 | 96 / 16 |
| Mixed faces on the five successive interfaces | 0, 24, 32, 24, 0 |
| Complete four-face owner records per interface | 8 |
| Largest one-channel trace discrepancy | \(2.23\times10^{-16}\) or less |

At k = 2 all 32 faces are mixed. For a concrete classical input on a face missing axis j (0 through 3), use j−3. Replace with 3−j. Copy the complete old block to history by permutation. The code verifies that every record is injective, every shared face is replaced once, and the old labels are exactly recoverable. For a specific example take the face on positive axes 0, 1, 2 at k = 2. Its first two vertices are below and its third is above. Its incident cells are the all-positive cell and the neighbour with the last sign flipped, with the even cell performing the replacement. The displayed labels both happen to be zero on this face. A fresh draw can repeat a value. On the face missing axis 1 the value changes from −2 to +2.

The chosen label values illustrate bookkeeping. The memoryless channel follows from the permutation with a fresh state independent of the input. For a literal classical shared-label reading one can even realize exact single-site exchangeable marginals with full support. Let \(p_s>0\) be the desired distribution on unordered four-sets. Take the uniform law on all proper seven-label edge colorings of this dual cube. Its site four-set marginal \(q_s\) is the same at every site and its conditional port order is uniform by symmetry. Mix this law with probability \(\epsilon<\min_s p_s\) and otherwise choose a global four-set with probabilities \((p_s-\epsilon q_s)/(1-\epsilon)\), then assign it in random order to the axes. Every site has the desired marginal, every allowed coloring has positive probability, and successive whole drawings can be independent. A fair orientation can be supplied separately. This example permits spatial correlations. It need not equal a specific interacting Gibbs law on the graph. The Q.11 quantum bond construction above is separate from literal shared seven-valued readouts.

The carrier and the angular trace work even if renewal is demanded on this mixed interface. The paper does not prescribe that identification. This is a counterexample to a local necessity claim. A complete Lorentzian dynamics for arbitrary changing graphs would be a stronger result.

## 2. What is maximized?

The precise result is H.4 (6630–39, 6688–93), with the quantum channel in H.8. H.2 describes the dressing Hamiltonian. For prescribed marginals,

\[
 H(B_{1:T})=\sum_t H(p_t)-D_{\rm KL}(P\Vert \prod_t p_t).
\]

This fixes the independent replacement law in the stated process. For each fixed geometry G the conditional version applies with \(p_{t,G}\). Any probability law \(\pi(G)\) combined with the maximizing conditional redraws satisfies that conditional identity. It does not determine \(\pi\), much less a competition across different regulator choices r. A geometric maximum-caliber problem would require defining the sample space, constraints, reference measure and physical budget. Successive geometries also have gluing constraints.

Q.11b (20248–60) sums \(W(G) z_{41}^{N_{41}}z_{32}^{N_{32}}/C(G)\) over compatible relabelling classes. The paper explicitly leaves the domain, volume treatment and symmetry factors to the selected host. It distinguishes event placement within a geometry from selecting a measure over geometries. Counting raw webs, computing the entropy of this weighted measure and maximizing label-path entropy are three separate operations.

## 3. Testing the proposed ceiling

In engine convention take \(N=N_{41}+N_{32}\), \(A=\kappa_0+6\Delta\), \(S=-A N_0+\kappa_4N+\Delta N_{41}\). With \(x=N_{32}/N_{41}\) and \(y=N_0/N_{41}\), the script in the note uses

\[
 \widehat s=\kappa_4+\frac{\Delta-Ay}{1+x}.
\]

This is the action per piece at the supplied ratios. I reproduced the numbers using the original October inputs for r = 1 and independently reading the last half of the archived profile files every 50th record for r = 3 and 5. Only counts and the volume coupling enter.

| r | Action per piece | Per event volume, Euclidean | Per event volume, Lorentzian |
|---|---:|---:|---:|
| 1 | 0.802 | 3.211 | 1.835 |
| 3 | 0.767–0.777 | 0.847–0.857 | 0.788–0.798 |
| 5 | 0.671–0.692 | 0.450–0.464 | 0.439–0.452 |

For \(P(G)=e^{-S(G)-U(G)}/[C(G)Z]\) with volume restraint U, Shannon entropy is \(\langle S+U+\ln C\rangle+\ln Z\). At fixed total N, shifting κ₄ by any constant changes the proxy by that constant while every normalized probability and the raw count stay unchanged. A critical-pressure argument can justify an asymptotic action estimate for typical states if the normalization contribution per piece vanishes and the ensembles agree. That is an additional limit to establish. Even then the entropy of a nonuniform distribution need not equal the log of the whole support.

There is a valid ceiling argument for an actual thermodynamic critical coupling. At Δ = 0 and \(A\ge0\), the abscissa of convergence is

\[
 \kappa_4^c(A,0)=\limsup_N N^{-1}\ln\sum_{[G]:N} e^{A N_0(G)}/C(G).
\]

This bounds the exponential rate of the symmetry-weighted count on the same domain. For connected simplicial manifolds an automorphism is determined by the image of one ordered four-simplex, since the rest is forced across adjoining walls. Thus \(C\le120N\), harmless at exponential order. But the [October report](../../../cdt_native_point/measure_test_2026-10-08/REPORT.md) gives volume-feedback **pseudo-critical** values 0.906 at 8k and 0.887 at 40k. Neither is a certified asymptotic upper bound. Even granting 0.906, division by the minimum r = 5 volume 1.363441 gives 0.664495 in the Euclidean convention. The comparison would also need a lower bound for r = 3.

## 4. A direct inequality that avoids the calibration

Assume a common combinatorial domain of causal triangulations for the compared r, fixed spatial scale a, a common unit of physical volume, and a count once per web or with the same positive symmetry weight. Inclusion of the larger-r domain in the smaller-r domain suffices. Compare cumulative counts \(\Omega_r(V)\) up to four-volume V. This choice avoids exact-volume arithmetic incompatibility between regulators. It does not fix the same proper duration as well.

J.12 (13791–96) gives the two volumes in units of \(a^4/96\) as \(\sqrt{8\alpha\pm3}\) and \(\sqrt{12\alpha\pm7}\), plus for Lorentzian magnitudes, with \(\alpha=(1+3r^2)/4\). For \(j>i\), let \(q=\max_{\text{types}} V_{\rm type}(i)/V_{\rm type}(j)<1\). The same abstract web occupying volume at most V at j occupies at most qV at i. The identity injection proves

\[
 \Omega_j(V)\le\Omega_i(qV),\qquad
 s_j\le q s_i,\qquad s_r=\limsup_{V\to\infty}\frac{\ln\Omega_r(V)}{V}.
\]

| Larger vs smaller r | Euclidean q | Lorentzian q |
|---|---:|---:|
| 5 vs 3 | 0.596410 | 0.622281 |
| 3 vs 1 | 0.307148 | 0.456937 |

For every r ≥ 5 the first bound only strengthens. It is strict for finite positive entropy density at the smaller r. No fitted κ₄ is used.

Positive exponential growth is easy to exhibit on the ordinary unrestricted sliced combinatorial domain. For even n start with a bipyramid over an n-cycle (two cone tips). Subdivide n/2 independently chosen upper triangles by a new vertex inside each. The two tips have degrees 3n/2 and n. Removing the degree-three vertices recovers the cycle and the chosen word up to dihedral symmetry for sufficiently large n. Suspend this two-sphere to a three-sphere. Three vertices have maximum degree \(3n/2+2\) after suspension. The suspension vertices are the unique nonadjacent pair among these three. The three-sphere has 6n tetrahedra. Take ordered product slabs around any fixed time circle of at least four steps. With the causal edge types retained, a spatial slice recovers the three-sphere. There are at least \(\binom{n}{n/2}/(2n)\) distinct spatial choices at volume linear in n. This lower bound assumes these product histories are admitted. Finiteness of the full exponential rate remains an assumption.

The inequality explains why raw counting rewards finer resolution even in the absence of any gravity. It need not hold for the r-dependent angular weight, a fixed physical time window, extra multiplicities of microscopic states, or a quotient identifying different regulators as the same physical history.

## 5. The third-pass premise

Postulate I (371–77) identifies the continuum geometry with the capacity substrate. It does not require the integer on an isolated Euclidean triangle to encode the entire causal relation. P.8–9 (18700–06) place orientation in the export and record structure. Equal-dimensional input and output registers can still be distinguished by which one is exported. This gives time orientation without by itself deriving a global slicing.

Q.11b (20119–39) expressly separates the Euclidean facet count from a Lorentzian timelike area spectrum. Even at α = 1, Lorentzian spacelike and timelike squared edge lengths have opposite signs. In a mixed triangle the two cross edges have squared length \(-\alpha a^2\). Its Lorentzian area magnitude is \(a^2\sqrt{4\alpha+1}/4\), so its ratio to the spatial area at r = 1 is \(\sqrt{5/3}\), despite equal Euclidean counts. This illustration assumes the causal types are supplied. It does not derive the types from counts.

Requiring the **single Euclidean channel count alone** to distinguish the two triangle types is a possible new postulate. With one spatial channel, odd mixed count, that distinguishability premise and maximization of the finite raw count rate above, three follows. The last two premises are additional. A more direct way to state the same choice is to adopt the smallest strictly anisotropic odd bundle. No conclusion about an assumption advantage over CDT follows from this calculation alone.

## Reproduction

[Code](check.py) and [results](results.json). Run **python -B check.py --math-only** for the slab and inequalities, or **python -B check.py** for the archived action estimates as well. Both print to standard output. The paper line references use the full TeX source with SHA-256 4C008A8200853B56F3182DA427BB9FB96B68D2499F02DB80DD7CC1B6FD11E1AB.
