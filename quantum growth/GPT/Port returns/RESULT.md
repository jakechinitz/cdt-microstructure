# Renewal at a blocked port

26 December 2026 · [Initial plan](PLAN.md) · [Added locality test](scope.md) · [Checks and code](RUN.md) · [Earlier return study](../Return%20phase/RESULT.md)

**A fixed energy per unit can come from the directed port count.** This requires equal total coupling per port, including an unused one. The complete renewal theorem alone leaves that coupling open. The construction gives a reversible candidate and a direct test of where its locality fails.

## The level-neighbour question has a simpler answer

I previously said a fixed price requires one more virtual opening at every level pair. I had fixed an absolute energy baseline unnecessarily. Subtracting one channel from every neighbouring pair leaves all relative phases unchanged when the underlying graph of stacks is fixed.

For neighbouring stacks with k and l extra units, the earlier link rule has this many lateral contributions to moves, including their reverses,

    M(k,l) = 2 min(k,l) + 1[k ≠ l].

There are k+l actual lateral port positions facing that neighbour, one per extra unit on each side. The number left over is exactly

    k+l − M(k,l) = max(0, |k−l|−1).

**A level pair needs no extra return. Neither does a one-step difference.** The first exposed rank of the taller stack can help a new neighbour form. Further exposed ranks have no place to attach on this step. That is where the return-only channels can live.

![Port counts and equal-volume comparison](ports.png)

In the earlier calculation the count was max(1,|k−l|). The extra one per pair is a scalar in the leading effective generator. This correction depends on which graph is fixed. If the set of underlying neighbour pairs changes, the difference h times their number need not be constant. At finite virtual gap the exact spectral correction is nonlinear. I do not extend the equivalence to arbitrary gap or a changing base graph.

## What the complete vertex supplies

For a single-family patch a stack of k inserted events has k+1 axial gaps and k possible removals. It has k positions on each lateral side. On a regular base graph with B stacks and z neighbours per stack, V=B+Σk gives

    total opening strength in units of h
    T = Σ_i (2k_i+1) + Σ_edges (k_i+k_j)
      = B + (2+z) Σ_i k_i.

On the directed tetrahedral construction z=6. The three remaining families each have an incoming side and an outgoing side. Hence there are eight positions per added event plus one seed gap per base stack. This counts both ends of a process involving four families. It does not give a tetrahedron eight independent spatial faces. Missing arrows count as available port positions only under the postulate below.

**Added dynamical postulate.** Each incoming and outgoing position can participate coherently during renewal with the same total squared coupling divided by excitation energy h. A position unable to complete a move can open and close locally. The reversible opening is cleared before history export. The background gap supplies the first insertion.

In the common-gap construction let M denote the matrix of amplitudes from geometries into temporary states, distinct from the scalar count above. A column shared by two geometries gives a transition. A column owned by one returns to that geometry alone. The effective energy to leading order is −h M M†. Its diagonal is −hT. With the same leading kinetic scale g=h(1+z/2) used in the previous comparison,

    −hT + εV = (−2g+ε)V + h(1+z)B.

This is the fixed-price branch up to a common phase. The coefficient −2g follows from the incidence count under these assumptions. The residual ε, overall clock scale h and validity of a fast virtual sector still need independent input. I kept ε/g=0.02 for continuity. It is not a prediction of dark energy.

The price belongs to a port across all its possible uses. Giving every possible insertion independently enough strength for every contact would overspend it. At a maximally supported insertion the earlier hopping is h(1+z) per gap. For two endpoint vectors each normalized to a common squared budget C, the overlap is at most C. Such an independent prescription would require C ≥ h(1+z), above g for z>0. It would move the price outside the earlier smooth growth band if the entire diagonal came from that budget with the same small ε. Sharing the contributions across neighbouring events avoids that particular obstruction.

## Two choices for routing the ports

**Recovering the prior operator.** On the side of a stack of height k looking toward l, rank r runs from 1 to k.

* If k≤l, assign the port to removing its own rank r.
* If k>l and r≤l+1, assign it to inserting at position r on the opposite stack.
* Otherwise its only role is a return.

This is a bijection with all the earlier lateral contributions. For example an insertion into k<l at any of the k+1 gaps receives a contribution from that rank on l. In the new state k+1≤l, the inserted rank can remove itself through exactly the same channel. Axial channels are paired similarly. The measured 3 to 2 strength for the original gap and tip survives in this routing as a consequence of the hypothesized link coupling.

**Locality obstruction.** A deep matched rank cannot see which top is higher. Ladders of heights (K,K) and (K,K+1) agree on any fixed neighbourhood sufficiently far from their ends. In one case the contribution to adding in the first stack is zero, in the other it is needed at every insertion position. Even an aggregate comparison changes that directed addition strength by order K while only a bounded number of bounded local terms near the end can change. This excludes a memoryless finite-radius implementation of that strength by local contributions in these ladders. A previously propagated height signal, a more general coherent operation or additional links can change the premise.

**A nearby-rank replacement.** Split each lateral port's squared coupling equally between its two uses. One half supports removing its own rank if there is an opposite partner. The other half supports adding opposite if the previous rank exists there, including the base. An unsupported half returns. The two endpoint amplitudes are each 1/√2 in units of the original opening, so the resulting hopping is 1/2. This is a new symmetric choice. Equal splitting has not been forced by H.8.

For site i the addition strength becomes

    A_i(k→k+1) = h[(k+1) + ½ Σ_j min(k+1,k_j)].

Each contributing gap r has the correct reverse when rank r has just been inserted. Each side now contributes for contact at the insertion rank even if the net number of side links stays unchanged. This changes the original net-link postulate. The same clean gap and tip with two versus one supporting side now predict 2h versus 1.5h, a ratio of 4/3. The earlier law predicts 3/2. The common diagonal survives.

This local contact check needs only the link at a rank and the link at its predecessor. Reconnecting all old strands after inserting in the middle, coherently identifying the intermediate states across frames, and realizing those changes in one causal tick remain separate problems. There is no proof of fully local spacetime evolution here.

## What the calculations show

I enumerated all 495 marked four-stack states through eight additions, checked 12,284 directed contributions of the prior law against their reverses, and built both intermediate-state matrices explicitly. I also checked 78,125 degree-six neighbourhoods, 50 periodic three-dimensional arrays and six directed patches with the existing web constructor. The latter tests verify link incidences. They do not simulate full four-dimensional histories.

The comparison uses the same kinetic normalization, same price, removal operator and initial states. Unevenness at equal volume is the conditional mean sum of absolute neighbouring height differences divided by V.

| Test | Prior routing | Nearby ranks |
|---|---:|---:|
| Two bare stacks, mean volume at gt=5 | 18.70 | 15.39 |
| Unevenness at volume 20 | 9.79% | 10.43% |
| Unevenness at volume 40 | 6.85% | 6.00% |
| Six-unit head start, probability initially shorter stack is level or ahead at gt=3 | 66.1% | 49.0% |
| Four bare stacks on a cycle, mean volume at gt=2 | 7.91 | 7.05 |
| Four-stack unevenness at volume 12 | 0.432 | 0.473 |

At 12 units the equal-strength four-stack control gives 0.808. The nearby-rank result is 41.4% lower. That volume carries 2.44% probability under the new rule at this time. The 40-unit two-stack result carries just 0.41%. The conditional bins are not a time sequence. The nearby-rank simulation grows more slowly. No de Sitter or dimensionality claim follows from these runs.

There is an analytic check on the sign. In the split rule each pair loses |k−l|−½1[k≠l] from its total available lateral strength. The associated row sum is

    D = 2gV − gB − h Σ_edges [1 + |k−l| − ½1[k≠l]].

The bracket is always at least |k−l|. From a bare start and q=−2g+ε<0, conservation of energy gives |q|(⟨V⟩−B)≤⟨D⟩. If mean volume grows without bound, the ratio of expected total neighbouring difference to expected volume is eventually bounded in limsup by ε/h. This is a one-way implication. It does not establish continued growth.

## What is recorded and what remains open

The Q.11 vacuum has enough local states to illustrate temporary flags using old and fresh bonds. I constructed four mutually orthogonal, equal-energy states of a two-copy bond that preserve total virtual occupation. They can label the two possible uses at both ends. Transferring an occupation between the old and fresh copies is an added interaction. If the excited labels are left in the exported record, orthogonal alternatives cease to interfere. The construction requires restoring the common reference before exporting the old register. For an exposed position without a physical partner, a coherent purifying reference must also be supplied. The full reset theorem does not guarantee that operation.

**An exposed port can make a closed excursion using the blank history slot of H.8 before the usual export.** I constructed the unitary and checked that a single exposed port returns the blank and the old state exactly, up to a phase, without a spatial partner. A small joint model with shared and blocked openings gives the intended generator in a controlled pulse limit. [The register calculation](RUN.md) distinguishes that limit from a single native tick. The blank must be available during the event and the common intermediate must be accessible from both geometries. Neither is implied by the final reset channel. A blocked port allowed to do nothing is also compatible with complete replacement. In that case the fixed price does not follow.

Claude's latest note is right about the single weight in Q.11b. These mechanisms are candidate real-time generators. Multiplying the paper's complete Euclidean history weight again by the number of changed links would double count. No such factor was inserted here.

[Verification and limitations](RUN.md) · [Directed patch counts](web.csv) · [Projected matrices](projected.csv) · [Matched volume test](sizes.csv)
