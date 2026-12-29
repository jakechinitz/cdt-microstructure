# A fixed wall count and a free shortest loop

26 December 2026 | Native equal-length histories | Four independent random seeds at target 1,024

**The web held together in the short fragmentation test. The four starts did not converge.** The two initially layered histories entered contact at sweeps 20 and 22. Neither returned to layers. Both contact starts stayed in contact. Shorter routes around the periodic direction became accessible to almost every vertex. A small subset of vertices accounts for every shortcut.

![Shortest loops and control searches](loops.png)

## What was fixed

Every start had ten net spatial wall crossings per turn around the periodic direction, D = 10. Local updates preserve that integer on the chosen closed product topology. There was no lower or upper cut on L, the fewest undirected graph edges needed to wind once. In particular, a long loop was eligible. The shortest loop need not be a path that a causal signal can follow.

This is the previous paired-face model with the equal-length angular term, one channel, the same proposal probabilities and the same contact bridge. A spatial triangle having two owners throughout a history remains an extension of the paper. The ensemble allows spatial sheets to touch. The symmetry convention is unchanged. For M four-simplices and n vertices the log weight apart from counting remains

    n ln 4 − 0.8 M − 0.02 (M − 1024)².

The last two terms are the prior volume control. No coupling was chosen from the results. The starts came from prior near-target runs, so the two starts in each class have related preparation. Each chain ran 6,000 sweeps of 1,024 attempted updates, totalling 24,576,000 attempts. Computational sweeps do not measure cosmic expansion.

## Decisions against PLAN.md

The table gives averages over the final 150 stored histories per chain. Typical loop is the median of the shortest loops through individual vertices, averaged over histories. Largest measures the share remaining in the biggest dual component after cutting all spatial missing-four-simplex boundaries. Busiest is the fraction of four-simplices incident on the most crowded vertex.

| Start | Shortest loop | Typical loop | Vertices below 10 | Largest | Busiest | Mean dual distance |
|---|---:|---:|---:|---:|---:|---:|
| Thin | 7.07 | 7.49 | 99.76% | 99.55% | 14.55% | 10.63 |
| Spread | 7.07 | 7.73 | 99.97% | 100% | 13.96% | 10.86 |
| Contact A | 6.43 | 7.27 | 100% | 98.38% | 17.89% | 9.55 |
| Contact B | 6.33 | 7.17 | 99.98% | 97.22% | 19.90% | 9.81 |

* **Fragmentation passed.** Each late mean and endpoint exceeded 50%. Every endpoint was at 100%. The alternative cut that includes nonspatial boundaries still gave late means of 90.2–98.4%.
* **Exploration failed.** The 756 accepted bridge moves included many local resolutions but no return to a completely layered history. L went up 36, 30, 27 and 38 times respectively between consecutive ten-sweep readings. No such reading returned to ten after L dropped below ten. Brief visits between readings could be missed. All class changes were recorded by the sampler.
* **Agreement failed.** Rank-normalized split and folded R-hat was 1.31 for L, 1.15 for the typical loop, 1.12 for largest part, 1.82 for distance, 1.20 for vertex count and 2.20 for busiest share. The screen required under 1.05. Minimum effective counts for L, distance and busiest share were about 5, 5 and 4 per chain. The target was 100. A constant series is flagged as zero. Even the pooled mean L fell from 6.86 to 6.59 between the third and fourth quarters. No probabilities or phase claims can be inferred from the observed residence times.

## What creates the shortcuts

This is an exploratory check on the saved histories. No vertices were removed from the simulation and no histories were reweighted.

At a vertex v, consider all incident four-simplices, connected across shared tetrahedra containing v. Within this star, assign a local integer height hᵥ to each simplex by counting signed crossings of spatial tetrahedra. The offset is arbitrary. The local cone and pairing conditions give a closed crossing count, and the star paths yielded a consistent height in every checked geometry. Define the span s(v) = max hᵥ − min hᵥ. Call a vertex with span at least two a multi-wall vertex.

**Bound.** On a primal closed walk choose an incident four-simplex for every traversed edge. At each occurrence of v, walk inside its star from the incoming edge's chosen simplex to the outgoing one's. This local contribution is a height difference, at most s(v) in absolute value. The dual detour represents the same turn since the changes of path are inside stars. For unit winding, the total signed change has absolute value ten. Consequently

    10 ≤ ∑ over vertex visits s(v)
    10 − length ≤ ∑ over vertex visits max(0, s(v) − 1).

Thus any loop shorter than ten must visit a multi-wall vertex. That necessity follows from the definition. The nontrivial checks are how many such vertices exist, whether routes remain connected without them, and whether a ten-edge route still exists.

**Measurements.** Multi-wall vertices accounted for 6.03% of vertices on average in the 600 late snapshots, about six per web. The remaining graph was connected in all 600. The shortest unit loop avoiding those vertices had exactly ten edges in all 1,200 stored snapshots, including the first half. In 112 of the 600 late snapshots, at least one busiest vertex was multi-wall.

| Route search in the second half | Searches | Shorter than ten | Exactly ten |
|---|---:|---:|---:|
| All paths | 600 | 600 | 0 |
| Avoid the same number of random vertices | 3,000 | 3,000 | 0 |
| Avoid the same number of busiest vertices | 600 | 600 | 0 |
| Avoid multi-wall vertices | 600 | 0 | 600 |

The random check used five choices per snapshot with seed 642592. Busiest ties were shuffled. Counts are correlated. The ten-edge lower bound itself would be circular as evidence for a preferred duration. The surviving ten-edge routes and the small size of the shortcut set are empirical results.

## Interpretation and next decision

The shortest loop is highly sensitive to lower-dimensional contact. Fixing it at ten restricted exploration materially. Freeing it did not establish which geometries dominate. A graph walk may switch sheets at a shared point. Propagation prescribed by incidence across whole tetrahedra can behave differently. The clean next diagnostic is to measure a winding response on the dual graph using these same histories, and compare it with the primal shortcuts. This tests whether a probe using only shared facets is similarly sensitive. The allowed physical transport rule remains an assumption. Imposing a new ban on these vertices to recover ten would prejudge that question.

Do not increase volume on this evidence. No de Sitter profile, continuum dimension or fluctuation law was obtained. No older simulation or paper was changed.

## Follow-up on propagation through shared faces

I followed up on the saved histories using the comparison set out in PROBE.md. The second network has one node per four-simplex and an edge only across a shared tetrahedral wall. For each graph, minimize the mean square of w + ∇φ over vertex potentials φ, with w a unit winding cochain. Report the square root. The dual w is signed spatial crossing divided by ten. This measures how a unit twist spreads over graph links, with equal conductance and no mass term. A ring of n nodes gives 1/n. Tests on three rings and changes of gauge and orientation passed. The two graphs have different units.

Within each chain, compare samples with L ≤ 7 to those with L ≥ 8, every 100 sweeps. Positive percentages mean a larger response in the shorter-loop group.

| Start | Samples ≤ 7 / ≥ 8 | Edge graph | Shared-face graph | Rank correlation of face response with L |
|---|---:|---:|---:|---:|
| Thin | 39 / 21 | +5.13% | +2.30% | −0.218 |
| Spread | 43 / 17 | +2.56% | +0.19% | +0.008 |
| Contact A | 54 / 6 | −0.90% | −1.50% | +0.121 |
| Contact B | 58 / 2 | +3.88% | +1.39% | −0.074 |

For thin and spread starts respectively, the late mean face response was 2.8% and 13.3% above the initial layered geometry. The late edge response was 6.0% and 14.0% higher. Within-run differences by L are small beside some of those drifts. The two contact comparisons have few long-loop observations. These are descriptive static probes, with no causal propagation or precision claim. The shortest edge loop is a poor stand-in for bulk response here. Resolving the disagreement in bulk geometry between starts now has higher priority than tightening a bound on L.

## Audit and reproduction

Constrained mode reproduced 100 sweeps of the old witness trajectory byte for byte in CSV, packed geometry, event log and geometry counters. Both starting lengths were independently recovered. D stayed at ten on 1,200 saved frames. Independent signed-wall reconstruction matched all 12,274 per-vertex lengths checked over 124 frames. All endpoints passed independent winding, incidence, cone and sign tests. The second neck counter agreed. Accepted bridge odds were recomputed and the action checked at each ten-sweep reading. The intermediate scripts caught output column collisions during analysis and a read before the last chain finished. All reported analyses were completed against the final files.

The archive contains the source, required prior inputs, logs, packed frames, controls and plot. In a fresh sibling working folder copy the new Python scripts and length.h, retaining the archived relative dependency layout. Use Windows Python with NumPy, SciPy, Matplotlib and Clarabel and the existing Zig C toolchain. Outputs are exclusive.

    python -B loop.py path/to/zig.exe test
    python -B loop.py main
    python -B review.py check
    python -B review.py
    python -B junctions.py
    python -B controls.py
    python -B probe.py
    python -B figure.py

The summary and scores are in summary.csv and scores.csv. See frames.csv, junctions.csv, controls.csv and audit.csv for the data. The .lengths rows list sweep, vertex count, then the lengths in increasing ID order.
