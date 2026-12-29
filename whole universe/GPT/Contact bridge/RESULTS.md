# Contacts can form and resolve, but their frequency is unresolved

26 December 2026 • Native equal-length histories • Target 1,024 four-simplices

**Decision.** Keep the bridge proposal. Hold the larger run. Both directions occurred under the full angular weight at the original ten-edge condition. The matched starts did not switch back and forth enough to infer an equilibrium fraction. The short test of fragmentation passed. There is no measurement of de Sitter expansion or its fluctuations in these runs.

![Contact histories and a shortest-loop control](contact.png)

## Two separate measures of time

L is the minimum number of undirected edges in a walk winding once around the periodic direction. D is the absolute net number of oriented spatial tetrahedra crossed on a dual turn. In a layered history D counts levels per turn. Contacts allow a shortcut. The old contact start was built with eleven levels and had (D,L) = (11,10). The ordinary starts had (10,10). Comparing their memory as if both had the same conserved data was a mistake.

On the closed oriented product considered here, put ±1 on dual edges crossing an all-spatial tetrahedron according to its orientation, and zero elsewhere. At triangles with a time edge there is no crossing. The two spatial walls at a spatial triangle separate the two oriented arcs of the cone, so signed crossings around its small dual loop cancel. This defines a closed integral cochain. Its periods on the product with one circle are multiples of D. Compute D by integrating on a dual spanning tree and taking the gcd of the residuals on all edges. A change supported within a ball, leaving the exterior intact, preserves this period since a representative loop can avoid the ball. This argument presumes orientation and the stated manifold and cone conditions. Independently, degree.py checked constant D on all 3,000 archived frames across ten runs. D was 11 for the two older contact starts and 10 for all others.

For layered geometry the signed edge clock integrates to the same period up to sign. One can move the dual path onto the primal edges within each slab, counting one clock step per net slab traversed. An edge contributes at most one tick, so L ≥ D. At L = 10 the D = 11 history cannot become layered. This explains why the older comparison could never give a return. D = L does allow contacts, as the matched witnesses and the spread trajectory show.

## What changed

The previous paired-face experiment extended the shared spatial triangle rule to every spatial tetrahedron in the history, excluding K11. This is still an assumption. Spatial sheets may touch at lower-dimensional faces. A contact here means at least one K12, K13 or K22 simplex in this catalogue. No time slicing or density penalty was supplied. The local moves sample geometries in imaginary time. Sweep number is computational time.

Each proposal uses two slots out of 48 for the new kernel, keeping the previous block share at 6/48. Choose a uniform simplex corner x, a time direction and pinch or resolution with equal probabilities. A pinch contracts the unique outgoing edge in that direction when the signs, common link, spherical interface and reverse partition agree. A resolution splits the signed star, moves its neutral band to one side and restores the timelike spokes and edge. Both check the local causal tests, paired incidence and winding bound. See bridge.h for exact eligibility. This is a sufficient local construction. Completeness of the moves on the admissible space remains open.

With n vertices and M simplices, the sampled log weight apart from counting is

    log W = a n ln 4 − 0.8 M − 0.02 (M − 1024)²

a = 1 for the equal-length angular run and 0 for the counting control. The last terms control volume. The original symmetry convention is retained. For paired directed choices the reverse-to-forward proposal factor is [s'(x)/M'] / [s(x)/M], where s counts incident simplices. Both directions choose the retained vertex by the same rule. Storage IDs carry no extra weight.

The forced witness and its inverse at target 200 gave raw ratios 9.5020473824 and 0.1052404771. Their signed meshes matched the independent witnesses and the original on return. An untwisted shortcut was rejected. With the bridge off, the 60-sweep paired regression matched geometry, CSV and binary records byte for byte. An early development error omitted restored spokes on resolution. The fix preceded the reported runs. The extra 1,000-sweep stress runs accepted no bridge moves and contribute no positive round-trip evidence. All production bridge logs were checked against the ratio formula. Endpoint cone, sign, wall pairing, incidence, and shortest-loop tests passed, and a separate neck counter agreed. These checks do not establish ergodicity.

## Main results

Each row has 6,000 sweeps of 1,024 proposals. Entry and exit count changes between layered and contact, excluding changes inside a class. Residence includes the initial transient. Largest means the largest dual component left after cutting all spatial missing-four-simplex boundaries. Late means the final 150 of 300 saved geometries.

| Start | Angular | D | Entries / exits | In contact | Late largest | Final largest |
|---|---|---:|---:|---:|---:|---:|
| Thin | on | 10 | 0 / 0 | 0% | 99.5% | 100% |
| Spread | on | 10 | 1 / 1 | 21.83% | 97.3% | 100% |
| Thin | off | 10 | 0 / 0 | 0% | 97.7% | 89.3% |
| Spread | off | 10 | 0 / 0 | 0% | 100% | 100% |
| Old contact | on | 11 | 0 / 0 | 100% | 97.3% | 85.5% |
| Old contact | off | 11 | 0 / 0 | 100% | 99.1% | 100% |
| Layered A | on | 10 | 0 / 0 | 0% | 93.3% | 68.8% |
| Contact A | on | 10 | 0 / 1 | 0.02% | 85.8% | 100% |
| Layered B | on | 10 | 0 / 0 | 0% | 99.2% | 96.7% |
| Contact B | on | 10 | 0 / 1 | 63.10% | 98.2% | 96.7% |

The spread run entered at sweep 100.087 and returned at 1409.843. The two matched contact starts resolved at sweeps 1.257 and 3785.819. The first resolution occurred during initial growth to the target. Neither matched layered start crossed. All passed the 50% largest-component threshold on late mean and endpoint. A dominant component alone cannot establish smoothness or spatial dimension.

## Is the loop constraint selecting the answer?

Two exact replays from the layered witnesses for 1,500 sweeps reproduced the original prefixes. Among 408 pinch proposals passing the odds test, 176 reached the loop test and were vetoed solely by a shortcut. The others failed earlier checks. None were accepted. The diagnostic then allowed L ∈ {9,10} with D still 10, keeping the action, moves, seeds and starting geometry unchanged. An initial diagnostic stopped because the cached witness check still required exactly ten. window.py corrects the cache check and reruns both arms from the start. Only the w-prefixed results enter this comparison.

| Window | Seed | Entries / exits | In contact | L at end |
|---|---:|---:|---:|---:|
| 10 | 460122 | 0 / 0 | 0% | 10 |
| 10 | 460123 | 0 / 0 | 0% | 10 |
| 9 or 10 | 460122 | 7 / 6 | 97.65% | 9 |
| 9 or 10 | 460123 | 2 / 1 | 99.32% | 9 |

For an independent check, recover.py integrated the dual crossings on each vertex star. A primal edge from x to y uses the path from x's reference simplex to a common simplex and back to y's reference. The value is independent of the common simplex. Tree gauge fixing and division by D gives a primitive integer winding. A lifted breadth-first search then finds L without reading the sampler's winding file. All 150 strict frames had L = 10. In the relaxed arms 149 of 150 had L = 9 and contact. The other had L = 10 and layers. All 67 frames from sweep 100 through 1420 of the original spread excursion had L = 10. Snapshot counts are correlated and miss short intervals.

**Implication for the next simulation.** The shortest edge loop is sensitive to the geometry being measured. Widening it changes the ensemble substantially. Keep D and L separate. A useful next calculation is the joint distribution at fixed D, using overlapping shortest-loop windows with measured overlap and independent starts. Recover the old L = 10 conditional result as a check. Require agreement and repeated returns before raising volume. Neither choice of duration has been established by the ontology. Do not select it by the shape it produces.

## Reproduction

See PLAN.md, MATCHED.md and DIAGNOSTIC.md for the sequential decisions. report.csv, intervals.csv, points.csv, window_results.csv and intrinsic.csv hold the measurements. In a fresh sibling directory under the same parent, copy the scripts and source headers, keeping the archive's sibling dependencies in place. Use Python with NumPy, SciPy, Clarabel and Matplotlib and the Zig C toolchain on Windows. Output files are exclusive. Use a new working directory for a repeat.

    python -B build.py path/to/zig.exe
    python -B launch.py test audit screen
    python -B matched.py
    python -B measure_bridge.py
    python -B measure_bridge.py degree
    python -B window.py path/to/zig.exe
    python -B check_window.py
    python -B recover.py
    python -B figure.py

No paper or earlier run was edited.
