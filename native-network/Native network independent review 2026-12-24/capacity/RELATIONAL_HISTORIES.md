# Which ways of making a connection count?

24 December 2026 · Independent native-web calculation

**A duplicate description contributes once. Distinct relational histories can interfere, even when the final web is identical. A physical record controls that interference.** The bare ten-cell donor has three equivalent turn descriptions with the exterior fixed. Counting all three as independent channels in the previous marked model overstated the coupling to that donor. Restoring the symmetry gives a positive completed-size shift on the core. The stronger claim of robust growth fails when another layer of joins is admitted.

[Open the interactive comparison](history_view.html) · [Plan](history_plan.md) · [Symmetry audit](history_check.txt) · [Scores](history_scores.csv) · [Layer comparison](history_layers.csv) · [Long-time averages](history_long.csv) · [Record tests](history_records.csv)

## 1. What follows from the ontology

Line references use the full paper, Entropic Scalar EFT.tex, as read on 24 December.

* The relational statement at line 484 makes capacities, defects and neighbourhoods physical. A name assigned by an enumerator is absent from that physical data. Q.11b, lines 20248–20270, quotients histories by relabelling and sews intermediate boundaries with their symmetry factors. J.12, around 13818, excludes multiplicity caused by sampling moves. These rules do not erase the location of a defect, an actual spin weight, a persisting reference frame or a distinct external record. The warning about physical spin weights near line 7224 matters here.
* G.1, lines 6327–6351, requires summing unresolved class operators. Decide which histories exist before summing. A second spelling of one history supplies no second class operator. For physically different alternatives h ending at the same web, let a_h include the amplitude and let r_h be the normalized state of the rest of the record. For pure initial data the probability of this outcome is

$$
p=\left\|\sum_h a_h |r_h\rangle\right\|^2
=\sum_{h,k}a_h a_k^*\langle r_k|r_h\rangle .
$$

  Equal record states give the squared magnitude of the sum. Orthogonal records give the sum of squared magnitudes. Partial overlaps or opposite phases can change either conclusion. The general expression uses the trace in G.1. An experimenter's inability to inspect a surviving record cannot restore interference.
* Q.11a, lines 20026–20112, exhibits both collective matrix elements and normalized count shifts. It also distinguishes directly exporting a graph-dependent state from transforming to a common frame before renewal. The two tested matchings have zero overlap in direct export. This does not prove orthogonality of every history here. The coherent frame transport is specified separately. Claude's local fair competition note is right to raise the record question. Its fixed 20-cell, two-seed model and its record every tick differ from this calculation.

The equivalence test uses the whole before-and-after event. A relabelling must respect the cells that persist between boundaries, local port incidence, all G maps, and any physical marks or records. A defect fixed on a particular cell restricts the permitted symmetries. The present simulation has no matter marks, inherited donor orientation or external identity tags. The saved convention permits a common exchange of the mirror kinds and frame relabellings compatible with the links. Fixing a physical handedness could require a smaller group.

## 2. A concrete resolution of the three turns

For one old bond with map H, cut the donor bond with map G. The two cross maps in the insertion code are X and Y = H X⁻¹ G. Three even X take the required host port to the required donor port. Let X' be another. A relabelling of the donor at the B end by f_B = X' X⁻¹ and at the A end by f_A = G⁻¹ f_B G preserves the donor bond. It takes X to X' and Y to Y f_A⁻¹ = H X'⁻¹ G. No old port changes.

The remaining question is whether these two frame changes extend to the entire donor. I closed the saved donor from pk.txt and found 240 exact isomorphisms to the saved seed. For each cut the oriented endpoint stabilizer has six elements, with three even rotations acting transitively on the turns. The check covered 20 donor cuts, 12 old maps, four old ports and all three starting turns. A frame on one reference cell fixes the rest by transport across connected bonds. The code directly propagates and checks each frame. This conclusion is specific to the unmarked donor and the chosen event structure.

The earlier marked calculation used 120 upward channels from class 1. There are **40 host bonds** after removing these repeated descriptions. The host has 24 symmetries, splitting the 40 bonds into five orbits of sizes 2, 12, 12, 12 and 2. The counts 120, 40 and 5 answer different questions. There are five unlabelled joining histories from this particular start. Their amplitudes still depend on the boundary normalization.

The opposite issue occurs for swaps. For classes 4 and 9, two inequivalent swaps have the same endpoint classes. Their symmetry orders are 2 and 4. The two events cannot be exchanged by a relabelling preserving the before and after data. Over the core, 848 adjacent class pairs give **886** distinct one-event histories. Across the larger graph, 10,439 pairs give **10,605**. These are counts within the saved move library.

## 3. The conditional amplitude rule

Let C_X and C_Y be the symmetry orders of the boundary webs and C_h that of the event. The selected Q.11b measure gives an unnormalized contribution W_h/C_h and boundary normalization √(C_X C_Y). With this choice the contribution between orthonormal boundary states is

$$
\widetilde T^{(h)}_{YX}
=\frac{\sqrt{C_X C_Y}}{C_h} W_h
=\sqrt{a_h b_h}\,W_h,\qquad
a_h=C_X/C_h,\quad b_h=C_Y/C_h.
$$

Here a_h and b_h now denote incidence indices. The event symmetries inject into either boundary in the bare model. On the smaller side, a symmetry fixing the old web pointwise fixes the entire new donor by the cross maps. On the larger side the before-and-after identification fixes the retained cells. The finite group orbit formula counts the marked placements at either fixed representative. Summing over inequivalent h with their phases implements coherent sewing. Independent relabellings of two ends that erase which cells persisted would give a different model.

For example the two 4 to 9 swap terms have factors √(2·2) = 2 and √(1·1) = 1. For equal single-event weights w, aligned phases give 3w and opposite signs give w. Perfectly different records give 5|w|² in the corresponding unnormalized intensity. These factors are not standalone transition probabilities.

| Transition | C_X | C_Y | C_h | a_h | b_h |
|---|---:|---:|---:|---:|---:|
| 0 → 1 | 240 | 24 | 12 | 20 | 2 |
| 1 → 2 | 24 | 16 | 4 | 6 | 4 |
| 1 → 3 | 24 | 8 | 4 | 6 | 2 |
| 1 → 20 | 24 | 36 | 12 | 2 | 3 |
| 1 → 21, 22 or 23, each | 24 | 4 | 2 | 12 | 2 |
| 1 → 24 | 24 | 24 | 12 | 2 | 2 |

**Where the derivation ends.** Q.11b explicitly assigns its domain and symmetry factors to the chosen host. It does not derive a native Lorentzian Hamiltonian. We can carry over the boundary convention as a test. The ontology alone does not determine W_h, the kinetic normalization, phases, the clock or the record state. A normalized shift can cancel the incidence factors. Multiple operators satisfy the symmetry and record rules.

### Implementing the test

The primary run preserves the preceding four-way model. Give each inequivalent event one intermediate route. Multiply its two endpoint couplings by √a_h and √b_h. This reproduces the symmetry factor for traversing the route once, with conjugate couplings for the reverse direction. It is a proposed factorization. A direct completed-state comparison instead applies √(a_h b_h) on the complete edge. These operations generate different repeated dynamics.

On an internal branch of k links with j present the coupling is √((j+1)(k−j)), divided by √2 at j = 0. A swap has branches 2 and 2, a join 1 and 21. The route label is retained during a change and absent at completion. The open junction is shared between its two branches. Different routes may have the same partial bond pattern. Keeping them distinct assumes temporary information beyond the instantaneous matching. No lasting route record is exported in the reference run. No simultaneous independent changes, reward for expansion or fitted diagonal energy are included.

When two routes have identical internal operators, aligned phases and the same endpoint pair, their incidence vectors at both ends are proportional. A single normalized linear combination couples to both boundaries. The orthogonal combinations remain empty. Collapsing exactly this way reproduced the orbit-resolved core within 4.2 × 10⁻¹³ across probabilities and bond means. This coherent reduction explains why the earlier marked model changes chiefly through dividing both incidence counts of every size edge by three. The resulting endpoint couplings shrink by √3 relative to that old convention. This argument fails for different phases or route records.

## 4. Rerun from 20 cells and 40 bonds

The early window is 0 to 2π in x = gt. The late window is 2π to 4π. Completed mean N divides the time integral of completed cell count by integrated completed probability. Bonds count the entire state including unfinished changes. The larger library admits one extra layer and omits unlisted transitions among its new outer states.

| Model | Early N if complete | Late N if complete | Early bonds | Late bonds |
|---|---:|---:|---:|---:|
| Symmetry factors, 174 classes | 21.132 | 25.287 | 35.359 | 44.190 |
| Same, extra swaps only | 20.984 | 24.652 | 35.194 | 43.327 |
| Same, extra joins only | 19.905 | 20.298 | 34.222 | 36.369 |
| Same, both, 6,377 classes | 19.783 | 20.168 | 34.055 | 36.072 |
| Unit per event orbit, 174 | 20.952 | 25.639 | 34.920 | 43.148 |
| Unit per event orbit, 6,377 | 20.480 | 25.494 | 34.665 | 44.000 |
| Symmetry factors, one budget, 174 | 19.426 | 19.682 | 34.221 | 35.070 |
| Symmetry factors, direct complete hops, 174 | 24.744 | 25.066 | 49.487 | 50.131 |
| Old shape model, rerun | 21.102 | 26.145 | 35.099 | 44.072 |
| Old marked model, rerun | 19.675 | 19.870 | 35.145 | 36.128 |

In the larger symmetry-weighted run, the late raw weights were 10.157% original or returned, 0.016% other 20, 0.578% at 30, 0.222% at 40, 0.822% at 10 and 88.205% unfinished. Larger outcomes combined were slightly less frequent than smaller ones. A 40-cell outcome contributes twice the positive size change. This is why the mean can lie above 20 even here. At the old x = π/2 snapshot this run gave 10.714 cells conditional on completion. A single readout time is unreliable.

The extra-layer split was a follow-up diagnostic. Every original 30-cell class now has 60 additional host-bond incidences for joining. With short-side amplitude 1/√2, these add exactly 30 to the sum of squared outgoing matrix elements, even before a single 40-cell completion is observed. The changes can leave the 30-cell boundary, interfere and return. The experiment isolates a strong sensitivity to opening those routes. It does not establish the asymptotic sign of growth.

The finite-core infinite-time spectral means were 24.153 completed cells and 41.710 bonds for symmetry weighting, 24.081 and 43.598 for unit per history, and 19.596 and 35.132 for one budget. Only 11.68% of the reference mean weight lay on complete webs. No large-boundary infinite-time limit is claimed. Cell count and bond count are both distinct from physical volume.

The sign control puts a minus sign on one endpoint of events of even symmetry order when their endpoint pair admits multiple events. It gave 25.285 late completed cells in the core. This limited test does not establish phase independence. The budget control holds total squared upward strength per route fixed at the initial value after the junction, before endpoint incidence factors. The direct control has no unfinished sector.

## 5. What a history record changed

An additional experiment exported an orthogonal record of the completed web class at each chosen readout. Every unfinished state shared one common unfinished outcome. The reference retained coherence throughout. This is a strong record model, not a derivation of what H.8 exports. It distinguishes complete shapes but never gives physical significance to donor naming.

At the identical final time 4π in the core, the coherent mean among completions was 21.794. Recording every π/4 gave 20.457, every π/2 gave 22.516 and every π gave 21.418. An assumed export can change the prediction without changing any legal move.

For period δ let P project to all complete classes, U = exp(−iδH) and R_n = P Uⁿ P on that subspace. The first completed readout amplitude is F_n = R_n − Σ_{j=1}^{n−1} R_{n−j} F_j. It coherently propagates through the common unfinished outcome. After orthogonal class export the vector of complete outcome probabilities obeys p_n = Σ_{j=1}^n |F_j|² p_{n−j}, with entrywise squares and initial class 1. The residual probability is unfinished. This is a specific quantum instrument, with no postselection between observations.

## 6. Reliability and scope

The orbit audit checks exact frame propagation on all 174 original source webs, including the corrected turn test on the saved donor. It uses the saved classes for destinations, verifies reverse orbit data on available interior swaps and reverse cut counts for 30-cell children. It inherits the library's classification and legality for outer webs. It does not assert that the library is exhaustive.

The evolution uses a real parity rotation of the Hermitian generator and a Chebyshev recurrence. Direct complete hops use dense diagonalization. An initial attempt stopped at the direct comparison because that control lacks the required parity structure. The partial orbit_* outputs were retained separately. All tables here use the completed history_* series. Maximum norm error was below 4.4 × 10⁻¹⁴. Reversing the reference by independent exponential action gave error below 2.8 × 10⁻¹⁴. Coarse versus fine integrated raw quantities differed by less than 6.7 × 10⁻⁷. An independent spectral evaluation of coherent sampled cell means agreed within 2.2 × 10⁻¹². The old runs were reproduced within 8.4 × 10⁻¹⁰ cells. Long-time averages group degenerate frequencies before squaring.

**Decision.** Keep the donor quotient. The present signal fails the robustness criterion. The next useful calculation is to derive the norm for opening one old bond from the actual local vertex and identify its temporary record. In particular, test whether two histories with exactly the same first broken bond can occupy different orthogonal intermediate states before any physical difference has appeared. This decides how many independent amplitudes leave a completed web. It has a measurable consequence at the next layer.

## Reproduction

Python, NumPy and SciPy suffice for the dynamics using the bundled history_edges.csv. Run with assertions and fresh output names. The optional original-data audit requires the local project and its existing graph tables. The viewer is self-contained.

~~~text
python -B history_sim.py --prefix repeat
python -B history_records.py --prefix repeat
python -B history_layers.py --output repeat_layers.csv
~~~

[Orbit audit](history_orbits.py) · [Event table](history_edges.csv) · [Simulation](history_sim.py) · [Record and long-time calculation](history_records.py) · [Extra layer test](history_layers.py) · [Full traces](history_series.csv) · [Viewer source](history_view.py)
