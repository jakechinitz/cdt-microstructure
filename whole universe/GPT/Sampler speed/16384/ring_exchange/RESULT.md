# Rearranging a crowded vertex at fixed volume

27 December 2026. Diagnostic only. The source is the archived 8,192 target, ten-layer even start. The two live cutoff replays, the four larger jobs, the paper and all production programs are unchanged.

## Decision

The paired face rule allows large rearrangements of a giant vertex. The particular way tested here to pay for a large patch with many independent moves elsewhere has tiny reverse proposal odds. Keep it out of production. No equilibrium statement about stuttering, smoothing or de Sitter follows from these individual configurations.

## Small diagonal exchange

Let the entire link of edge xz be a cycle R of m edges suspended from b and c. Require bc absent in the whole web. The star is the join of a triangulated quadrilateral disk with a circle, a four-ball. Flip the disk diagonal from xz to bc. Both sides have the same boundary, 2m pieces and the same vertices. No new internal face can collide with the rest because it would contain the absent edge. x and z lose m incidences each, b and c gain m. Transport the winding along b–x–c. Run the native causal and label tests.

Choose one of N4 pieces, one of its ten edges, one of the other three vertices as a pole and one of three signed labels, all uniformly. Within a suspension the chosen pole fixes the opposite pole by its unique non-neighbour in the link. This resolves the multiple axes of an octahedral link as well. For each specified exchange there are 2m choices of piece with one right pole. The probability for a specified new label is m/(45 N4), equal in both directions. Invalid choices stay put. At the current equal lengths and unchanged N0 and N4 the weight ratio is one.

| Sweep | Peak | Legal labelled moves | Lower tag | Raise tag | Best peak drop | Mean tagged change per 1,000 trials at that state |
|---:|---:|---:|---:|---:|---:|---:|
|800|334|157|0|2|0|+0.068|
|24,000|675|189|3|2|4|−0.043|
|48,000|946|168|3|6|4|+0.098|
|64,800|1,124|173|3|1|4|−0.043|
|80,800|1,155|171|3|8|4|+0.141|
|88,800|1,207|176|4|2|4|−0.087|
|100,000|1,399|187|5|8|6|+0.111|

The tag is the vertex with greatest initial incidence. The last column is an exact one-step expectation multiplied by 1,000. It does not extrapolate a chain. Both builds agreed row by row. Each accepted exchange was reversed, checking local counts, signs and weight. Every exchange changing the tag and a subsample of others also had a global period and count check at the destination and an unordered signed, winding-aware fingerprint check after reversal. Each frame had a final global check. This clears the first hurdle in PLAN.md. The direction of change varies by frame.

## Large exchange

The second screen is exploratory. A three- to six-edge spatial cycle capped by two single neighbours failed to give a useful split on the main frame. The first 15 larger cuts through the link were spheres but failed the native tests. For instance, the first 84-triangle separator had 12 neutral vertices but only eight neutral edges. Four neutral vertices had no neutral neighbour. A new spatial triangle containing one of those vertices and the two split tips would have no spatial tetrahedra on it. The paired rule requires two.

The fix is to choose the spatial boundary first. On these two tagged stars the spatial triangles in the link form a surface. Partition its triangles with one simple boundary cycle. Lock interior points and edges to their region. Complete the sphere using a minimum cut of the tetrahedron adjacency graph on this link. Require the common spatial cycle with one past and one future triangle along each cycle edge. Reject pinches, disconnected surfaces and unwanted intersections. Check every vertex link of the separator is a circle and its Euler characteristic is two. A simplicial two-sphere in the three-sphere link separates it into two balls. Replacing the cone on the original link by two cones on their respective balls joined by the split edge times the separator preserves the four-ball boundary. The split edge is spatial. All inherited signed edges and winding increments are copied from the original centre.

If the small side has k tetrahedra and the sphere f triangles, x loses k−f incidences. The new vertex has k+f. To preserve the vertex and piece totals, undo a spatial subdivision elsewhere (eight to two, freeing its vertex) and undo h=(f−6)/2 temporal moves of four to two pieces each away from x. Reuse the freed vertex. Treat all intermediate steps as internal construction of a single proposal. The intermediate states have no separate Boltzmann factors. Labelled endpoints have the same N0, N4, equal-length action and volume penalty. Data on failed rows of the preliminary large tables reflect unfinished compensation and must be discarded.

Eight chosen examples passed using the first storage order. The biggest tagged changes were 1,207 to 1,034 (actual web maximum 1,120) and 1,399 to 1,177 (also the web maximum). To make the proposal reproducible after reversal I then sorted every simplex by vertex IDs and sorted the entire input list. This changes the candidates. The sorted construction has three and four certificates respectively. Each passed both builds, whole-web incidence, cone, period-ten, count and weight checks and an inverse back to the original fingerprint. Both engines share the underlying physical rules. They are implementation checks. The sorted catalogue is deterministic on labelled input and is deliberately incomplete.

## Sampling odds for the sorted construction

Use a fixed labelled vertex set at fixed N0. Pick the tagged candidate x uniformly among active vertices and a fair direction, so these factors cancel. The diagnostic evaluated these paths at the busiest x. It did not sample x or steer a chain. A production implementation would need to reject any missing reverse certificate, any impossible intermediate, and any change to the winding convention. Every random choice below is from the indicated structural pool, with failure a self-loop and no retry conditioning.

* Forward chooses one of M distinct catalogue cuts, one of D eligible nonadjacent subdivided donors and then one of d_i temporal four-to-two candidates at each step. Reject any touching x. Split x last.
* Reverse chooses one of Z spatial neighbours of x, collapses the split link after the inverse topology checks, reads f from that edge, and rebuilds the h temporal moves in reverse order, each chosen from u_i two-to-four options. Then restore the donor at one of P pure spatial bases. The saved examples have zero donor winding to the first sorted base point. Verify the original cut is in the reconstructed catalogue. Reverse steps use the exact inverse marked path. Alternative routes between the same states may be paired separately.

Thus the pathwise acceptance for a valid forward path is the lesser of one and

    (M D)/(Z P) × product_i (d_i / u_i).

This is the Hastings correction for this specific construction, with no fitted parameter. It is conditional on the selected path. The examples are witnesses chosen by the probe using the first workable donors and compensators. The factors use the uniform pools above. They do not estimate the average acceptance over all possible paths. No autonomous reverse sampler has been installed.

| Sweep | Peak before | Best peak after | Compensating temporal moves | Acceptance range on chosen paths |
|---:|---:|---:|---:|---:|
|88,800|1,207|1,120|35–40|1.24 × 10⁻³⁵ to 1.60 × 10⁻³¹|
|100,000|1,399|1,224|30–41|6.62 × 10⁻³⁷ to 5.22 × 10⁻²⁸|

At 88,800 the first path has M=3, D=27, Z=54 and P=1,539. The first temporal pair is 479 versus 2,863. The product over 35 such pairs has natural log −63.975. The full log ratio is −70.908. At 100,000 even the most favourable of the four tested paths is effectively unusable. The penalty belongs to this proposal. It does not show that the destination geometry is intrinsically improbable.

A more promising target, if needed after the cutoff replay, is to slide an existing shared boundary between two vertices while keeping its triangle count unchanged. This would avoid paying for dozens of separate reverse choices. No such large slide was assumed or demonstrated here.

## Files

From the 16384 directory use python -B ring_exchange/results.py to audit the saved counts, independent degree changes and exact rational products. The other scripts are finite geometry probes. ring.py and test.py handle the small exchange. split.py, cuts.py, make.py and large.py cover the preliminary large cuts. belt.py, compact.py and trial.py provide the spatially constrained witnesses. canonical.py and odds.py provide the sorted tables and path factors. The two odds logs under each checkpoint's odds directory contain all individual pool sizes. No Monte Carlo sweeps were taken.
