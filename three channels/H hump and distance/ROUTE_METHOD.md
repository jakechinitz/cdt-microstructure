# Paired distance measurement

31 December 2026. The [marks](LEAVE_PLAN.md) were frozen before measuring the unrestricted H paths. SHA-256 90973971986c45889e0b65634eee61211f4a828320218ca3649b58da350ad1ce.

## What counts as the same pair

One spatial tetrahedron at layer t is the base of a unique forward (4,1) simplex joining t to the next layer. The first distance counts steps between adjacent spatial tetrahedra through shared triangles in that layer. The second counts steps through shared tetrahedra between four-simplices, from the forward owner of the first endpoint to the forward owner of the second. Both endpoints refer to the same spatial tetrahedra. Every intermediate simplex is allowed. The two types of steps have different meanings, so their absolute hop counts need no common physical calibration for the contrast comparison.

Each frame uses the first 64 of the previous 512 uniform origins per active layer. All other tetrahedra in the same layer form the destinations. A histogram includes every such ordered pair. The far radius is the 90th percentile, with linear interpolation over unit-width bins centered on integer distances. The 10th percentile is a secondary check. Active layers have at least 35% of the maximum spatial count. A layer enters a contrast only if both neighbours are active as well.

## How to read the scores

Divide each radius by the cube root of its layer count. For each interior layer take 100 times the logarithm of that quantity relative to the geometric mean of its two immediate neighbours. Multiply by alternating signs, positive on the parity where the busiest vertices tend to be larger. Average over interior layers. The main comparison uses absolute magnitudes within each snapshot, so the choice of overall parity cannot change the verdict. The signed columns follow Claude's per-snapshot orientation. The fixed columns use the earlier 10k orientation, which is also used for the previous 512-origin comparison.

The primary set uses sweeps 400k, 460k, 520k and 580k per web. The repeat uses 410k, 470k, 530k and 590k. In each set, compute the mean magnitude for each metric across the four snapshots, then take the ratio. A set or individual snapshot with an in-layer magnitude under 6 stays below the test threshold. Ratios below a third count as washing out and above two thirds as persisting. All other eligible ratios are unclear.

An additional check developed during analysis takes the absolute value separately in every layer before averaging. This asks how much local variation remains without depending on an alternating pattern. It is exploratory. The registered comparison has no thresholds for it.

## Reproduction

Use the archived [graph reader](../H%20spectral%20dimension/measure.py) and the [owner reader](owners.py). The latter retains the (4,1) indices from the same simplex order that the graph reader uses. The input digests link both measurements to the archived snapshots. Layer populations and maximum vertex orders must agree with the earlier records.

[through.py](through.py) and [leave.c](leave.c) carry 64 source indicators in one machine word. At distance d each bit reaches a vertex only if that source has never reached it earlier. Frontiers are kept separate through the full breadth-first step. This computes exact graph distances for the chosen sources. At each depth only destinations in the selected layer enter the count. Checks include a separate one-source traversal for all spatial histograms, every active layer of a smaller 32k frame and the largest layer of each 400k H frame. The earlier spatial and spectral outputs are preserved.

For an existing scan, run `python -B paired_analysis.py` to print the paired decisions. The CSV writers use exclusive creation. In the paired tables part 2 contains all 64 origins. Parts 0 and 1 are disjoint halves. The two halves share the same geometry and targets. Within-history snapshots are correlated.

The full-graph distance is an undirected Euclidean diagnostic. A path can leave one time and return to it. It cannot be read as the signal travel time of a causal observer. Equal-time spatial distances remain a distinct observable. The test does not uniquely identify which features of the extra routes or changed adjacency cause the difference.
