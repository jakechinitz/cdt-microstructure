# Bottlenecks survive spatial coarse-graining

29 December 2026 · [Analysis plan](PLAN.md) · [Direct check](FOLLOWUP.md) · [Adjacent-layer check](SLAB_PLAN.md)

**The separated volume stays large.** Across 300 saved spatial slices, a connection of four triangular faces separated at least one third of the volume from at least another third in 255 cases. Grouping tetrahedra into connected regions preserves the distinction between sides and exposes slow diffusion. In an additional test, neighboring layers gave extra undirected routes around the spatial constriction. A conclusion about causal propagation or a continuum limit needs further evidence.

![Spatial splits and coarse diffusion](comparison.png)

## Size comparison

For each slice, find the four-face connection that makes the most even split. A 42% entry means that the two sides contain 42% and 58% on average. Every row uses ten checkpoints per run and the three most populated slices in each checkpoint. Each column averages equally across the selected slices.

| r = 5 histories | Slices | Mean tetrahedra per slice | Smaller share | At least 1/3 each | Scaled relaxation rate | Coarse correlation |
|---|---:|---:|---:|---:|---:|---:|
| Fresh 16k | 60 | 821 | 42.2% | 52 | .0799 | .867 |
| 32k descendants | 60 | 1,503 | 42.1% | 53 | .0595 | .901 |
| Fresh 64k | 60 | 1,165 | 40.5% | 50 | .0732 | .871 |
| Inherited 64k | 120 | 2,396 | 41.8% | 100 | .0438 | .929 |

All 300 had a four-face connection separating at least 10%, 295 at least 20%, and 266 at least 30%. The first and second halves gave 44.3% and 40.1% for 16k, 42.1% and 42.1% for 32k, 40.2% and 40.7% for fresh 64k, and 41.0% and 42.7% for inherited 64k. The inherited groups differ across starting families. C15 and C15B averaged 37.9% and 39.6%, C40 and C40B 43.4% and 46.4%.

The primary comparison kept the lineages separate. The smaller share changed from 41.5% to 42.9% in the first lineage and 42.8% to 41.3% in the second. The scaled rate fell from .0828 to .0519 and from .0771 to .0671. The relative area of a balanced spectral cut fell from .0573 to .0342 and .0572 to .0475. Thus neither lineage shows all three improvements in the plan. Both show relatively slower mixing and less area connecting large regions.

A larger spacetime label does not guarantee a larger slice. The 64k fresh histories were still spread over many layers. The inherited 64k sample provides the largest actual slices, with different starts, period and volume control. It is a separate check. The data span 597–3,037 tetrahedra per slice. Repeated slices and checkpoints are correlated, and the 32k histories descend from the 16k pair. Frequencies are descriptive. These are no equilibrium estimates or predictions of infinite-size exponents.

## Exact spatial result

Four spatial vertices whose four triangles exist but whose tetrahedron is absent define a candidate neck. Remove just the four dual face adjacencies and count both sides. Every candidate in this sample separates. A second algorithm used vertex links and parity down a spanning tree. All 300 counts and maximal smaller-side sizes matched. A separate connected-components calculation verified the selected split and its four crossing faces. No fitted metric, choice of sphere radius or gravity estimate enters this result.

There is a useful conditional bound. For one equal-rate crossing attempt per unit of diffusion time on the four-neighbor graph, set \(L=I-A/4\). Let the sides have fractions \(f,1-f\) of \(n\) tetrahedra. For their centered indicator \(u\),
\[
 u^TLu=4/4=1,\qquad u^Tu=n f(1-f).
\]
The first nonconstant eigenvalue obeys
\[
 n^{2/3}\lambda_1 \le \frac{n^{-1/3}}{f(1-f)}.
\]
Ordinary three-dimensional rescaling multiplies distances by \(n^{1/3}\) and diffusion times by \(n^{2/3}\). If cuts of fixed face count continue to separate a fixed fraction as size tends to infinity, the scaled rate must tend to zero. This would obstruct ordinary three-dimensional global mixing by face diffusion. Persistence to arbitrarily large size is an unproven premise. Diffusion here probes spatial adjacency, not physical light, the sampler's sweeps or the gravitational force.

## What a coarser observer sees

Grow connected blocks from uniformly sampled seed tetrahedra in simultaneous breadth-first order. Preserve volume and count every crossing face with its multiplicity. Average three partitions at each target mean size of 4, 16 and 64, with at least 12 blocks. No neck or mode guides block formation.

* **Distinguishing sides.** In a second set of three partitions at each resolution, assign each block the majority side of the previously identified neck. At target 64 the average fraction of volume misassigned was 4.25%, 3.00%, 3.66%, 1.58% in the four groups respectively. Guessing the larger side throughout misses 40–42%. This measures distinguishability given side labels.
* **Resolving the slow mode.** Block averages retain 93.1%, 96.2%, 95.0% and 98.2% of its variance at target 64. With unit fine eigenvector \(v\) and orthogonal block projection \(P\), the normalized projected mode has squared overlap \(\|Pv\|^2\) with \(v\). Its autocorrelation at time \(t\) is at least \(\|Pv\|^2 e^{-t\lambda_1}\) by spectral expansion. High retention by itself also occurs for smooth slow modes.
* **Discovering slow exchange without labels.** Independently find the slowest nonconstant mode of the weighted blocks at target 64. Assign those values to their constituent tetrahedra, center and normalize to obtain \(y\). Evaluate \(y^T\exp[-n^{2/3}L]y\) on the original graph by a numerical matrix exponential. This gives the last column above. The observable sees only the block. The evolution keeps the original connections. Instant mixing inside each block would inflate the first decay rate by roughly 13 times on average.

For a geometric cross-check, sweep through whole blocks ordered by the slow mode and minimize the number of interface faces with each side between one third and two thirds by volume. Divide the counted area by that of the round cap enclosing the same fraction at identical volume. This is a search over candidate cuts and an upper bound on the minimum. It allows the cut location to shift from the earlier fixed-half comparison. Under the [spherical isoperimetric inequality](https://link.springer.com/article/10.1007/s13373-015-0074-x), the round reference is the least area in that comparison sphere. No roundness of the simulation is assumed.

| Group | Original | Blocks of 4 | Blocks of 16 | Blocks of 64 |
|---|---:|---:|---:|---:|
| 16k | .057 | .089 | .150 | .302 |
| 32k | .041 | .060 | .094 | .201 |
| Fresh 64k | .050 | .076 | .126 | .247 |
| Inherited 64k | .034 | .045 | .071 | .126 |

Forcing a cut around entire blocks inflates its area even on a known four-face connection. One out of 900 coarsest partitions lacked a feasible level cut. Its area is omitted. Keeping only regular connected surfaces, with no singular edges or vertex links and no block above a third, gives .261, .180, .224, .113 at target 64. The [blocking table](blocking.csv) includes coverage for each resolution.

## Controls

The unjoined 600-cell, its eight-way subdivision and five periodic triangulated grids had zero separating missing tetrahedra. Two copies joined by excising one tetrahedron from each showed the prescribed 50/50 split at both resolutions. Coarse correlations were .053 and .076 for the round references, .003–.004 for periodic grids and .798 and .931 for the joined references. The area ratio in the smaller joined control rose from about .04 to .27 solely through grouping. These are graph controls. The eight-way subdivision preserves connectivity of a refined sphere, with equal walker masses. Its tetrahedra do not all have the same continuum shape. The grids serve as controls for three-dimensional diffusion. No universal decay threshold has been inferred.

## Adjacent slabs, supplementary

For a peak slice in checkpoints 1, 5 and 10 of each branch, expose the two sides of the selected neck as terminals in the preceding and following spacetime slabs separately. Include all interior dual adjacencies of 4-simplices with capacity one per shared tetrahedron, one terminal connection per original spatial tetrahedron and no exit through the far boundary. Calculate maximum flow and check the residual minimum cut. A repeated copy of the same slice with a standard triangular-prism subdivision had exactly 12 routes in every control. The four triangular faces each sweep out three tetrahedra.

The 60 actual slabs admitted 12–87 edge-disjoint routes, median 38. **59 of 60 exceeded the control.** Medians by group were 25, 40.5, 35.5 and 44.5. After dividing by \(n^{2/3}\), medians were .267, .301, .296 and .236. These data do not establish a trend toward a smooth four-dimensional limit. A spatial neck need not persist unchanged through its neighboring time layer. The routes can share 4-simplices and reverse direction in time. They measure Euclidean connectivity only.

## Files and verification

[Full data](sample.csv) · [Exact cross-check](audit_sample.csv) · [Branch means](branches.csv) · [Halves](halves.csv) · [Checkpoint means](checkpoints.csv) · [Checkpoint ranges](checkpoint_ranges.csv) · [Reference graphs](reference.csv) · [Adjacent slabs](slabs.csv)

Use Python with bytecode disabled. Run study.py controls, study.py sample, verify.py controls, verify.py sample, report.py, slab_check.py and plot.py in that order in a fresh sibling directory with the same relative access to Area versus volume. The study uses its existing spatial reader. Outputs use new filenames or exclusive creation. The earlier analyze.py used the imported writer's directory and stopped on a pre-existing control file, which remained intact. Use study.py instead. The earlier slabs.py lacked an import. Use slab_check.py. The check used read-only saved checkpoints. No paper, prior score, sampler or geometry was changed.
