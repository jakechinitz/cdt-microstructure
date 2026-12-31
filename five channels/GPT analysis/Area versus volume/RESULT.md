# Area, volume and the gravity comparison

29 December 2026 | [Plan](PLAN.md) · [Input details](INPUTS.md) · [Previous derivation](../Boundary%20and%20bulk%20blocking/RESULT.md) · [Figure](areas.png)

**No validated gravity prediction.** At the shortest distances both probes recover the input area approximately. As the distance increases they diverge. None of 720 sampled partitions met even the numerical agreement and scale-stability requirements. The observed gravity result was known in advance. It did not enter the code, the choice of surfaces, the distance grid, or any normalization. I did not fit a number to it.

![Crossing and volume estimates, with the round-space benchmark](areas.png)

## What would have made a prediction possible?

The prior derivation gives \(G_{\rm vol}/G_0=u_A/(u_S u_V^{2/3})\) as the required profile ratio in the nominal ruler if the physical coefficients agree and the relative time conversion holds. Use the conditional channel entropy \(u_S=1\) and nominal spatial volume units. If the two measurements had agreed on an area over a suitable range, that area divided by the original channel area would have supplied a candidate for this ratio. The nominal area and volume of the individual building blocks are fixed exactly. An operational physical metric at large scales requires additional evidence.

## Population and measurements

Read 60 saved r = 5 checkpoints from six branches. Use 110k through 200k in 10k increments for the two 16k and two 32k webs. For the two fresh 64k webs use 109800 through 189800 every 10k and 200000. Their walker IDs are 0 and 2 in files 0 and 1. These checkpoints come from the ordinary sampler. For each checkpoint select the three most populated spatial slices. Every spatial tetrahedron appeared twice before deduplication, every triangle had two neighbours and every slice was connected. These are repeated observations, with parentage across sizes. A larger spacetime need not have a larger peak slice. No thermodynamic extrapolation or independent-sample error bar follows from this design.

On each slice use one spectral bisection, sorting the tetrahedra by the lowest nonconstant dual Laplacian mode, and three 30% balls in dual graph distance. The bisection deliberately looks for relatively cheap ways to separate large volumes. It does not certify a minimum. A regular cut here has one connected surface, exactly two triangles per edge and one connected link per vertex. Of 180 bisections, 133 were regular. All 133 have Euler characteristic 2. Only 2 of 540 balls were regular. The figures focus on regular bisections. The complete tables keep all partitions.

In edge units \(V=n\sqrt2/12,\ A_0=N_{\rm faces}\sqrt3/4\). Each pair of probes uses the **same** set of faces.

* Volume near the cut. Measure the two-sided volume within intrinsic distance \(h\), divided by \(2hA_0\). Sample 60,000 uniform interior points per slice. A graph of Euclidean paths through barycentric mesh nodes gives upper estimates of distances, hence a lower estimate of included volume in expectation. Include exact perpendicular distance to incident cut facets. The graph allows paths through shared vertices.
* Straight paths. For the same starting points unfold unit-speed isotropic directions through neighbouring tetrahedra. With \(L=2h\), the estimate is \(2V\,P(\text{opposite end sides})/(L A_0)\). Under uniform position and direction, the mean absolute normal component is \(1/2\). Straight unfolding preserves this measure, so the expected number of all crossings is \(L A_0/(2V)\). Ending across the cut requires an odd number of crossings. The normalized endpoint estimate is at most 1 in expectation. It measures loss from repeated crossings and cannot by itself measure an upward shift. This is a geometric probe, with no claim about the physical propagation of matter.

## Results

Regular 32k bisections, pooled descriptive medians over 41 cuts. Distance h is in units of one edge. Short paths use twice that distance.

| h | Volume near cut / reference | Straight paths / reference |
|---:|---:|---:|
| 0.02 | 0.955 | 0.997 |
| 0.25 | 2.155 | 0.752 |
| 0.50 | 3.759 | 0.627 |
| 1.00 | 6.050 | 0.488 |

The following are checkpoint-weighted means over **all** spectral bisections. Ranges are checkpoint extremes at h = 1. They describe variation within the saved histories.

| Size and branch | Regular cuts | Volume at 0.5 | Paths at 0.5 | Volume at 1 (range) | Paths at 1 (range) |
|---|---:|---:|---:|---:|---:|
| 16k 1 | 25/30 | 3.07 | .61 | 4.86 (3.16–8.47) | .49 (.41–.60) |
| 16k 2 | 24/30 | 2.65 | .62 | 3.96 (2.52–5.09) | .49 (.41–.59) |
| 32k 1 | 21/30 | 3.69 | .64 | 6.39 (3.93–8.99) | .51 (.44–.56) |
| 32k 2 | 20/30 | 3.44 | .63 | 5.62 (4.09–7.90) | .49 (.44–.56) |
| 64k 1 | 19/30 | 3.28 | .64 | 5.15 (3.76–6.35) | .52 (.47–.56) |
| 64k 2 | 24/30 | 3.12 | .61 | 4.93 (3.84–7.19) | .48 (.41–.54) |

In 32k branch 1 the volume estimate at h = 1 went from 5.75 to 7.02 between halves. In branch 2 it went from 6.45 to 4.78. The path estimates stayed between .47 and .53 for these four half-window means. The 30% balls gave much lower volume estimates and still failed agreement. No unique value can be recovered by picking a surface.

## Two additional checks prompted by the data

**Direct bound from incidence.** Every point of a unit tetrahedron lies within one edge length of every vertex of that tetrahedron. Hence all tetrahedra touching any cut vertex contribute to the volume at h = 1. On the 41 regular 32k bisections their mean volume share is 51.15%. The mean share touching a cut face is only 2.07%. The exact lower bound on the normalized tube estimate is at least 2.925 across these cuts. The ray expectation is at most 1. This discrepancy is independent of numerical path resolution. A large number of nearby tetrahedra can be reached via corners, while a random straight ray has probability zero of hitting the corner exactly.

**Round-space benchmark.** On a round three-sphere the minimum area enclosing fraction \(f\) is the boundary of a geodesic ball, by the [spherical isoperimetric inequality](https://link.springer.com/article/10.1007/s13373-015-0074-x). With \(R=(V/(2\pi^2))^{1/3}\), solve \((\theta-\sin\theta\cos\theta)/\pi=f\) and use \(4\pi R^2\sin^2\theta\). I used the actual fraction including odd slice sizes. The counted areas of the 41 regular 32k bisections range from 6.4% to 28.7% of this reference, with median 16.2%. This establishes very narrow spatial separations under the input metric. It is a comparison of individual slices to a round metric, not a requirement that each quantum geometry be round. It supplies no gravity correction. A coarse description may erase some of these separations.

## Controls and limitations

At h = 0.5 and 1 the flat periodic planar control gives 0.937 and 0.963 by volume, 0.997 and 0.997 by rays. The staircase gives 0.906 and 0.871 by volume, 0.785 and 0.723 by rays, illustrating sensitivity to roughness. The regular 600-cell gives 0.771 and 0.607 by volume, 0.661 and 0.634 by rays. Even this small near-round reference lacks a stable range. Total crossings for that control reproduce the flux identity within 0.5% at h from 0.25 to 1. On the six branch means for spectral bisections, the error at h = 1 is below 0.5%.

Moving from order 3 to order 5 in 48 cut checks changed the tube estimate by a mean absolute 2.1% at h = 0.5 and 5.2% at h = 1, with a maximum 10.5% at h = 1. One check therefore exceeds the 10% tolerance. No numerical refinement can undo the direct bound at h = 1. The probes cover microscopic distances, and the cuts can be highly curved there. These data provide no calibrated long-distance physical area, proof of a failure of the theory, or revision of the existing gravity score.

## Files

Use [checked.py](checked.py) with arguments controls and webs, [ordered.py](ordered.py), [tables.py](tables.py), [round_check.py](round_check.py) and [figure.py](figure.py) in that order in a new output directory. Table writers protect existing files. The earlier probes.py and controls.csv kept interval crossing counts instead of cumulative counts. The correction was made before processing simulation data. The initial independent reconstruction in incidence.py changed breadth-first tie order for the balls. Ordered.py preserves the original omitted-vertex order. All 720 cut sizes matched and the independent check verified the interface vertices by intersecting the two sides.

[Controls](controls_checked.csv) · [All results](summary.csv) · [Regular only](regular.csv) · [Checkpoints](by_checkpoint.csv) · [Halves](by_half.csv) · [Ranges](ranges.csv) · [Direct counts](ordered.csv) · [Round comparison](round.csv)
