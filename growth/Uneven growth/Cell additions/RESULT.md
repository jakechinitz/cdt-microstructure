# Cell additions in expanding space

[Plot](cell_addition.png) · [All comparisons](comparison.csv) · [Plan](PLAN.md) · [Methods and reproduction](METHODS.md) · [Previous uneven runs](../UNEQUAL_RESULT.md)

**An added strip can keep its volume while the curvature disturbance it sends through the original cells dies away.** A local ball behind four exterior faces failed the test. Giving the cells a sudden change of motion also produced a disturbance that became sharper with grid refinement. The successful result depends on the geometry and motion supplied at insertion.

The two main ingredients were prescribed. I chose when to activate more cells and how to arrange them at the end of the addition. I then let the classical action determine the subsequent motion. The solver never steers the widths toward a target or averages away the resulting wave. The graph is fixed between insertions. The calculation cannot decide whether the new cells would be selected over the alternative histories, or how often the inverse would remove them.

## The most informative comparison

Take a spatially flat instant of a nonuniform expanding solution. The shear rate already varies from one layer to the next. Cut at a reflection plane where that variation has zero slope. Give the new layers the **same lengths and motion measured at the cut**, with no hand-shaped transition. All original layers retain their data. The inserted band wraps around the two short periodic directions. The new region has its own interior and two interfaces.

I ran a twin with no addition and tracked the same old regions at equal proper times. Its initial expansion pattern is identical. There is no disturbance added by hand in the original regions. A wave develops because the extension changes what each old region has beside it. It takes time to reach more distant cells.

![Tidal and volume comparison](cell_addition.png)

| Measured quantity | Result |
|---|---:|
| Actual four-port tetrahedra before and after | 301,056 → 344,064 |
| Increase at insertion | 43,008 tetrahedra, 14.29% volume |
| Peak sampled difference in curvature on old cells, RMS | 12.04% of de Sitter curvature |
| Same difference three expansion times later | 0.0111% |
| Extra proper volume at that time relative to the twin | 15.10% |
| Mean expansion rate of new layers | 1.000047 |
| Mean expansion rate of old layers | 1.000040 |
| Worst local rate deviation from the reference | 0.0154% |
| Worst local curvature error across the whole space | 0.0379% |

Here the positive vacuum gives a reference rate of one. The two main percentages compare the components of the curvature tensor in corresponding local frames in the two runs, with the twin's proper volume weights. The last row compares each cell region to de Sitter itself. The difference between runs matters because the original geometry was already evolving. The denominator in the curvature percentages is the de Sitter curvature scale.

The two solvers agreed. At the last time their old-region RMS differences were 0.000110619 and 0.000110618 in reference units. The direct spatial angle solver gave 0.000260790 RMS error relative to de Sitter across the entire geometry. Its maximum local energy residual over sampled times was below 0.000006. The worst resolved region still had 34 layers across a reference horizon along the varying direction. The [3,584-layer comparison](matched3584.csv) has both histories' diagnostic differences. The same test at [1,792 layers](matched1792.csv) gave a final angular RMS difference on the old cells of 0.000110614.

**What the cell count means.** All tetrahedra, orientations, four neighbors and the changed connections were constructed and checked. In the strip runs 96 tetrahedra per layer share geometric readings by translation symmetry. The 344,064 tetrahedra are not 344,064 independent dynamical variables. One solver evolves the metric equations. The other uses the spatial hinge action and an approximation to the kinetic term. I separately summed the individual tetrahedral angles on an 86,016-cell mesh. The largest absolute discrepancy from the reduced spatial sum was below $2\,10^{-13}$ per transverse box at the ten times and cases checked. [Direct check](direct_check.csv)

## Repeating growth

In a different experiment I began with spatially constant but anisotropic expansion. The new layers gradually differed in their transverse shear toward the middle of the band. I made a second addition on the far side during evolution, before the first disturbance had died away.

| Stage | Tetrahedra | Whole-space curvature RMS |
|---|---:|---:|
| Before first addition | 602,112 | 1.969 |
| Just after first | 688,128 | 2.674 |
| Before second | 688,128 | 0.618 |
| Just after second | 774,144 | 0.667 |
| Three expansion times after second | 774,144 | 0.0000735 |

The last mean rates were 0.999975 for new layers and 1.000005 for old ones. The second insertion increased the curvature error, so rearrangement did not put the result straight into de Sitter. This [larger test](bands7168.csv) used the metric solver, with independent angle checks on smaller single additions. The taper and the second insertion time were choices. The counts stay fixed after the last event. This is a test of repeated accommodation, with no spontaneous-growth or persistence probability measured.

## Where it failed

**One extra ball.** I replaced a single tetrahedron by fifteen with the original four exterior faces, retaining the narrow connection. All edges were free to evolve independently. Copying the parent geometry and its motion gave a large violation of vacuum balance. Halving the physical edge scale quadrupled the local error. Replacing one tetrahedron by the same combinatorial fifteen at unchanged total volume instead preserved the unperturbed solution.

Two choices of initial internal motion restored the discrete local energy condition at the moment of admission. Both lost it quickly. One hit the cell distortion cutoff at time 0.0145, the other at 0.0107. The cutoff is a factor of 100 drop in the smallest tetrahedral Gram eigenvalue. The tests do not establish a physical collapse. The fixed-clock discretization does not preserve the local constraints for these data, and no full momentum-matched birth was established. [Corrected runs](ball_checked.txt)

**An abrupt stop in shear.** In the strip test, giving all new cells zero transverse shear while their neighbors retained theirs left a sharp front. Doubling resolution from 1,792 to 3,584 to 7,168 increased the metric solver's peak final curvature error from 0.699% to 1.17% to 1.88%. The angular solver also accumulated constraint error. Similar mean rates are insufficient evidence for a smooth limit here.

**Copying a curved opening.** I waited 0.25 expansion units before copying the instantaneous boundary state into a strip. The average rates settled but energy residuals at the seam were about 0.052. At the highest tested resolution the two solvers gave final peak errors of 0.018% and 0.256%. This case is unresolved. The discrepancy matters because a varying spatial slope or its derivative enters the constraint even when lengths and rates agree. [Curved comparison](seam3584.csv)

## Interpretation

The successful strip assumes the large-scale change in connectivity. The action was tested on the resulting geometry. The intermediate fifteen-cell balls are a reversible wiring construction, not a simulated route by which a narrow ball opens itself into a strip. The 3D ball and strip tests use different spatial metric families and discretizations. They do not isolate the effect of connectivity alone.

At a smooth flat cut, matching the old motion is sufficient in the tested case. Neither a flat cut alone nor a quiet average at late time guarantees smoothness. The strongest remaining question is whether a **finite-duration addition across a curved region** can satisfy the local constraints during the change of cell count itself. That would replace the instantaneous matching assumption and test whether the action can select the rearrangement currently supplied by hand. No existing paper or archived run was edited.
