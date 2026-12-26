# Neighbouring regions with different expansion rates

[Interactive comparison](<Uneven expansion.html>) · [Results table](outcomes.csv) · [Test plan](PLAN.md) · [Equations and checks](LAYERS_METHOD.md) · [Earlier equal-width result](../GROWTH_BRIDGE.md)

**On the expanding branch, the local spacetime geometry approached de Sitter in all seven nonuniform tests.** Different regions retained different volumes. A separate case with a contracting pocket developed a larger local curvature disturbance over the time tested. The sign and preparation matter.

These are solutions of the classical metric action in a restricted spatial family. They allow independent rates along all three axes, changing from layer to layer along one periodic direction. Translations in the other two directions remain symmetries. The tests go beyond one common scale factor. They do not evolve a fully irregular three-dimensional network or perform a quantum history sum.

## What was allowed to change

Each layer has its own depth, its own transverse face dimensions and three directional velocities. Its face with the next layer is shared. Unequal rates can create and propagate waves. Initial data obey the local energy and momentum constraints. A constant positive vacuum density and initially expanding local volumes are inputs to the main cases. The mean scale, rate of expansion and curvature are outputs. There is no smoothing, averaging, damping parameter, prescribed scale factor or constraint correction in the time update.

Time is measured by clocks travelling normally to the initial spatial surface. Set $\Lambda=3$ for the positive-vacuum cases, so the reference rate $H_*=1$. The main comparison runs for three reference expansion times. Expansion in the table means one third of the local logarithmic volume derivative. Error in curvature compares all independent spacetime curvature components to the constant-curvature tensor in the observers' orthonormal frames. A value of 1 means an error the size of the target. The RMS uses proper volume weights.

| Initial disturbance | Initial range of H | Final range of H | Curvature RMS, start → end | Largest / smallest final volume |
|---|---:|---:|---:|---:|
| Rate varies on flat space | 1.000–1.540 | 0.99998–1.00013 | 3.430 → 0.000209 | 1.32 |
| Bent slice | 1.000–1.375 | 0.99931–1.00040 | 2.880 → 0.000219 | 1.71 |
| Shape and motion | 1.024–1.312 | 0.99968–1.00031 | 3.094 → 0.000282 | 1.37 |
| Nine overlapping waves | 1.041–1.904 | 0.99943–1.00046 | 5.779 → 0.000563 | 1.94 |
| Localized pulse | 1.000–1.427 | 0.99990–1.00038 | 1.430 → 0.000137 | 1.43 |
| Strong initial shear | 1.091–11.387 | 0.99936–1.00047 | 36.091 → 0.000362 | 6.83 |
| Unequal starting volumes | 0.791–1.291 | 0.99911–1.00052 | 0.520 → 0.0000715 | 7.02 |

Before the first runs the moderate-case marks were 1% maximum rate error, 5% RMS and 10% maximum curvature error, with at least ten layers across the reference horizon in the least resolved region. The two extra tests of unequal volumes and very strong shear were judged by the same marks. Across the seven cases the largest final rate error was 0.089%, the largest final RMS curvature error 0.0564% and the worst single local curvature error 0.131%. The largest recorded absolute constraint diagnostic across the seven fine runs was below $1.4\,10^{-9}$ in the chosen units.

The first five and the unequal-volume case use 8,192 layers for the reported results. In the strong case even 8,192 gave only 4.7 layers across the reference horizon at the worst location. I repeated it at 10,240 and 20,480. Only the last passed the resolution mark, with 11.75. Its RMS curvature error agreed with the 10,240 result to about $3\,10^{-13}$ in absolute units. This is numerical convergence within the reduced model.

## What caused the convergence

**Expansion alone does much of it.** A control evolving the initial flat regions independently, with spatial derivatives removed, also brought their growth rates together. In that control the local expansion obeys $\dot H=3(1-H^2)$, so rate agreement by itself would be weak evidence. Once these regions are interpreted as neighbours, the control violates the spatial gradient conditions. Its apparent curvature cannot serve as a physical control geometry.

**The shared geometry carries disturbances.** At a point about 0.60 initial length units from the center of the pulse, half the difference of the transverse rates started at 0.000259. At time 0.5 it reached 0.0935. With the regions isolated the same reading was 0.0000579. This distinguishes genuine spatial transport from many separate local expansion laws. The waves subsequently weakened. The control provides no reason to claim that communication made the rates equal faster.

**Equal rates do not erase the earlier stretching.** For two packets followed by the chosen clocks, the change in their log volume ratio is the integral of three times the difference in local expansion rate. That integral can approach a nonzero constant. The unequal-volume run began at 13.46 to one and ended at 7.02 to one. A residual volume ratio for the tracked regions does not by itself imply nonzero tidal curvature.

## Where it fails or becomes ambiguous

* Setting vacuum to zero while adjusting the initial velocities to satisfy the new constraint gave final rates 0.064 to 0.157. The preferred positive rate disappeared.
* Reversing the rates in the flat-slice test increased curvature RMS from 3.43 to 68.26 by time 0.25. An initial attempt to continue to 0.375 hit the minimum step near 0.2824 at 256 layers. The shorter comparison was then repeated through 8,192. A breakdown of these clocks is possible. Nothing here establishes a singularity.
* A nonuniform slicing of constant-curvature spacetime gave local rates from −4.14 to +1.60 at time 0.2 while the maximum tensor error stayed below $8\,10^{-10}$ at the endpoint. A contracting coordinate region can occur even in de Sitter.
* Adding a real wave to that slicing produced a case with local contraction and **positive volume-weighted mean expansion** at the end. From time 0 to 0.2 the observer-frame RMS curvature error rose from 0.484 to 0.865, and the peak from 0.662 to 2.414. The maximum absolute signed curvature scalar in [the separate check](scalar.csv) rose from 0.347 to 0.662, while its mean absolute value fell from 0.169 to 0.123. This is local amplification. The test is short and does not establish eventual collapse or failure to relax.

## How close this is to the tetrahedral action

I used two evolution solvers. One evolves the metric equations in the refinement limit. The other varies the widths directly, using the exact spatial hinge angles with a discretized time kinetic term. Their agreement improves as spacing shrinks. In the nine-wave case the maximum final directional-variable error versus the first solver fell from 0.000978 at 128 layers to 0.00000460 at 2,048. A third check evaluated the four-dimensional angle variations on samples of the solutions. Those residuals also fell with spacing. Details and limitations are in [the technical note](LAYERS_METHOD.md).

The result supports **local relaxation of an existing expanding geometry**. It does not select this branch from the ontology, show that new primitive cells assimilate into it, or show that a sum over irregular shapes produces this spacetime. The geometric sector, smooth metric limit, real-time prescription, symmetries and vacuum density are still assumptions. No transfer of the separate fixed-link fluctuation result to this calculation is assumed.

The next useful test is whether the smoothing survives a local change in cell count and connectivity while the same disturbance crosses the affected region. A control with identical metric and no change in count would distinguish a physical defect from a harmless change of resolution.
