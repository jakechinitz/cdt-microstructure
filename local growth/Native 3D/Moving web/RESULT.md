# Can the web change its neighbors?

25 December 2026 · [Comparison figure](comparison.png) · [Control criteria](CONTROL_PLAN.md) · [Web criteria](PLAN.md) · [Details](METHOD.md)

**A four-port web can change neighbors reversibly at fixed count. The physical motion accompanying the change remains open.** A separate calculation passed a three-dimensional classical de Sitter screen on a fixed domain. The trajectories never used a changing graph.

## What changed

The starting postulate and fixed connectivity are independent. Keep the initial geometry consistent. Permit two different interiors with the same boundary. The example replaces the diagonal of a six-point region made of four tetrahedra. To preserve four port colors it first uses a finer representation with 24 small tetrahedra per coarse tetrahedron. That choice is an extra assumption.

* A single patch contains 96 small cells before and after. Under the chosen identity matching 102 internal links change. All cells have four distinct reciprocal neighbors. Each link joins opposite orientations. Every outside link stays fixed. The inverse restores the graph exactly.
* There are 16 new alternating two-port cycles of length ten, absent in the initial web. This distinguishes the colored graphs even after renumbering the cells. The surface, volume and integrated angle energy can be identical. This could still be a redivision of the same physical space. A distinct gravitational state has not been established.
* [Graph checks](../Readiness/switch_20261225_215655_575091/flags_8_1.json) also include [64 simultaneous patch changes](../Readiness/switch_20261225_215655_575091/flags_8_64.json) on the 73,728-cell grid.

## What it takes to match motion

The probes below compare the change in the energy and momentum equations at a proposed switch, divided by the original coarse patch volume. The tolerance is 0.001 per component. The final fit also applies 0.001 to the integrated energy change per patch volume. They check a single instant. A small difference does not establish absolute balance in the new coarse discretization.

| Test | Result |
| --- | --- |
| Only the new diagonal rate free, oblique zero-vacuum starts | 0 of 21,824 centers could meet even the momentum limit at the assigned length |
| Allow one surrounding layer of rates to change | 2 of 8 met the local limits |
| Allow two surrounding layers | 8 of 8 met the local limits |
| New test locations, two layers | 16 of 16 met local limits, 0 of 16 also met the integrated limit |
| Include the integrated limit in the fit, same zero-vacuum locations | 10 of 16 met both |
| Apply that combined fit to the final positive-vacuum geometries | 16 of 16 met both, worst 0.0009975 |

The two-layer fit uses 811 interior edge rates in a 900-tetrahedron neighborhood. It is a constrained preparation with considerable freedom. The combined fit was introduced after observing an integrated mismatch in three of the first eight final-state patches. The additional eight sites use the same two snapshots. These tests provide no unbiased probability of a move succeeding. The zero- and positive-vacuum settings differ in several respects, so the difference in counts cannot be attributed to expansion alone.

**The unresolved part is a reversible physical update.** Running the local fit backwards misses the original relative rates by up to 0.0511 in the chosen time units. An explicit translation that keeps the vertex field as side information reverses the rates to roundoff, but small changes away from the prepared input can already break balance. No move-selection probability, history amplitude or new capacity was added. No changed mesh was subsequently evolved.

[Local probes](flux_20261225_215822_576967/n24.json) · [Reverse fit](validation_20261225_220531_740989/n24.json) · [Conditional inverse](paired_20261225_220707_374649/j0.json) · [Combined test on rough data](netzero_20261225_221002_318266/n24.json) · [Final oblique patches](net_20261225_220905_113430/p1.json)

## What the fixed control established

The previous synchronous fixed-angle scheme remains on hold. The new moving-coordinate solver evolves the **smooth metric limit** of the action. It keeps the spatial domain and grid relationships fixed. It admits variation along all three axes and all six metric components.

In the [zero-vacuum stress test](gate_20261225_220410_625754/gate.json), both spatial grids achieved a conservative estimated light crossing. The maximum metric residual was 0.000597 at 17 sites per axis and 0.0000853 at 21. The largest refined-angle residual was 0.000533. The raw finite angular reading still failed, including 0.00445 on the 32-site reading at time 2. A refined metric-control pass cannot license the original finite-web solver.

After the control qualified, the [classical screen](control_20261225_220501_886297/results.json) ran on this PC. It used a positive vacuum Λ = 3, the expanding initial branch, a periodic region of initial width 0.5 and two wave families. Both families passed on 17 and 21 sites per direction. Both also passed with half the time step on the 17 grid. The checks cover the last 0.15 of 1.05 reference expansion times.

| Fine grid, 21 per side | Initial worst curvature error | Final worst error | Final volume-weighted RMS | Maximum shear, initial to final |
| --- | ---: | ---: | ---: | ---: |
| [Axial](control_20261225_220501_886297/n21_p0_s1_L3.json) | 50.75% | 2.40% | 1.74% | 0.0818 to 0.00385 |
| [Oblique](control_20261225_220501_886297/n21_p1_s1_L3.json) | 93.62% | 3.52% | 2.44% | 0.0887 to 0.00626 |

The initial mean rates were already within 0.027% of the benchmark because of the constraint and branch choice. Curvature and declining shear are the informative tests. Shear oscillates. The decline refers to its amplitude, with no monotonicity assumption. The worst rate error over the final interval was below 0.006%. The worst resolution was above 11.8 samples per reference radius. The [zero-vacuum twin](control_20261225_220501_886297/n17_p1_s1_L0.json) ended at mean rate 0.02158 instead of approximately one. Its initial rates were recalculated for zero vacuum. Final curvature measurements were checked with centered time differences on both fine runs, agreeing to within 10⁻¹¹ in the peak. The six positive-vacuum trajectories and one zero-vacuum twin used about 174 seconds for their time loops.

This is a short, small-box, weak-perturbation result. It supports attraction toward local de Sitter curvature in this classical model. It leaves the vacuum, sign, initial geometry and field representation as inputs. It does not test quantum selection, a cosmological matter sector or a dynamical graph.

## Next decisive test

Give both triangulations a common physical state space and construct a reversible update that also matches momentum and total energy on perturbed inputs. Compare the subsequent evolution to an untouched twin, including an observable that could distinguish the two graphs independently of the grid. A legal switch and a metric that settles are each useful. Only a coupled evolution can demonstrate both occurring in the same history.
