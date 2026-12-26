# Local expansion without a supplied scale history

26 December 2026 · [Design](PLAN.md) · [Equations and limitations](METHOD.md) · [Numerical comparisons](compare.py)

**The reduced classical model produces de Sitter-like expansion on a changing four-link graph.** The late rate follows the supplied vacuum term. Different local rates approach one another, while differences in size persist. A new interpolation rule suppresses the short curvature spikes during splitting. A separate run completes two generations of splits.

**The scale dynamics can produce the rate by themselves.** Switch off the spatial coupling or hold the graph fixed and the same rate appears. A physical theory in which the relationships alone generate volume remains open. The tests below assume a spatial metric, a classical action and a workable initial graph.

![Four numerical comparisons](outcomes.png)

The rate panel uses the corrected width-30 case and the two lower-vacuum width-nine controls. The curvature panel overlays two width-30 rules and the fixed width-29 control. The site count is the second-generation width-nine trial. The wave panel uses selected comparisons, with the 5% mark dotted. The plotted points are sampled measurements.

## What actually changed

The earlier large wave calculations received an array of scale values. Here each site evolves its own local scale and speed, using its four current neighbours. A pair splits when its measured size crosses a stored threshold at a quarter-time check. The new sites inherit the wave and geometry, then evolve independently. The scale array is absent from the package. The separate spectral reference is only used for computing errors.

I assumed locally isotropic geometry, unit lapse and zero shift **before** varying the classical metric action. The volume and kinetic terms have the form in Claude's homogeneous calculation. The gradient term comes from spatial curvature in that restricted metric. This keeps one geometric degree of freedom per site. It omits the lapse and shift variations and independent shear. In fact varying initial rates on a flat slice violate the full vacuum momentum constraint in this ansatz. The width-30 initial energy and momentum residuals were 1.513 and 1.449. At time 3 they were 0.000357 and 0.000149. The constraint violation at the start rules out interpreting the run as a full vacuum Einstein solution.

## Rate and smoothness

| Run | Start mean H | Time | Final mean H | Expected late H |
|---|---:|---:|---:|---:|
| Λ = 3, corrected width 30 | 0.85 | 3 | 0.999976 | 1 |
| Λ = 3, uniform from rest | 0 | 3 | 0.999760 | 1 |
| Λ = 3, fast start | 2 | 3 | 1.000087 | 1 |
| Λ = 0.75 | 0.85 | 6 | 0.500024 | 0.5 |
| Λ = 0 | 0.85 | 3 | 0.177358, falling | 0 asymptotically |
| Λ = 3, fixed graph with spatial coupling | 0.85 | 3 | 0.999976 | 1 |
| Λ = 3, fixed graph without spatial coupling | 0.85 | 3 | 0.999992 | 1 |

In the [width-30 run](accel_20261226_140646_703836/accel30.json), local H ranged from 0.163 to 1.537 initially and 0.99926 to 1.00171 at the end. Its proper-volume standard deviation fell from 0.265 to 0.000421. The late RMS intrinsic curvature was 0.00568. The scatter of log size remained 0.0718. One should distinguish rate convergence, spatial curvature and equality of local sizes.

The [coupling controls](screen_20261226_140202_342544/) are decisive. With independent regions, u = a^(3/2) satisfies u″ = (3Λ/4)u. A positive growing coefficient already implies H approaches √(Λ/3). Independent regions had even smaller final rate scatter. With the same width-nine graph held fixed, neighbouring interactions reduced the final scatter in log size from 0.0921 to 0.0724. On the changing graph the corresponding values were 0.0900 and 0.0705. The link term helped even out local sizes by about a fifth in these trials.

## A failure during growth and its repair

At t = 0.75, the original transfer produced RMS intrinsic curvature 0.776, 1.023, 1.315 and 1.747 as the initial width rose from 9 to 15, 21 and 29. Looking only at late curvature would have hidden this. A first attempt at matching the source of the local acceleration still gave 0.736, 0.848 and 1.043 at the latter three widths. It failed the resolution check.

I then changed how the same 32 local iterations combine the neighbouring data. The [accelerated interpolation](POLYNOMIAL.md) reduces disagreement between the pre- and post-split spatial forces. It is an extra classical numerical assumption. The previous norm-preservation argument does not cover this correction. The wave transfer stayed unchanged.

| Case | RMS curvature at 0.75 | At 1.00 | Sum of absolute energy jumps | Peak sampled field error | Endpoint field error |
|---|---:|---:|---:|---:|---:|
| Width 29 fixed | 0.586 | 0.351 | 0 | 0.94% | 0.94% |
| Width 29 original | 1.747 | 1.176 | 0.00938 | 4.75% | 3.03% |
| Width 29 corrected | 0.593 | 0.356 | 0.00162 | 4.75% | 3.03% |
| Width 30 original, fresh layout | 1.811 | 1.215 | 0.00923 | 4.68% | 2.93% |
| Width 30 corrected, fresh layout | 0.594 | 0.355 | 0.00060 | 4.68% | 2.93% |

These are [single-layout trials](accel_20261226_140646_703836/), with different seeds at different large widths. The lower-resolution wave failures remain. Width 15 ended at 6.41% error and width 21 peaked at 6.15%. The high-resolution check used a passive scalar at one diagonal wave vector. There is no tensor-mode test here. The release volume jumps were small but nonzero. At width 30 the largest corrected jump was 0.0044%. There is no proof that the unmodified action selects the correction.

## Can cell count keep up?

Starting at width 30 gave 54,000 sites and ended at 1,458,000. One generation caps the cube root of site count at three times the initial value, reached at t = 1.5. Length measured by the metric grew by 19.17 by t = 3. The fixed-graph run also grew by 19.17.

In a [second experiment](repeat_20261226_141010_215228/), after the first generation filled I relabelled its uniform graph as the parent graph for another generation. The first handoff implementation passed the wrong array shape to the next geometry update and stopped. I corrected the shape and reran the same inputs. The handoff itself preserved adjacency, the scalar state and volume to numerical precision. The maximum Laplacian discrepancy was 1.43 × 10⁻¹⁴. No earlier second-level threshold was due at the scheduled checks in the two expanding runs. Both handoffs were globally synchronized at time 1.25.

| Starting width | Sites initially | After two levels | Length ratio from count | Length ratio from metric |
|---|---:|---:|---:|---:|
| 7 | 686 | 500,094 | 9 | 19.159 |
| 9 | 1,458 | 1,062,882 | 9 | 19.164 |

At time 2.25 the width-nine trial had 1,051,858 sites and metric length ratio 9.053. By 2.5 both generations were full. The later mismatch is partly the explicit two-level ceiling. Unlimited local repetition would have to remove the global handoff, handle neighbouring blocks at different levels and keep the mass and wave budget honest. The strong wave test and the two-level test were separate. Their results cannot be combined into one claim.

## Claude's current route

I read the local notes through Free webs 2026-12-26 / Both ways. Claude reports finite patches with mirror endings under a revised at-most-four port condition. Its first unstable birth-and-removal calculation was followed by a different stationary branch that retained the target rate. Its exact single-size switch experiment grew at nearly the same rate with zero vacuum. Those are Claude's reported results, not independent replications. The present runs give a classical target for any candidate microscopic rule. They omit the complex history sum, delayed completions and reverse births.

## Checks and reproduction

[The small checks](pilot_20261226_140041_206133/checks.json) found relative action-derivative error 9.44 × 10⁻¹¹, time-reversal error 8.44 × 10⁻¹⁵ on a fixed mask, homogeneous scale error 2.13 × 10⁻⁶ and static zero-vacuum scale error below 10⁻¹⁵. [Halving the step](controls_20261226_140618_270540/) changed the width-nine endpoint field error by less than 0.002 percentage points. Refining the independent continuum reference and halving its time step changed its sampled field by less than 0.0006% in relative norm.

Use Python 3.13 with Adaptive diamond/requirements.txt. Keep the directory tree intact and run from Local expansion. The archive contains all result data read by compare.py and the earlier frozen geometric coefficients and transfer filter. The scripts use the archived control for repeatability. Numerical launches create separate timestamped folders. The accelerated run includes a large original-rule comparator. The width-30 trials used more memory and about one to two minutes each on this machine.

```
python -B validate.py
python -B compare.py
python -B chart.py
python -B local_run.py
python -B screen.py fixed,9,1281,3,3,mixed,1,fixed,0,1 independent,9,1281,3,3,mixed,0,fixed,0,1 unlinked,9,1281,3,3,mixed,0,live,0,1 zero,9,1281,0,3,mixed,1,live,0,1 low,9,1281,0.75,6,mixed,1,live,0,1 rest,9,1281,3,3,rest,1,live,0,1 fast,9,1281,3,3,fast,1,live,0,1 ref n21,21,1282,3,3,mixed,1,live,1,1
python -B larger.py
python -B controls.py
python -B match.py
python -B accelerate.py
python -B repeat.py
```
