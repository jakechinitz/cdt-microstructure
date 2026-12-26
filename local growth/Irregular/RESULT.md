# Irregular growth on the four-link network

26 December 2026 · Classical numerical experiment · [Plan](PLAN.md) · [Frozen wave test](TEST.md)

**Decision.** Keep the irregular graph construction. All six initial axial probes pass. The diagonal fails at the planned resolution. The transfer can amplify localized noise and the geometry preparation exceeds the exchange budget. The full rule remains unqualified.

![Two actual masks, resolution of the short wave and response to an isolated input](fronts_20261226_121459.png)

## What changed

Each coarse A/B pair can expand into 27 pairs. A shared face opens its remaining crossings when both parents have split. A local cap fills the unmatched ports while only one has split. All 64 possible masks of the six neighbouring parents give connected child blocks. Each child lies within 12 hops of at least one old owner. Every parent face retains a crossing, so the connected coarse grid stays connected. Four distinct neighbours per site and unit total quadrature mass per old site's descendants are preserved. Each new site carries its own dynamical variables after transfer.

The old repeating set of split locations and the globally solved repeating table of link corrections are gone. The periodic box, reference coordinates, split templates and four decision times remain. We tested two assumptions about where growth occurs.

* Each pair draws its own threshold uniformly from 0.34 to 1.03 in log physical pitch. The metric run measures log pitch from the change in log det(g) divided by six at the retained anchor. Fine wave probes use the nearly homogeneous approximation log pitch = t. All four width-nine threshold masks with seed 931 agree exactly with the metric run. Local pitch varies by under 0.00001 across that box at each decision. Random thresholds drive most of the irregularity.
* Each pair independently starts active with probability 1/27. On each subsequent decision the active set advances one parent hop. Some holes remain after the last step. These probes use the same mean expansion.

The metric solver measures physical expansion independently of the extra sampling sites. A split divides existing quadrature volume amongst children. This construction can represent an expanding metric while changing connectivity. It does not establish that adding cells produces expansion.

## Classical gravity check

Starting on the expanding branch of the Einstein constraints with a positive vacuum term Λ = 3, the width-nine metric run activated 12, 210, 435 and 729 of 729 parents cumulatively. Site count rose from 1,458 to 39,366. The scale grew by 2.85783 over 1.05 time units. The mean expansion rate ended at 1.000003. The RMS curvature discrepancy from the reference de Sitter curvature fell from 51.71% to 2.22%, with a final peak of 3.14%. The largest sampled constraint residual was 0.0003255 under the 0.001 tolerance. The largest instantaneous volume discontinuity was 4.7 × 10⁻¹⁵, as expected for this interpolation.

With Λ = 0 the scale grew by 1.02345 and no splits occurred. That control reached a residual of 0.0010635, slightly outside tolerance. Treat it as a diagnostic. The initial solve uses the full grid. During a partial split the metric code interpolates temporary values at inactive positions for the fine stencil. The graph waves receive only the saved mean scale of the positive run, with no feedback. The larger wave runs therefore test a separate propagation rule. They do not repeat the full metric solve at the larger sizes. No history sum or quantum graviton test is involved.

[Positive metric](gravity_20261226_120159_986117/metric.json) · [Zero vacuum](gravity_20261226_120157_994058/metric.json) · [64 masks](patterns_20261226_120015_119811/masks.json)

## Local link preparation and the wave check

At a mixed stage, start each link at the larger endpoint pitch. Relax three coordinate offsets by alternating weighted averages on the two sublattices for 24 sweeps. Compute each corrected link's contribution to a local directional energy tensor, split equally between its two parent blocks. Smooth the tensor by five rounds of the nearest-parent stencil (¼, ½, ¼) along each axis. Adjust the conductances along the local tensor error, with log changes clipped to ±0.4. Do this three times and relax once more. The whole-grid tensor is a diagnostic only. The calibration explicitly aims at unit long-wave speed in the supplied frame. Finite neighbour stencils can cover substantial fractions of these small boxes. The code uses parent arrays to implement the tensor stencil.

For a scalar field and its momentum, estimate slopes from the endpoints of all non-reversing walks through four hops. Move values to their new harmonic positions by first-order extrapolation. Propagate with the weighted four-link Laplacian. The comparison solves the continuum spatial mode with the same mean expansion and time integrator. Error is the volume-weighted RMS field difference divided by the expected sinusoidal RMS amplitude. Shared time discretization error is largely removed. All field tests here use floating point. The scores measure consistency with the harmonic chart.

| Width 27, original transfer | Endpoint error | Largest sampled error |
|---|---:|---:|
| Threshold, X / Y / Z | 2.58 / 2.67 / 2.63% | 2.64 / 2.84 / 2.66% |
| Seed growth, X / Y / Z | 3.32 / 3.40 / 3.35% | 3.36 / 3.40 / 3.36% |
| Threshold, (1,−1,0) | 9.25% | 9.25% |
| Threshold, X, omit conductance correction | 41.75% | 41.75% |

The three primitive axes use separate random layouts 1201, 1202 and 1203, respectively. The last two rows use 1201. Peak sampling includes transfers, every twentieth update and endpoints. The largest sampled absolute mean momentum in the six axial runs divided by mode frequency was 0.00259. The transfer does not exactly conserve this mean.

### Follow-up on the failed direction

The primitive basis is oblique. For integer mode m, squared physical frequency is proportional to mᵀ(FᵀF)⁻¹m. This is 1.5 for a primitive axis or (1,1,1), 2 for (1,1,0), and 4 for (1,−1,0). The last wave needs about 44 initial pairs across to have the resolution of a width-27 axial wave. At width 27 the two extra positive-sign modes finished at 3.56% and 2.94%. For the shortest wave, raising the width from 27 to 33 to 45 yielded 9.25%, 6.63%, 4.46% with unchanged settings. Different widths change the sampled layout too. This supports a resolution effect and leaves directional bias open. At width 27, changing to five conductance updates or two smoothing passes yielded 9.35% and 10.71%, respectively.

The width-45 threshold run reaches 4,920,750 sites. The memory-saving implementation checks the same adjacency, coordinates, masses, weights and other prepared arrays on nine small masks against the original layout. At large width it uses the local connectivity argument above in place of explicitly squaring a sparse matrix.

[Initial tests](fresh_20261226_120441_376227/) · [Further directions](angles_20261226_120915_352879/) · [Width 33 and sensitivity](diag_20261226_120632_591033/) · [Width 45](resolution_20261226_121033_627458/n45.json)

## Hidden cost of extrapolation

After seeing the smooth-wave results, we computed the response to every isolated unit input across four transfers at width 15 for each rule, seed 1201. For each input we divided the new mass-weighted field norm by the old norm. We collected all paths reaching the same input before squaring and verified each worst case by applying the original transfer directly. This measures individual columns of the transfer. Correlated inputs can have larger gain. It neither measures physical wave energy nor proves dynamical instability.

| Worst single input | Thresholds | Spreading seeds |
|---|---:|---:|
| Original slope penalty 0.03 | 8.38× | 10.44× |
| Stronger slope penalty 4 | 1.85× | 1.75× |

Raising the diagonal term in the slope fit limits extrapolation when the neighbours give little information about a direction. This exploratory change retained 2.83% and 3.57% endpoint errors on the two width-27 X probes. A fresh, more stringent test used the shortest diagonal at width 45 with seed 1204. Both growth rules missed 5% with the stronger penalty.

| Seed 1204 · width 45 endpoint | Thresholds | Spreading seeds |
|---|---:|---:|
| Original, same-layout control | 4.93% | 5.31% |
| Stronger penalty | 5.07% | 5.45% |

The short wave is marginal at this size. The extra penalty costs about 0.14 percentage points on both layouts. Retain both controls. A single width-45 pass cannot establish reliability.

[Impulse columns](impulses_20261226_121151_434048/) · [Stronger penalty](stable_20261226_121309_365896/) · [New layouts](confirm_20261226_121405_666030/) · [Matched controls](matched_20261226_121543_695051/)

## Exchange audit

The unit is one real number per directed port per synchronous round. Each force evaluation needs one round. For both field and momentum, collecting a value and three displacement moments over four hops costs 2 × (1 + 3 × 4) = 26 rounds, given the static moments. The numerical code enumerates the equivalent walks. The two surviving roots exchange their eight numbers each while immediately sending their own down disjoint trees. A depth d needs 16 + d − 1 broadcast rounds, including passing on the other root's data. The message simulation verified all 64 patterns. The combined cost is 41 + d per transition. Coordinates, storage, synchronized clocks, routing instructions, global stability checks and metric evolution are outside this scalar count.

Width 27 uses 401–402 force calls plus 207–208 transfer rounds, 608–609 total against 630. The original width-45 diagonal at seed 1201 uses 670 + 207 = 877 against 1,050. Geometry breaks both budgets. The straightforward coordinate schedule alone uses 24 sweeps × 2 sublattices × 3 components × 4 relaxation solves = 576 rounds per mixed stage. Three or four such stages require 1,728 or 2,304 rounds, before even collecting and spreading the tensors. These are schedule costs. No lower bound on every conceivable algorithm has been proved.

[Budget data](account_20261226_120717_971871/totals.json) · [Broadcast audit](budget.py)

## What to decide next

The largest obstacle is the expense of rebuilding coordinates from scratch. The next comparison should carry the previous coordinates and link weights forward, update only around changed faces, and charge every preparatory message. Test the shortest wave and the worst single-site transfer on the same cases before scaling further. For a microscopic interpretation, it also remains necessary to derive the growth trigger and let the graph and metric respond to each other.

## Reproduction

Extract with the sibling directories intact. Use Python 3.13 with the pinned packages in Adaptive diamond/requirements.txt. Run from Irregular, one command at a time with assertions enabled. Outputs have unique timestamps. The scalar driver reads the archived positive metric file to make runs comparable. A fresh gravity run creates its own pair of time-stamped directories. The figure uses the archived runs.

```
python -B topology.py
python -B gravity.py
python -B holdout.py
python -B budget.py
python -B lean.py 33 45
python -B impulse.py
python -B stability.py
python -B confirm.py
python -B matched.py
python -B plot.py
```

For the two extra directions and correction sensitivities run python -B extra.py. The width-33 archived result used the original memory layout. The compact layout in lean.py uses a different summation order for the diagnostic tensor. All files are research outputs separate from the publication set.
