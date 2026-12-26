# A moving boundary on the diamond network

26 December 2026. [Initial test plan](PLAN.md) · [Working classical reference](<../Adaptive diamond/README.md>)

**Decision.** Use the distributed split and orthogonal wave transfer as a working numerical benchmark. Reject the two tested literal neighbour transfers for this geometry. The classical gravity run survived a full split. The operator which carries the long wave accurately needs wider interactions. The remaining problem is how to implement those interactions with the available ports, time and storage.

![Front coverage and wave errors](fronts_20261226_113416.png)

## Most informative run

Start with 729 A/B pairs on a periodic 9 by 9 by 9 diamond network. Use the oblique 0.035 disturbances, expanding initial data, and classical Λ = 3 gravity of the previous build. Choose 27 origins, one every three pairs along each old axis. The volume-equivalent pitch threshold is 0.086. Every origin was above it at launch. Their spacing and the threshold are assumptions. They do not come from a history sum.

| Time | Parents split | Active numerical sites |
|---|---:|---:|
| 0 | 0 | 1,458 |
| 0.35 | 27 | 2,862 |
| 0.53 | 189 | 11,286 |
| 0.75 | 513 | 28,134 |
| 1.03 | 729 | 39,366 |

The metric solver reached time 1.05. The linear scale increased by 2.85783. Mean expansion reached 1.000003 in units of the de Sitter rate. Peak and RMS deviations of the local curvature from de Sitter reached 3.14% and 2.22%. Maximum sampled constraint error was 0.000143 against 0.001. The largest fractional instantaneous volume change in the reconstructed field was 4.7e-15. The positive-vacuum sustained tests passed. The volume check uses interpolated fields at missing sites. After the first enlargement the solver already has interpolated values where newly released degrees of freedom start. Preserving volume there is a consistency check.

A single origin with the same propagation limit reached 63 of 729 sites, still giving 3.14% peak curvature deviation. Its completion test failed. Whole-domain expansion is present in both calculations. Classical equations supply the growth. The split adds resolution and capacity for new modes. This comparison prevents interpreting the curvature result as evidence that splitting creates volume.

[Distributed metric](metric_20261226_113159_388056/results.json) · [Single origin](metric_20261226_113111_111128/results.json)

## What the front limit means

At each time step take the minimum of lapse divided by the square root of the largest spatial metric eigenvalue minus the shift norm. This provides a conservative coordinate speed in any direction in the sampled metric. Accumulate 95% of the smaller of the two consecutive bounds. Each hop costs (√3+√11)/4 times the old coordinate pitch, covering the reference A to B to next A path. Release at integer hop counts on the old lattice. This uses a global minimum and an old-grid distance schedule. It bounds the prescribed activation front. It supplies no proof of microscopic causality for the field stencil or for the changing graph. An earlier diagnostic ending in 113053_075618 used the wrong second segment length and is superseded by 113111_111128.

In the corrected single-origin schedule three hops fit. A radius-three ball on the nine-wide parent lattice has 63 sites. Covering all 729 by this time with this radius requires at least 12 origins before overlap. The regular placement of 27 is sufficient. This finite-time counting bound gives no universal density or spontaneous birth law.

## What happens to a signal

Use the measured volume scale history in a passive scalar wave equation. There is no backreaction or coupling to local shear. Time step 0.005. The long-wave observable is the spatial norm of the difference against a continuum travelling mode on the same mean scale divided by the continuum norm. The active-mode calculation reconstructs the reference chart for diagnostics. The direct graph measurements use the actual shifted site positions and their quadrature weights.

| Distributed schedule | Peak long-wave error | Final error |
|---|---:|---:|
| Four links, local interpolation | 50.42% | 48.60% |
| Four links, parent mean field and momentum preserved | 39.59% | 36.88% |
| Orthogonal detail modes, order 4 | 0.60% | 0.52% |

[Direct transfer](literal_20261226_113301_823184/packet.json) · [Conservative transfer](literal_20261226_113301_823184/adjusted.json) · [Wider operator](active_20261226_113308_391038/case0.json)

The 5% target was set before the first direct tests. The wider rule was developed after the first failure. It changes the dynamics as well as the transfer. In particular it models a fine diamond operator projected onto the active subspace even before any new sites arrive. The direct and projected schemes have different coarse dispersion. This is an engineering comparison. It does not isolate a unique microscopic cause for the improvement.

For a more localized pulse the reference has the full fine diamond resolution from the start. Measure the final spatial norm of the difference divided by the initial pulse norm. This includes the error representing the source. The pulse has a range of wavelengths and is centered on one origin.

| Pulse launch | Filter order | Released | Coarse control |
|---|---:|---:|---:|
| 0.50 | 4 | 8.70% | 13.59% |
| 0.50 | 6 | 4.50% | 7.68% |
| 0.75 | 4 | 3.61% | 9.58% |

The order-4 early pulse remains a failure against a 5% comparison. Order 6 had a 5.24% transient deviation. The earlier order-4 hold control at 0.50 used the single-origin scale, equal here to the displayed precision. The hold operator never releases a new mode. The improved late pulse has a better represented initial condition as well as more modes for propagation. Pulse marks are exploratory.

## What actually changes

**Graph.** A parent splits into 27 pairs. The 27 A representatives occupy the usual three-by-three-by-three cube. Moving two boundary B representatives per direction into the previous cube leaves seven crossings one way and six the other. Pair the spare endpoints locally whenever a neighbour remains coarse. The chosen template avoids duplicate links for any subset of coarse neighbours. The old face retains one crossing. Filling the other side releases the remaining crossings. Check connectivity, four distinct reciprocal neighbours, volume weights and exact agreement with the regular diamond at both ends. The longest temporary link reaches 1.48 times the original bond. No proof of a four-dimensional filling, family transport at the moving rim, or unitarity of microscopic creation is claimed. This is a new spatial split model.

**Gravity.** Old A anchors remain. Each newly active metric value starts from a tensor product of seven-sample trigonometric interpolations per direction. At every Runge–Kutta stage the unreleased positions are constrained to their interpolants and only released values can depart. Temporary full-grid arrays and an eighth-order spatial derivative evaluate the classical equations. This operates on a known final template, independently of the raw cap wiring. The original elliptic initial solve and clock gauge still use global data. Only one tripling per axis was tested.

**Wave.** A three-band orthogonal transform separates an average component and two details per axis. Each sublattice begins with one coefficient per parent. At a split the 26 additional coefficients per sublattice start at zero. No preexisting wave amplitude is discarded. The chart-space Laplacian is projected onto this nested space. In active.py the code directly builds the sparse matrix on the released coefficients from the identity and three transformed one-axis shifts. It evolves just that state. The fine chart is still used for operator design, reference solutions, initialization and measurements. The sparse and full projected calculations agreed within 4.2e-15 relative error on six random tests. This validates the implementation. It does not make the sparse operator four-valent. For instance there were up to 70 opposite-sublattice coefficients coupled to one coefficient in the completed nine-wide order-4 test, where changing back to site coordinates recovers the four-link diamond operator. For a partial front a wider coupling remains. Compact filters can span much of these small boxes.

## Controls and files

- The original imposed-delay runs at widths 9 and 11, with 0.02 between parent hops, both passed metric tests. Those fronts were artificially fast. The 0.027% late pulse error at width 11 applies only to this faster schedule.
- With Λ = 0 and recomputed initial data there were no triggers. The final linear size was 1.02345. The width-9 maximum constraint residual of 0.001054 exceeded 0.001. The width-11 repeat reached 0.000248. The code marks both as failing a positive-vacuum expansion test by construction.
- [Order-4 early pulse](active_20261226_113308_391038/case1.json), [late pulse](active_20261226_113308_391038/case2.json), [late control](active_20261226_113308_391038/case3.json), [order-6 early pulse](active_20261226_113308_391038/case4.json), [order-6 control](active_20261226_113308_391038/case5.json), [early control](active_20261226_113214_097087/case2.json).
- Reproduce the main comparison from Local split with Python 3.13 and the sibling Adaptive diamond requirements. Run `python -B demo.py` with assertions enabled. It checks graphs, validates the sparse operator, reruns the distributed metric and compares probes. New timestamped folders preserve all earlier measurements. To repeat the single-origin speed limit use `python -B -c "from metric_front import drive;drive(delay=-2)"`. The kit includes source, summaries and time traces. Large state snapshots stay on the PC.

The next decisive check is whether the useful wider coupling can be carried by four actual ports in the available time with a bounded information budget. A dense collection of effective paths cannot be counted as a single native step without that check.
