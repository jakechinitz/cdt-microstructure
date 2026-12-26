# Can varying temporal connectivity produce measurable expansion?

25 December 2026 · Independent continuation of [the cell ledger](CUT_FLOW.md)

**The sections grow in actual three-volume. The equal-flip clock gives the wrong absolute thickness. Forward-only paths cannot serve as the complete signal rule.** These conclusions concern the [isotropic rank-five bit histories](BRIDGE.md). The [separate capped sampler](CAPPED_MODEL.md) and Claude's propagating birth fronts have different rules.

## 1. Does growth persist after removing the subdivisions?

Yes in the two specified metrics. I kept the history, orientation and seed fixed. For each of m = 20, 32, 48 I used seeds 31 through 34. I measured the three-volume A of the actual sections. No number of refined tetrahedra enters A. Define the effective radius as $(A/2\pi^2)^{1/3}$. Compare the midpoint of the history with the quarter point by averaging the two nearest half-integer areas at each. On a round four-sphere with uniform polar time the linear ratio is $\sqrt{2}$.

| Questions | Linear growth, unit orthogonal cubes | Linear growth, generator metric | Generator metric normalized area profile error |
|---:|---:|---:|---:|
| 20 | 1.301 | 1.343 | 5.04% |
| 32 | 1.355 | 1.375 | 3.88% |
| 48 | 1.386 | 1.395 | 2.90% |

These are four-history means. At 48 questions the standard deviation across the four generator histories is 0.038 in the ratio. In the independent tracer test below, two marked radial paths 30 degrees apart also increase their mutual **undirected graph distance** from about 0.117 to 0.167 of the full diameter, using 2,048 questions. This is a distance through the history, not a distance constrained to the cut.

## 2. Do volume and time agree in absolute units?

Set $R=(3V_4/8\pi^2)^{1/4}$ from the entire geometric four-volume. An ideal round history has equatorial radius R and pole-to-pole length $\pi R$. For a cut coordinate h let $L=\int (dV_4/dh)/A(h)\,dh$. This integrates the area-weighted mean normal displacement. It is independent of a monotone reparameterization of the same family of cuts. When normal displacement varies across a slice it need not be the length of any single trajectory. It is a Euclidean diagnostic, not a matter clock.

The [initial plan](TEMPORAL_PLAN.md) used the aggregate $V_4/\int A\,dh$ divided by $\pi R/m$. At 48 this was 0.693 for the orthogonal metric and 0.738 for the generator metric. Because a nonuniform coordinate changes that aggregate, the following control table uses L for **all** clocks and the generator metric throughout. Each entry averages the four histories. The central section here is at exactly half the height span.

| Questions | Equal flip L/πR | First available link L/πR | Pole projection L/πR |
|---:|---:|---:|---:|
| 20 | 0.837 | 0.909 | 0.970 |
| 32 | 0.763 | 0.891 | 0.961 |
| 48 | 0.742 | 0.905 | 0.957 |
| Equatorial radius / R at 48 | 1.105 | 1.016 | 0.993 |

The equal clock gives every bit weight 1. For the first-link clock each bit's weight is one plus the minimum distance from the start to the lower end of any edge flipping that bit. This distance is available from the ordered graph. I obtained it by taking the minimum bottom height of the four-cubes containing the direction, including the opposite cubes. This is a global statistic. Local availability at birth has not been shown. The pole projection uses the absolute component of each generator along the initial pole. It imports the geometry used to construct the graph.

The latter two clocks were added after seeing the initial discrepancy. [Projection plan](CLOCK_CONTROL_PLAN.md) · [First-link plan](FIRST_LINK_PLAN.md). All weights are positive, so no arrows change. The height functions differ on events that are unrelated by directed paths. They induce different cuts, which need not reproduce the original tetrahedron counts. A quarter of the height span does not generally give a quarter of L. In particular the first-link linear growth ratio at a quarter of its own height span was 1.141 at 48. The value 1.395 belongs to the original cuts. No single clock has been shown to pass all tests.

## 3. Exact limit on sideways communication

In each trial choose two fixed meridians from the pole separated by angle $\phi$. Send from polar angle $\alpha=\pi/4$ on the first to $\beta=\pi/2$ on the second. The angular distance between the events is $\gamma=\arccos(\sin\alpha\cos\phi)$. A directed path exists exactly when all bits already flipped at the source are also flipped at the target. Necessity follows from monotonicity. Sufficiency follows from a shortest gallery across separating planes as in [the distance proof](DISTANCE.md).

For one independent isotropic bit the probability of opposite answers at the two events is $\gamma/\pi$. The difference in their expected flipped fractions is $(\beta-\alpha)/\pi$. Subtracting and halving isolates the probability of an obligatory reverse flip. Thus

$$ p_{\rm reverse}=\frac{\gamma-(\beta-\alpha)}{2\pi},\qquad P_{\rm reachable}=(1-p_{\rm reverse})^m.$$

For every fixed nonzero angular separation this goes to zero. For the same meridian it is exactly one. More strongly, along any forward path the undirected distance between endpoints equals their height difference. By the uniform graph distance limit this forces equality in the spherical triangle inequality with the pole. Away from the two poles, the limiting endpoints lie on the same meridian. No change to the positive step weights creates a new route.

| Questions | Predicted reach at 30° | Observed across 4,000 fresh histories per row |
|---:|---:|---:|
| 20 | 66.61% | 67.65% |
| 48 | 37.72% | 38.25% |
| 128 | 7.43% | 7.15% |
| 512 | 0.00304% | 0% |
| 2,048 | below 10⁻¹⁵% | 0% |

This is a geometric existence probability over histories. It makes no assumptions about scattering or path weights. A Euclidean history does not need a physical causal cone. The obstruction arises if its arrows alone are taken as real-time signal paths.

## 4. Calculation and reproducibility

Within a four-cube let G be its metric matrix in unit parameter coordinates, $v=\sqrt{\det G}$ and w the four positive step heights. At local height s let f be the density of the sum of four independent uniforms with widths w. Inclusion-exclusion on a clipped simplex gives

$$ f(s)=\frac{\sum_{J\subseteq\{1,2,3,4\}}(-1)^{|J|}(s-\sum_{j\in J}w_j)_+^3}{6\prod_j w_j}. $$

The volume derivative is $vf$ and the section area is $vf\sqrt{w^TG^{-1}w}$. Sum over intersected cubes before taking any ratios. For w all ones the four midpoint densities are (1,23,23,1)/48. The independent determinant of three generator differences verified the area coefficient. The generic clock code used 96 Gauss-Legendre nodes. Across all rows the integrated volume agreed with the independent full volume within 0.009%. This checks the volume integral, not the complete error in L.

The initial first_link.py and first_link.csv are invalid and preserved for audit. That draft changed the base height but used the projection weights inside the cube. The corrected clock_checked.py uses the same weights for both and asserts positive total section area at every quadrature point. Only the corrected output is used.

Run in a fresh directory with bridge.py, NumPy and SciPy. Run [temporal_metric.py](temporal_metric.py), then [clock_control.py](clock_control.py), [clock_checked.py](clock_checked.py) and [arrow_reach.py](arrow_reach.py). Outputs are created exclusively. [Metric summary](temporal_metric.csv) · [Section data](temporal_slices.csv) · [Projected control](clock_control.csv) · [Matched clocks](clock_checked.csv) · [Signal results](arrow_reach.csv)

## Next decision for the simulation

Keep the Euclidean goal separate from real-time propagation. The decisive comparison is a probe built from adjacency alone in a history ensemble whose measure is not already isotropic by construction. Test a round low spectrum, volume profile, absolute scales and their fluctuations on the same histories against an ordered control. A failure of forward-only signalling does not invalidate that Euclidean comparison. A Lorentzian model will need physical propagation within or across changing sections. The forward bit relation alone is insufficient. None of these tests derives the history weights from the original paper.
