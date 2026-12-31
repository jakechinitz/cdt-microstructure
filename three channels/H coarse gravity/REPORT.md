# Does stuttering reach large scales in H1–H4?

30 December 2026 · archived r = 3 histories · target N41 = 260,000 · 80 layers

**Averaging hides most of the visible stutter. In H4 the alternating layers also have different geometry across the whole layer. The gravity data give no consistent shift across the two stuttering histories, and they cannot exclude one.** Keep the stuttering warning and the gravity verdict separate.

[Comparison figure](scale_check.png) · [Methods and reproduction](METHOD.md) · [Initial plan](PLAN.md) · [Diffusion extension](LONG_PLAN.md) · [Spatial check](SPATIAL_PLAN.md)

## What survived averaging?

H3 and H4 had high stuttering scores in the prior assessment. I froze the eight-layer regions and the parity of their large vertices using the earlier 100k–300k window. I evaluated them in the last common 200,000 sweeps ending at 597,500. These histories share ancestry, used adaptive volume control and stopped short of the original horizon.

| Signed contrast of log peak incidence | 1 layer | 3 layers | 5 layers | 7 layers |
|---|---:|---:|---:|---:|
| H3 | 0.213 | −0.058 | 0.023 | −0.008 |
| H4 | 0.264 | −0.067 | 0.048 | −0.021 |

Seven-layer averages reduce the absolute contrast by 96% and 92%. Averaging an exact alternating signal already gives suppression by a factor of seven, and pairs erase it exactly. This tells us what survives smoothing a measurement. It cannot establish that integrating out fine geometry leaves the same gravitational law.

## What did geometry show without averaging layers together?

| History | Prior L | Mean spatial distance | Longest spatial mode | Second mode | Spread through time |
|---|---:|---:|---:|---:|---:|
| H1 | .106 | −8.0% | −18.9% | −12.1% | 6.78 layers |
| H2 | .111 | +5.3% | +12.7% | −2.9% | 6.63 layers |
| H3 | .214 | +1.4% | −4.3% | +12.8% | 6.78 layers |
| H4 | .264 | +18.3% | +43.4% | +40.1% | 6.56 layers |

Percentages compare the earlier high-peak parity with its opposite, after dividing lengths by the cube root of the layer's tetrahedron count. Distances also remove a smooth trend. H4’s direct distance differences without trend removal were +16.8%, +16.7%, +17.1%, +21.6%. Two extra frames and the whole-layer spectral check followed the first observation. The modes use inverse square roots of spatial graph Laplacian eigenvalues. They probe large distances and can respond to bottlenecks. They do not measure gravitational waves. The low-L histories show that parity differences can occur in other geometries too.

The last column measures RMS displacement along the time circle in a 16,384-step random walk across the four-dimensional geometry on two snapshots per history. The high-versus-low parity difference in **squared** displacement was −0.21% in H3 and +0.57% in H4. The smaller C15 and C40 comparison also showed limited separation in overall spread, 5.39 versus 5.60. This probe may be insensitive to some spatial changes.

## Did large-scale gravity change?

| History | Fitted width | J.11 gravity ratio | Checks missed |
|---|---:|---:|---|
| H1 | 13.63 | 1.046 ± .058 | Width |
| H2 | 13.68 | .958 ± .023 | Width |
| H3 | 14.08 | 1.062 ± .054 | Width and drift |
| H4 | 12.77 | .860 ± .029 | Width |

The numerical ratios are within 0.80–1.25. **None qualifies for a gravity verdict.** The inherited width cap is 10. All have eight consecutive thin layers in every sampled frame, so the width veto alone does not establish physical crowding. H3’s fitted width drifts from 13.41 to 14.77 across halves. The error bars reflect the estimator only. Slow shape observables have roughly 3–8 effective samples despite 1,000 profiles per run.

At nine layers of separation, calibrated relative volume fluctuations versus the low-L references differ by +61% for H3 and −26% for H4. The respective half-window changes were +2%, +15% and −35%, +7%. The planned same-direction 10% warning did not replicate. Projecting out one local alternating volume fluctuation shifted the inferred ratio by −3.1% in H3 and −6.3% in H4. The same filter also moved H1 and H2 by comparable amounts. It removes ordinary fluctuations and leaves the actual vertices in place.

**Decision.** H4 warrants tracking size-adjusted spatial distances alongside gravity at later sizes. H3 shows why a large local stutter alone cannot tell us how much gravity changes. The archive cannot separate a persistent sampling effect from an equilibrium property or measure a force between sources. No production sampler, eligibility rule or manuscript changed.

[Geometry data](comparison.json) · [Scale comparisons](scale.json) · [Filter sensitivity](deletion.json) · [H1](H1/read.json) · [H2](H2/read.json) · [H3](H3/read.json) · [H4](H4/read.json)
