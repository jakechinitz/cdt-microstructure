# Native 3D readiness · 25 December 2026

**The revised fixed-web engine passed the short tests. The de Sitter experiment was held.** A stable way to evolve irregular classical geometry over a short interval now exists for the tested data. A physical law for adding capacity was never invoked.

[Build and commands](README.md) · [Equations and caveats](METHOD.md) · [Full test log](checks/20261225_213928_300814/report.json) · [Quick test log](checks/20261225_214024_459808/report.json)

## What the tests eliminated

The first implementation had a rapidly growing lattice mode even with zero vacuum. It also took a linearly balanced initial perturbation out of balance immediately. Long waves alone would have missed this. In the original scan the long-wave error was only 0.51% at 32 samples per period.

* Aligning diagonal components reduced the maximum absolute linear balance failure on 4,095 nonzero sampled wave vectors to 2.84 × 10⁻¹⁴. The original growth proxy reached 2.494 per unit lattice time. With alignment it was 0.000312, below 0.001. This is a finite numerical scan. The short-wave squared frequency divided by the lattice wave number squared still reaches 1.63 for one branch.
* Diagonal alignment alone missed the nonlinear cutoff for the oblique family at 16 sites per axis. The worst error was 0.00525. Placing all six kinetic components at a common site before computing the energy reduced this to 0.00126. That resolution remains on hold for this family.
* We kept 0.001 as the local test limit and required two finer grids to qualify. The action derivative, reversals, changed time step and independent metric comparison were checked separately. The angular balance was the largest of the three local residuals in every row below.

## Full alignment, zero vacuum, four steps

| Sites per axis | Tetrahedra | Worst axial residual | Worst oblique residual | Largest state difference vs smooth control across both families |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 3,072 | 0.003388 | 0.004755 | 0.0004154 |
| 12 | 10,368 | 0.001573 | 0.002165 | 0.0002084 |
| 16 | 24,576 | 0.000911 | 0.001257 | 0.0001233 |
| 20 | 48,000 | 0.000592 | 0.000822 | 0.0000812 |
| 24 | 82,944 | 0.000416 | 0.000574 | 0.0000575 |

The last column compares every metric and rate entry to the 25-site metric solution resampled to the same coordinates. At 24 sites the larger independent energy residual was 0.0000103 and momentum residual 0.0000108. Halving the time step at eight sites changed any state entry by at most 2.32 × 10⁻¹⁰. The angular action variation check for the selected placement had error 4.24 × 10⁻⁹.

The suite recorded 40 checks, with three holds on earlier candidates and no additional failures. The full suite took 44.92 seconds and the quick checks took 2.40 seconds inside Python. These are single-machine timings. The variants were developed using these fixtures. They are regression data, with no blind validation claim. The additional finer resolutions were specified [after the 16-site result](REFINE.md).

## What would make the next result meaningful

1. **Classical geometry on a fixed graph.** Test a longer zero-vacuum crossing with an independent oblique seed and a larger box. Check that the error stays small through a wave crossing and that both spatial resolutions still resolve the curvature radius at the end. The short suite spans only 0.08 over a coordinate period of 2π. No inference about a late-time attractor is justified yet.
2. **Physical growth.** Supply a reversible local change in active capacity on a general 3D geometry. Measure its local energy and momentum before and after against a no-addition twin. The [earlier successful strip](<../Uneven growth/Cell additions/Quick screen/RESULT.md>) used a reflection plane and two translation symmetries. Numerical refinement adds no physical volume.
3. **Interpretation.** A classical de Sitter test with positive vacuum and an expanding branch can address attraction to constant curvature on a selected starting geometry. The regular start, time convention, metric approximation and global half-step interpolation remain inputs. A local microscopic history rule, quantum amplitudes and the origin of the vacuum remain open. No CDT criterion or parameter has been used.
