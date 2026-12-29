# Angular feedback and the 27-region test

26 December 2026 · [Derivation, assumptions and code](RUN.md) · [Decision rules](PLAN.md) · [Mesh marks](MESH_PLAN.md) · [Growth marks](SIZE_PLAN.md)

**Hold the production run.** The current build can evolve a quantum state over genuinely different spatial meshes. Its spatial angle term cannot distinguish meshes with the same point and tetrahedron counts. Neither changing the fixed spatial weight nor improving the count solver addresses that identity.

![Spatial register checks](screen.png)

## Independent mesh register

Each state is an unlabelled triangulation of a closed three-sphere. The search exhausts the reachable component of the stated seed under reversible 2↔3 moves. It counts each class once. The model assumes a topology, an equilateral metric and a specific set of moves. It has no hypothesis that the space must be round. These are small spatial screens.

| Points | Reachable classes | Mean dual distance, weighted | Busiest vertex share | Narrow neck, weighted | Narrow neck, uniform |
|---:|---:|---:|---:|---:|---:|
| 7 | 5 | 1.79 | 65.2% | 41.6% | 40.0% |
| 8 | 39 | 2.08 | 59.5% | 38.4% | 35.9% |
| 9 | 1,296 | 2.37 | 52.7% | 23.7% | 21.1% |
| 10 | 247,882 | 2.65 | 46.8% | 11.6% | 9.9% |

A neck here is a missing tetrahedron with all four boundary faces. It may separate a small bud. The [fixed-size ensemble](ensemble.csv) passed the predeclared compactness checks. From 9 to 10 the mean maximum load divided by the mean load fell from 1.187 to 1.170. Distance scaled by the cube root of tetrahedron count moved from 0.835 to 0.851. The probability of no neck and load ≤1.25 rose from 69.1% to 81.9%. Equal weighting passed too, with 72.4% and 84.6%. There is no evidence here for angular selection of a smoother phase. Both catalogues are too small for a dimension claim. The separate descriptive log slopes within 9 and 10 points were 0.296 and 0.264.

I then linked the catalogues by reversible vertex insertion and removal. Each adjacent pair of unlabelled meshes has one unit hopping. The full register has 249,222 distinct states. The initial state is the equal positive superposition at eight points.

| Maximum points | Final mean with angles | Without angles | Probability at maximum, with angles |
|---|---:|---:|---:|
| 9 | 8.7891 | 8.7920 | 81.8% |
| 10 | 9.6541 | 9.6515 | 78.6% |

The difference from changing the cutoff is 0.865 points. The angular contribution shifts the final mean by less than 0.003 points in either run. This fails both cutoff marks. The separate Euclidean sum without size regulation has 99.43% of its mass at ten points when ten is the limit. [Evolution](evolution.csv) · [Static counts](equilibrium.csv) · [Links](links.csv)

## Regional operator

**Exact at one extra per region.** All 134,217,728 marked configurations of 27 regions were included through 111,618 exact symmetry classes. At r=0.99 and time 2 the full term gave 2.87685 mean extras from empty versus 2.85077 with only its fixed-count average. From the half-filled product it gave 3.19972 versus 3.23908. The angular effect survives count matching but reverses direction with preparation. The one-extra ceiling makes this a feedback test only. [Runs](binary.csv)

**At high occupation the same construction runs out of feedback.** With b occupied regions and E occupied neighbour pairs, the residual shape coefficient multiplies 3(b−27)+E−81. It vanishes identically when all regions are occupied, regardless of relative heights. The mean absolute residual in the one-width projection never exceeded 2.29×10⁻⁸. A solver could change the probability of an empty region. It cannot change the identity. The surviving increment −0.11839026 per added point shifts q from −1.98 to −2.09839, outside the uncorrected |q|<2 growth band. Cancelling that increment requires an additional choice of bare price, and is excluded from the full results.

| r and model time | One width, off | One width, full | Five widths, off | Five widths, full |
|---|---:|---:|---:|---:|
| 0.99 at 2 | 1.010 | 0.627 | 0.974 | 0.599 |
| 0.85 at 1.5 | 1.728 | 1.392 | 1.701 | 1.368 |
| 1 at 2 | 0.936 | 0.575 | 0.901 | 0.549 |

Entries are final/initial **regional count**, not physical length or measured spatial volume. The sign of the original small off-term trend even depends on the reduction. [Single width](populated.csv) · [Multiple widths](multi.csv)

**What scaled.** Five conditional width modes per total passed the full pair tests, including minimum terminal fidelity 0.99935. On 27 regions they give a small executable projected system. For the unmodified hopping at r=0.99, 38.9% of the initial squared quantum velocity after removing global phase goes outside every fully permutation-symmetric subspace. The same number is 25.0% at r=0.85. These are initial tangent fractions, not errors in mean volume. A solver has to retain which sites are neighbours. The unrestricted, highly occupied 27-region quantum problem remains unvalidated.

## Decision

No additional tuning or larger run of this static-only version. The next instrument worth building is a causal interpolation between two meshes. A target for it is to compare transitions with identical endpoint counts and different intermediate connectivity, including their time-directed hinge angles. It needs a discrete clock, a rule for allowed interpolations, metric assignments and their counting. A size term must be kept or specified as an ensemble control. For a decisive comparison these choices and a zero-vacuum control should be fixed before testing for expansion. The present results establish neither de Sitter emergence nor an advantage in assumptions.
