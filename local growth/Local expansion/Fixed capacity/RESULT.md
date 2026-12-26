# Can new connections carry the growth?

26 December 2026 · [Test plan](PLAN.md) · [Construction and reproduction](METHOD.md) · [Wave criteria](MOVING.md)

**Integer volume works in the regional model. The fully built wave test remains open.** With no continuous size field, the length inferred from counts alone grew by 19.174 over three time units. The previous changing-metric experiment gave 19.170. Freezing the counts now freezes all physical volume. Different regions can add unequal numbers of cells without waiting for a generation to finish.

The late rate is already favoured by the assumed classical action. The evidence concerns its implementation with fixed-volume sites. The test leaves the microscopic action, causal joining rule and quantum history sum open.

![Count rate, long run, graph distances and wave errors](count_test.png)

The top panels track integer counts without allocating each vertex. The bottom panels use actual edges. Circles and squares in the distance panel start with one and two face tiles across respectively. Lines between observations are visual guides. The large moving cases cover shorter time intervals.

## Three separate tests

### 1. Growth measured by counting

Each periodic material region carries a velocity and an even integer width. All of its 2w³ sites have the same fixed volume. The force sees only completed volume. A signed remainder schedules the next integer change, always less than or equal to half a width quantum in magnitude. There is no ceiling on the width in the rule. The [implementation](counts.py) uses a continuous momentum, a common time step and a neighbour stencil on regions. It assumes a periodic reference chart. It does not update the width by solving individual cell interactions.

The main run used 6³ regions, 32 tiles across initially, time step 0.01. Starting rates had mean 0.85 and standard deviation 0.265. I read the final rate from log[N(T)/N(T−1)]/3, using only the total site counts.

| [Count history](history_20261226_141655_774210/) | T | Length ratio | Final rate from counts |
|---|---:|---:|---:|
| Λ = 3, mixed start | 3 | 19.174 | 0.999905 |
| Λ = 3, from rest | 3 | 12.656 | 0.999941 |
| Λ = 3, fast start | 3 | 26.385 | 1.000551 |
| Λ = 0.75, mixed | 6 | 24.743 | 0.500107 |
| Λ = 0, mixed | 3 | 2.890 | 0.205586 and falling |
| Λ = 3, no spatial force | 3 | 19.196 | 1.000004 |
| Λ = 3, additions blocked | 3 | 1.000 | 0 |
| Λ = 3, four tiles initially | 8 | 2,848.433 | 0.999985 |

With Λ = 3, the main end-window scatter of the local count rates over the last quarter was 0.00309. Starting with one tile gave 0.0908, despite almost the same final mean rate. Halving the step changed the main length ratio by 0.001. At Λ = 0 the last quarter gave 0.183, lower than the last full unit. The nonzero result comes from the initially expanding state.

The eight-unit test represented 5,111,777,336,721,680 sites as 216 integer widths. It shows repeated count growth without a two-level limit. It is not a quadrillion-site simulation. Nothing in these runs demonstrated a bounded implementation cost as a block gets larger. The rate also converges with the spatial force switched off, so it cannot be attributed to the four-link connectivity alone.

### 2. Does the additional volume act like space?

I built a diamond block whose 2×2 face tiles each carry three incoming and three outgoing links. Match tiles across a face, then close surplus ports on the larger side. Each decision needs the two block widths. The [293 topology checks](tiles_20261226_141619_279301/graphs.json) covered uniform controls, every two-size mask on a 2³ box and 32 further irregular graphs. All were connected with four distinct neighbours per site. The uniform cases reproduced the exact ordinary diamond adjacency.

The [11 explicit snapshots](transport_20261226_141749_349583/) used equal link weights. I measured the energy required to impose a unit phase change around the box in three independent directions, allowing every internal value to relax. The determinant gives a length independent of the count normalization. It agreed with the length from counting to within **1.01%**. Normalized directional conductances ranged from 0.9758 to 1.0144. A second measure, mean shortest-path hops, fell as much as 9.94% short of count scaling. This used 16 starting vertices per snapshot. At 657,840 sites, count length grew 8.63 times while mean hops grew 7.86 times.

Claude's new Averaging note (Free webs 2026-12-26) proposes using what a long wave measures as distance. These results support that choice in this separate construction. A static, relaxed response does not settle propagation during rapid births. Claude's raw four-dimensional action and its vacuum contribution were not tested here.

### 3. Can a wave actually cross the changing web?

The moving tests explicitly advanced the field and momentum on every active site using equal link coefficients, fixed in time. Each growing block receives a local quadratic interpolation and momentum correction. We used four material regions across, a common diagonal wave and the earlier continuous solution only for comparison. The larger sizes were follow-ups to failures. Each wave probe was sampled every quarter.

| Initial tiles per block side | Sites at last observation | Last time | Error at 0.25 | Error at 0.50 | Last error |
|---|---:|---:|---:|---:|---:|
| [2](moving_20261226_141919_701831/k2.json) | 294,224 | 1.25 | 25.80% | 25.84% | 20.54% |
| [3](moving_20261226_141919_701831/k3.json) | 486,304 | 1.00 | 13.89% | 11.91% | 13.47% |
| [5](isolate_20261226_142114_157317/mixed5.json) | 512,272 | 0.50 | 5.72% | 6.69% | 6.69% |
| [7](larger_20261226_142242_902213/mixed7.json) | 1,414,864 | 0.50 | 3.81% | **5.72%** | 5.72% |

**The 5% criterion failed.** The largest web began with 351,232 sites and underwent changes at 45 of 50 steps. Its mean momentum stayed within 1.1 × 10⁻¹⁵ of zero at the samples. No information-preserving inverse was constructed for this new remap. The previous transfer circuit does not automatically apply.

The [uniform three-tile test](isolate_20261226_142114_157317/uniform3.json) isolates the effect of the steps. Against the exact wave for its actual sequence of count jumps, the maximum sampled field error was 0.784%. Against smooth expansion it was 13.06%. This demonstrates how strongly the jumps themselves can affect the result in a uniform box. It does not apportion the mixed-case errors.

A [new control](stairs_20261226_142600_847624/) kept the nonuniform integer history but propagated the wave on a fixed, finer reference grid with the corresponding piecewise metric. At time 0.5, four regions across and seven tiles, it gave 4.53% error at 32 samples across and 4.46% at 48, close to the full web's 5.72%. With eight regions across, seven tiles and 32 samples, it gave 2.66%. With twelve regions, 32 tiles and 48 samples, it gave 1.26%. These norms cannot be subtracted to assign a unique rewiring error. The separate [regional solver](regional_20261226_141956_532851/) at 24³ regions and 128 tiles peaked at 2.61% through time 3. Both controls use effective coefficients in place of individual moving links.

## Decision

Keep the equal-volume count and tile interface as candidates. Drop the old global generation handoff in this model. The strongest next discriminator is to subdivide the decision regions while holding the initial microscopic pitch and probe fixed, and compare the same irregular jump history on both the explicit web and the fine reference grid. This should distinguish a timing limitation from an interface error. Whole-region updates, a supplied velocity law and clock, simultaneous face rewiring, extra memory for the classical remap and the physical origin of new capacity remain assumptions. No unrestricted microscopic de Sitter result is claimed.
