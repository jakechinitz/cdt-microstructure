# One event at a time

26 December 2026 · [Plan](PLAN.md) · [Added controls](CONTROLS.md) · [Geometry catalogue](main.csv) · [Evolution results](quantum_8_150300_940701/results.json) · [Reproduction](REPRODUCE.md)

**Two directions can cross one event at a time if the two side events are allowed to exist before their common corner.** The finite layers tested here create temporary spatial volume. The calculated mean and spread show no sustained expansion. This small calculation provides a test of a proposed operator. It does not establish the physical clock, the full measure over histories, a continuum limit or de Sitter emergence.

![Evolution, slice geometry, phase response and crossing](summary.png)

## The missing intermediate state

Claude's multi.py fills the entire product of local coordinate ranges. At one anchor the extra count is ∏(1+h_f) − 1. Switching on two different directions in succession takes the count from 0 to 1 to 3. An operator that only permits one new event cannot make the second jump, regardless of its weight. Increasing a single pile preserves one-event moves but cannot start a second direction there.

I tested a minimal extension. Keep a subset of addresses that contains all predecessors of every included address. Removals reverse additions. For distinct directions f and g the path of extra addresses is

    empty → {f} → {f,g} → {f,g,f+g}.

The letters here denote unit vectors. Before the corner exists the two side events each split an original arrow. The two arrows to the common corner are absent. Each step changes one vertex, and may change several links. Both orders of reaching the same intermediate web contribute to one amplitude. This extension to the product rule is a new assumption.

- **Geometry.** All six choices of two directions passed at R=3.4 and 4.0. No failed signature, bad internal wall, missing tested arrow or port overflow. The [cost](corner.csv) is 1.13334153541 in every case. Three side events with all corners absent had one failed Euclidean piece for directions 012. Four had four. These failures concern one triangulation. The three-family completion remains open.
- **Quantum test.** One marked anchor with four possible directions and at most two active families has 17 states and 22 reversible edges with the intermediate states. The [crossing calculation](bridge.csv) uses Claude's provisional 1.98 for the completed corner, with rotated copies assigned that same cost. I did not independently certify his final filling or its uniqueness. The probability of being in any completed crossing reaches 69.71% in 0 ≤ τ ≤ π from the empty state at κ=0.0459. The peak is 69.95% for zero completed cost and 58.99% at 9.90. Allowing doubled single-family piles at cost 6.15 reduces the baseline peak to 52.19%. These are sampled maxima, not branching probabilities per tick.
- **Three-family switch.** [Product-only controls](checks_150307_278358/crossings.csv) confirm that enabling a third family has no effect from empty for strict one-event moves. If the elementary step instead increments a whole family, hypothetical triple states are heavily occupied. At zero triple cost and pair cost 1.98 the peak triple probability reaches 96.61% over 0 ≤ τ ≤ 4π. That test admits unverified geometry and multi-event jumps. It is excluded from the main calculation.

## Exact finite evolution

Each marked subset S of a 2 × 2 × 2 box in one family sheet is a basis state. The sheet spans three lattice coordinates in spacetime. A subset describes a finite four-dimensional history patch. Its eight sites are not eight simultaneous spatial cells. Translated placements count separately relative to the fixed boundary. A symmetric equal-amplitude sum over them carries normalization factors. Different routes to the same subset interfere. There is no independent register recording the order.

    H = −g A + diag(κ C(S) + λ n(S))
    ψ(τ) = exp(−i H τ) ψ(0)

A is the symmetric adjacency for one allowed flip, C is the interior sum of area times deficit, n counts extra events. I used g=1 and ħ=1. The relative scales κ/g, phase convention and use of a Euclidean cost as a real diagonal generator are assumptions. I used Claude's two candidate numbers unchanged. λ is a probe per event, with no identification to a measured cosmological constant. The external parameter τ runs on the graph of patches. Its relation to proper time has yet to be established. There is no prescribed Hubble rate, scale-factor law, swap penalty or fitted kinetic term.

A phase exp[iκ(C(new)−C(old))] multiplying the hop alone would telescope and amount to a diagonal change of basis. This is why I gave the cost a duration in H. The exponential includes every walk in this finite graph with the continuous-time expansion coefficients. That is a particular realization of many pasts.

All 256 subsets passed, giving 1,024 reversible edges. I checked 1,390,344 simplex instances across nonempty subsets using Claude's endb.py and cost2.py, including their path ties and mirror-end conventions. I checked signatures, the port cap, local arrow coverage and wall multiplicity near inserted events. The empty background has zero cost by convention. The cost ranges from −0.40683 to 1.61500. The largest absolute cost change is 1.07099, larger than the 0.67 observed on the earlier random walks. All 19 wider-window costs agree within 9.7 × 10⁻¹⁴. There is no sum over alternative triangulations for fixed subsets.

The [32 runs](quantum_8_150300_940701/results.json) include empty, one seed, full, and an equal coherent initial state, each for four strengths on the full and connected graphs. Maximum norm-squared and energy errors were 1.16 × 10⁻¹⁴ and 3.56 × 10⁻¹⁴. Direct diagonalization is exact for the chosen matrix up to floating point. The statistics below start empty at κ=0.0459 and λ=0.

| τ | Mean added events | SD | Mean added spatial volume at web time 2.5 | SD |
|---|---:|---:|---:|---:|
| π/4 | 3.99994 | 1.41426 | 1.06991 | 0.36149 |
| π/2 | 7.99985 | 0.01865 | 1.93347 | 0.00357 |
| π | 0.00012 | 0.01605 | 0.000034 | 0.00437 |

With κ=λ=0, commuting flips give mean M sin²(gτ) and variance M sin²(gτ) cos²(gτ) exactly for M available sites. Over four cycles the largest sampled change in the mean from turning on the cost was 0.00198 events or less at 0.0459 and 0.00553 or less at 0.0768. A stress test at 1 reached 0.765. Restricting to connected subsets leaves 168 states and 528 edges. Its mean at π is 1.72329, against 1.72318 without curvature. The change in which moves exist matters much more here.

## Measuring spatial volume

Web time t is Claude's longest-path clock interpolated linearly in each simplex. At each half-integer cut I computed the induced spatial three-volume, subtracting the signed projection onto the flat spatial coordinates of the same cut. Original coordinates project to u·n and added events use the midpoint of the split arrow. This reference equals the flat volume for a fixed exterior with degree-one projection. Only excess volume is finite on an infinite background. The normalization is one flat event per unit tick, 3|det E| = 3.07920 in these length units.

For a simplex with Euclidean Gram matrix G and four clock differences d, the section volume density is sqrt(det(G) dᵀG⁻¹d)/24 times the probability density of the linear clock under uniform barycentric coordinates. The latter is a normalized cubic B-spline of its five tick values. The reference uses the oriented determinant in projected space and t with the same spline. Subtracting 2ddᵀ/9 changes the metric to Lorentzian and preserves the induced metric on each cut. The coarea numerators agreed within 5.8 × 10⁻¹⁵. I used 68 nonempty representatives under coordinate permutations and translations, restored the tick offset for every translation and compared 19 direct wider-window calculations. Maximum profile difference was 3.2 × 10⁻¹⁵. No changed simplex touched an outer wall in these checks.

A single insertion has a maximum sampled excess of 0.28875 and the full box reaches 1.93350. Every [profile](checks_150307_278358/volumes.csv) returns to zero by the sampled cut at 8.5. The piecewise interpolation spreads the response to cuts before the first inserted event too. This is a whole-history geometric measurement. It does not establish causal propagation. Any probability distribution on these 256 histories has zero excess on the common late cuts. Adjusting their phase cannot change this fact.

[Direct arrow counts](cut_profiles.csv) give an independent result. Sweeping a cut past an event changes the number of crossing arrows by out-degree minus in-degree. Original interior events balance. On a new event the vertical pair cancels, leaving only its lateral connections. Each such arrow contributes across its own cut. The full box adds 3, 6, 3 then zero. An isolated event adds no crossing arrows despite its geometric volume. Every finite patch with balanced external attachments returns to the original late channel count. A persistent change must alter a future boundary or have continued support. This statement alone does not constrain every possible metric.

## What the kinetic test says

Normalize the uniform sum over each count n. If N_n states have count n and E_n edges connect them to count n+1, the exact projected strength is

    J_n = g E_n / √(N_n N_(n+1))
        = g √(mean additions at n × mean removals at n+1).

This gives a microscopic condition to test in a larger model. The full box gives g√((n+1)(M−n)), peaking at 4.472 and falling to 2.828. The band expands as −2J cos p ≈ −2J + J p². In a slowly varying one-coordinate approximation that would give a velocity term proportional to 1/J. The desired inverse-volume dependence would require a coefficient of p² proportional to volume. The finite box lacks that dependence. The equal-count subspace also leaks when the cost varies by shape. Maximum lost probability from empty at 0.0459 is 0.000413 over four cycles.

I also used measured volume directly. Twist each configuration by exp(ip V(S)) at web slice 2.5. For amplitudes uniform within count sectors the quadratic response on a link between sectors, per product of real sector amplitudes, is J_n times the edge average of (ΔV)². It rises from 0.211 to 0.315 and falls to 0.081 as mean excess volume increases. See [stiffness](stiffness.csv). This is a test on that family of states. It cannot exclude a different long-time effective action after eliminating other shapes.

## Controls and decision

- The [straight strip](strip.csv) of four places and the four-place square reach 3.99979 and 3.99989 at π/2. The eight-place box reaches 7.99985. All return near zero at π. This cycle provides no evidence of three-dimensional expansion. Two small cutoffs show saturation at their own size.
- With λ=0.01 the box reaches 7.99961 at π/2. With λ=1 it reaches 6.18191. Neither probe leaves late spatial volume. See [controls](checks_150307_278358/controls.csv).
- Reversing the hopping sign is a basis change by (−1)^n. It cannot change these probabilities from a single configuration. Reversing curvature alone at λ=0 also preserves them by complex conjugation and that same transformation. At λ=0.01 flipping curvature changes the full distribution by at most 0.00189 in sampled total variation. A physical sign test needs an observable and phase reference that break this equivalence.
- The next discriminating build should connect two genuinely different future cuts. Require that an added channel can continue into a new region with its own allowed moves. Count the independent additions and removals per physical volume there, before imposing a regional kinetic law. The two-arm intermediate state supplies a candidate local move. Its compatibility with an extended crossing still needs testing.

All source papers, previous runs and Claude's files were left alone.
