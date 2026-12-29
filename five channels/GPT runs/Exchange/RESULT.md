# Replica exchange and independent starts for r = 5
28 December 2026. Offline preparation for a mixing experiment. No live chain was stopped, edited, extended or queued. No new production chain was started. This build passed offline engineering checks. The effect on relaxation and effective samples per hour is unknown.

## What stays fixed

The target uses the H geometry-only triangulation, the seven H moves, topology S³ × S¹, period 80, strictness 2, causal filters, beta one, and the gate off. The intended fixed-coupling action is

    S = −(κ₀ + 6Δ) N₀ + κ₄(N₄₁ + N₃₂) + Δ N₄₁ + 0.001 (N₄₁ − 64000)².

κ₀ = 3.4215623928143537 and Δ = 0.5849849021308499. The target has no extra stuttering or smoothness term. The four-slot experiment uses one unbiased slot and three helpers. Only zero-based slot 2 gives direct target measurements. The four slots do not provide four independent runs.

Two sampling decisions matter for comparison with the current adaptive runs. κ₄ is held at 1.0201344462762552, the pooled 100k–150k mean from their 1,000 saved measurements. Each block uses exactly 450,560 attempted updates, four times the initial fresh N₄. This removes continued volume feedback and the state-dependent number of steps from the block proposal. κ₄ multiplies a fluctuating count, so equivalence to the adaptive histories is unproven. Compare against the supplied ordinary control at the identical fixed settings and check volume stability first. Keep the adaptive runs and their scheduled decisions separate.

## Independent initial data

fresh.py starts from the boundary of a four-dimensional box. It triangulates each boundary cube by ordered staircases, subdivides to 304 spatial tetrahedra, and takes a periodic product with 80 time intervals. Each interval has its own consistent vertex order. Each layer has 32 spatial stellar subdivisions with both incident four-simplices replaced. The N₄₁ profile is 800 per layer with no imposed hump. These are deliberately uniform starts with a repeated spatial scaffold. They are independent of the old files and differ combinatorially from one another, with no claim of equilibrium or random sampling of all starts.

| File | Box | N₀ | N₄₁ | N₃₂ | Largest order |
|---|---|---:|---:|---:|---:|
| fresh8171.json | 1 × 2 × 2 × 2 | 8,560 | 64,000 | 48,640 | 308 |
| fresh3299.json | 1 × 1 × 2 × 3 | 9,040 | 64,000 | 48,640 | 341 |

Both reproduced byte for byte from integers. The original H audits in audit8171.txt and audit3299.txt found connected simplicial gluings, zero Euler characteristic, zero link failures and zero slice defects. Initial slot order is fresh8171, C40 pilot, fresh3299, C15 pilot.

## Why the target weight is preserved

Let q be a bounded-use local alternation diagnostic from exchange_math.py. It uses the strongest cyclic eight-layer alternating contrast of log maximum vertex order, detrended and tapered by vertex population. It differs from the official Rule 71 statistics. Set B_i(x) = λ_i [min(q(x),0.25) − 0.125] with λ = (−32,−16,0,16). These are algorithm settings. Helpers deliberately sample different distributions.

Given the reversibility of the existing local H kernel K on geometries at fixed couplings, its fixed power K^450560 is reversible for the same π. Accept its endpoint y from x with probability min(1,exp[B_i(y)−B_i(x)]). A rejection restores the input geometry, leaving the random stream advanced. Exchange the whole geometries at adjacent slots i and j with probability

    min(1, exp[B_i(y) + B_j(x) − B_i(x) − B_j(y)]).

The π factors cancel. Each substep preserves the joint product of π exp(B_i) after normalization. Alternating disjoint schedules preserve it too. Slot 2 has B = 0 exactly. This argument assumes the original local sampler has the intended detailed balance. It makes no guarantee about communication between regions of configuration space.

## Validation and a trap

- validation.json records the checked build, original source hashes via exchange2.dll.json, and the separate checks directory. Only bridge2.cpp and exchange2.dll are current. The earlier bridge lost the sampling order of vertices when reloading. Those files are preserved.
- Exact enumeration of all 256 joint states in an asymmetric toy problem gave zero target marginal error and worst two-schedule stationarity residual 2.78 × 10⁻¹⁷. Reversing the swap sign or omitting helper correction gave errors above 0.10.
- All four recorded starts reproduced their first two measured sweeps at their recorded initial parameters, matching 80 profile entries, N₀, N₄₁, N₃₂ and largest order. All seven moves accepted in each replay. Forced rollback restored every serialized geometry array and advanced randomness. Restart after one sweep reproduced the next full state and RNG.
- The full-size exchange code passed 360 conditional swap checks spanning all 24 assignments. The four-web checkpoint reloaded exactly and matched 100 subsequent exchange schedules on frozen geometries. These checks do not establish throughput or stability during live threaded production.
- frozen_check.py held one frame per chain at 150k fixed through 2,000 exchange rounds. The four histories made 51, 54, 29 and 80 round trips, with zero within-web changes. A busy swap log can mask total failure to relax.

## First live test when authorized

Start with a short engineering check after all four slots are free. No automatic launch. From this directory, an example matched pair of commands to run sequentially is

    python driver.py Xpilot01 250
    python driver.py Opilot01 250 --control

These are 1,000 reference sweeps per slot per test, for operational checks only. The driver checks active H workers, build signatures and start hashes. Outputs are in C:/cdt_phase_test/exchange5_Xpilot01 and exchange5_Opilot01. Checkpoints every 100 epochs and at the end include four arrays, audit, hashes and stream states. A STOP file in that run directory requests a checkpoint at the next epoch. For continuation use a fresh name and an absolute final epoch, for example

    python driver.py Xpilot02 500 --resume C:/cdt_phase_test/exchange5_Xpilot01/block_00000250
    python monitor.py C:/cdt_phase_test/exchange5_Xpilot01

Check N₄₁ drift, geometry audits, accepted blocks and swaps. Track each original web across slots. The monitor counts excursions between q ≤ 0.10 and q ≥ 0.16 as an exploratory warning about memory. These are not phase thresholds. For a substantive comparison require repeated within-web changes, loss of dependence on initial geometry and better effective samples per wall hour in the unbiased measurements versus all four ordinary controls. A rapid change in the target slot alone is inconclusive. Track persistent peaks by walker and check temporal alignment before applying a multi-frame local statistic to swapped output. Equilibrium and de Sitter scaling remain separate questions.
