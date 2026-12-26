# What the four ports carried

26 December 2026. [Traffic plan](PLAN.md) and [additional checks](HOLDOUT.md).

**Decision.** The earlier order-four wave operator is too wide for one exchange in the assigned variables. A different scalar solver passed the long-wave target with four actual neighbours per site, fixed geometric tables for each stage, and extra exchanges to split. It is a candidate effective rule on the repeated pattern. Its native clock and storage costs remain open.

![Pulse convergence and traffic](ports_20261226_115556.png)

## What changed

Keep the gravity run, its mean scale and its four split times, 0.35, 0.53, 0.75 and 1.03. Repeat the three-parent pattern over the periodic box and vary the spatial sampling. Width counts parent pairs along one primitive direction. There is no new cosmology run. Increasing width here changes resolution and the number of origins, with the previous timing imposed. Only a passive scalar feels the mean expansion. There is no local metric backreaction.

At each stage solve three static boundary-value problems on the repeated tile. Start with the earlier four-link graph. Correct the count-based positions by periodic offsets so that every point is the weighted average of its four neighbours, including the correct wrapping vectors. These harmonic coordinates give zero force on a linear field. Calibrate the conductances to give the unit long-wave tensor in the reference Cartesian frame. In symbols, for corrected edge vectors r and conductances w set

    D = 4 Σ_edges w r rᵀ / Σ_sites mass = I.

Offsets minimize the gradient energy so the derivative of D with respect to log w on one edge is its own summand. A small linear solve updates the weights. The initial two-class calibration and the final tensor correction use no measured wave or de Sitter curve. Matching the limiting speed is an imposed calibration. Neither the speed itself nor the weights are predictions. This needs a precomputed template per stage. An irregular front might need a nonlocal solve. Interpreting harmonic positions as physical positions merits a separate test against the gravity metric.

Between splits, apply the nearest-neighbour weighted graph Laplacian and the staggered update for the scalar and its momentum. The two half kicks at a common time use the same transmitted field values. One real word per outgoing port suffices per force evaluation. At a split use the old owner's value plus a slope times the change in harmonic position, separately for field and momentum. Estimate the slope by fitting differences along all nonbacktracking walks of lengths one through four. The old geometry fixes the inverse of a three-by-three matrix per site.

## Exact communication accounting for the new algorithm

One round allows one real word per directed port. Each direction is available simultaneously. Each node can do local arithmetic and temporarily buffer messages. The old graph sends one value on each port. For the next three hops a directed message contains the sum and three displacement moments for its subtree. The receiver translates the moments by the edge vector. Remove the returning branch before forwarding. This costs 1 + 3×4 = 13 rounds per field, 26 for field and momentum. Walk multiplicities are included by design.

On the new graph, the two surviving owners of a split parent exchange their eight numbers each in eight full-duplex rounds. Then send the joint 16 numbers down a tree within that parent, one per round on each branch. Depth d costs 15+d further rounds. Measured depths 6, 7, 8 and 12 give **55, 56, 57 and 61 rounds**. The explicit message calculation and the matrix transfer agree to relative error below 9e-14 on random real input. These are floating-point operations on classical data. Reversibility and microscopic quantum gates have not been established.

| Width 45, single real input | Propagation rounds | Split rounds |
|---|---:|---:|
| Before first split | 294 | 55 |
| First front | 124 | 56 |
| Second front | 163 | 57 |
| Third front | 219 | 61 |
| Fully split | 21 | 0 |
| Total | 821 | 229 |

The baseline numerical allowance was 1,050 exchanges, one per step at dt = 0.001. Keeping all those steps would require 1,284 rounds including five initial force evaluations. I used 816 propagation steps instead, with dt between 0.001 and 0.001464, plus the five evaluations and 229 split rounds. The total is 1,050. This is an algorithmic budget. Splitting pauses simulated evolution while communication runs. There is no demonstration that a physical tick allows that pause. The graph changes, weights and schedule are supplied. Buffers, local arithmetic, the expanded graph and precomputed geometry are outside the message count. Local arithmetic and stored fields use double precision even for 16-bit transmissions. No 16-bit microscopic channel is assumed in the paper on the basis of this test.

## Wave tests and failures

The long-wave target was final spatial field error below 5%, measured as weighted RMS difference divided by the continuum amplitude RMS. Six initial directions passed at width 30. Expanding to all 13 sign-inequivalent nonzero vectors in {−1,0,1}³ exposed three failures there, worst 6.43%. With the original time spacing, width 45 reached 2.62% worst final and width 60 reached 1.51%. With the 1,050-round schedule at width 45, all 13 passed, worst final 2.63% and peak 2.68%. This test uses the periodic phase reduction, full precision, and the same temporal integrator for the continuum oscillator. Its complex mode represents two real experiments.

An independent real-valued calculation ran actual messages on the quotient retaining the whole x axis and one repeated period across the other axes. This reduction is exact for a transversely uniform input and the periodic schedule. A separate high-accuracy continuum time integrator supplied the comparison. Axial long wave final error was 0.413% with 32-bit messages and 0.816% with 16-bit messages. Quantization applies to transmitted values and moments. The pulse is a plane packet localized in one coordinate, with a Gaussian Fourier envelope, 50 harmonics, no zero mode, and zero initial velocity. Pulse errors use initial continuum RMS. Its width is the Gaussian standard deviation as a fraction of the box period.

| Width 45, 16-bit messages | Peak sampled error | Final error |
|---|---:|---:|
| Long wave | 0.89% | 0.82% |
| Pulse 0.085 | 1.57% | 1.54% |
| Pulse 0.045 | 8.94% | 6.42% |
| Pulse 0.025 | 27.48% | 15.15% |

The narrower tests failed at width 45 even with 32-bit messages. For the narrowest pulse, final errors at 60, 90, 135 and 180 fell to 12.78%, 8.37%, 4.19% and 2.42%. At width 180 the peak fell to 3.19%. Width 180 uses 4,200 rounds. The 5% pulse comparison is exploratory. There is no full width-180 cubical gravity calculation here.

**Remaining numerical risk.** One second-split interpolation coefficient has magnitude 21.98 and the largest absolute row sum is 111.25. A singular-value cutoff of 5% left the largest coefficient unchanged, so I retained the original slope rule. A worst-case disturbance or high-frequency noise can be amplified strongly. The measured smooth signals do not bound that risk.

## What was eliminated

- In the original order-four orthogonal basis, the 189-split stage has 3,654 independent real input combinations across one slab cut for 378 channels in a direction. Linear communication requires at least ten rounds on that assignment, even before routing delay. Relative rank tolerance is implemented as an absolute 1e-10 threshold. The sampled longest dependency there is 21 hops. At the next stage one shortest-path multicast tree schedule needs 1,254 rounds. This is an upper bound for that schedule. The rank argument concerns the stated coefficient placement and linear model. It does not rule out changing representation. The completed chart has a simple four-link site basis. Use traffic_20261226_114144_522500 only. The earlier traffic check failed to reset a distance entry and was discarded.
- Simply dropping the filter order to two or three yielded final long-wave errors of 77.9% and 8.23% on the nine-wide control. Direct unregularized harmonic interpolation was ill conditioned. Setting local masses from corrected edge lengths drove the stable step below the attempted step and that run diverged. The successful method keeps the original quadrature masses and changes conductances and transfer.
- The tests do not demonstrate that microscopic information grows spontaneously or that de Sitter comes from the history sum. The calibrated classical scalar rule is the result to keep. The most important next test is a changing, nonperiodic front with the same ports and no global recalibration, including localized noise at a split.

## Reproduction

Extract with sibling directories intact. Use Python 3.13 with the pinned dependencies in Adaptive diamond/requirements.txt, from Port budget. All commands use timestamped outputs. Run python -B verify.py for the main tests, python -B hold.py for all directions at three resolutions, python -B resolve.py 60 90 135 180 for sharper pulses, and python -B ports.py 4 2 for the old traffic audit. The full metric trajectory is read from the sibling Local split folder. The figure script reads the archived comparison.

[Budgeted directions](check_20261226_115414_476086/directions.json) · [Messages and conditioning](check_20261226_115414_476086/dispatch.json) · [16-bit axial test](check_20261226_115414_476086/False_0.085_16.json) · [Narrow pulse at width 45](check_20261226_115414_476086/True_0.025_16.json) · [Width 180](resolve_20261226_115515_422366/n180_0.025.json)
