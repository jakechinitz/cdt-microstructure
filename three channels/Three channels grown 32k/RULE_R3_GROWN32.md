# Two independent r = 3 growth histories at N41 = 32,000

30 December 2026. Locked before growth. Both 16k results were known. Each had one mean hump, but drift disqualified both gravity estimates and one alternation reading was unavailable. Both branches continue regardless of those results. This tests a doubling in volume on two lineages. Each child remains correlated with its own parent.

## Protocol

Take both final checkpoints at measurement sweep 200,000 of ordinary3_Fresh16k01, including each sampler's exact random state. Keep the order and the 40 periodic layers. Use the same verified ordinary move engine with κ₀ = 2.20205311516, Δ = 0.326138328034, ε = 0.001. No replicas, exchange, shaping, filtering or special moves. Audit every 1,000 sweeps and store both profiles every four.

1. Raise the target by two units every two sweeps, starting at 16,002, for 16,000 sweeps. Hold the parent κ₄. One sweep takes 1.76 times the target in ordinary proposals, rounded to the nearest integer, reaching 56,320. Discard the ramp.
2. Discard 300,000 further sweeps at 32k. Repeat the parent's common volume-only calibration for the first 60,000. Every 1,000 sweeps through 59,000 add 0.0005 times the pooled mean N41 offset over the block, clipped to ±0.003. At 60,000 freeze the mean of the 20 applied settings over sweeps 40,001 through 60,000. Leave it fixed through the next 240,000 settling sweeps and all measurement.
3. Record 200,000 measurement sweeps. As at 16k, score only the last 100,000 at 200-sweep intervals from 100,200 to 200,000. Thus 400,000 sweeps at full size precede scoring, including 340,000 with the final volume setting. No extension, seed replacement or automatic promotion. Stop on integrity faults.

## Marks carried over from the flat pair

Each branch must pass all three. No pooling to rescue a branch.

* One connected interval above the midrange of the mean periodic vertex profile after centering each frame on its busiest layer by vertex count.
* Revised Rule 71 L ≤ 0.135 without veto. Flag L ≥ 0.165. Missing or ambiguous readings are unresolved.
* Corrected J.11 ratio R = 0.0765030989268947… × s0t^(4/3) / k1 in [0.80, 1.25]. Keep the fitted cosine width w in [2.5, 10.19], relative RMS ≤ 0.05, positive stiffness, required correction and the inherited three-error half-window checks on s0t, k1 and xi. Excluded gravity fits give no gravity verdict. Report individual uncertainties and any eligible pooled estimate.

Report mean target offsets, eight consecutive thin layers at the 5% threshold in at least 95% of frames, width and peak drifts and agreement between starts separately. Unsettled or inconsistent branches cannot support an equilibrium claim. These short-window errors may understate long memory.

As a separate size diagnostic compare mean full width at half maximum to its own 16k parent. A fourth-root law predicts a factor 2^(1/4) ≈ 1.189, roughly 9.53 and 9.31 layers given 8.01 and 7.83. This is distinct from w. Two related sizes alone cannot establish de Sitter scaling.
