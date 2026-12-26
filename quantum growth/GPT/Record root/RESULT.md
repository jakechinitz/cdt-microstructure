# What does a minimal past select?

26 December 2026 · [Derivation](DERIVATION.md) · [Checks and scripts](RUN.md) · [Original tests](PLAN.md) · [Energy test](ENERGY_PLAN.md)

**The record condition alone selects neither a large starting volume nor a phase between neighbouring volumes.** There is a useful way forward. Under an extra energy condition the same operator admits two opposite directions, with no expansion rate in the preparation step. In a small exact evolution they can separate so strongly that the average volume describes almost none of the outcomes.

## 1. A direct counterexample to phase selection

The paper identifies a beginning by the absence of a recorded predecessor. P.9 explicitly allows multiple minimal elements and leaves gravitational entropy open. Section 3.3 leaves the cosmological initial state open. A minimal past can be attached to different present geometries. It does not require zero information in the present.

I took a single real amplitude envelope and a blank history. I used it once with every amplitude positive and once with signs alternating between adjacent volumes. Every probability of measuring a specified present geometry was identical. Both preparations had exactly zero initial volume current. The subsequent dynamics used the same Hamiltonian, so this was a physical phase change in a fixed basis.

| Two stacks, same initial mean 22.77 | Positive signs | Alternating signs |
|---|---:|---:|
| Mean volume factor at gt=1, q/g=−1.98 | 4.537 | 1.001 |
| Mean volume factor at gt=1, q/g=−1.70 | 4.580 | 1.274 |

These are finite-time ratios. The two preparations have **different conserved energies**, so a boundary energy condition could distinguish them. Changing the sign convention for both the state and the hopping would give identical physics and is not this test.

Claude's Start phase note is right that positive amplitudes can grow. The [previous large-density argument](../Three%20dimensional%20growth/LIMIT.md) selected the alternating branch for one particular law. It did not exclude growth on other branches. A positive Euclidean sum could prepare a positive packet if supplied with a suitable boundary domain, continuation and identification of basis. Positivity of Q.11b alone does not provide those choices or ensure a smooth packet. The equal-strength model also gives an explicit finite-size correction to the proposed acceleration equation, detailed in the derivation.

## 2. Does minimizing temporary activity supply a large start?

I used the opening matrix from the [port construction](../Port%20returns/RESULT.md). Minimizing the temporary excitation is an additional boundary hypothesis. A virtual flag cleared before export is not a durable past record.

| Graph | Cutoff on extras | Mean volume minimizing total activity | Mean volume minimizing activity per port |
|---|---:|---:|---:|
| 27 periodic regions | 6 → 10 | 27.72 → 27.73 | 30.72 → 33.73 |
| 14 periodic regions | 10 → 18 | 14.38 → 14.38 | 20.43 → 26.80 |
| Two stacks | 32 → 448 | 2.97 → 2.97 | 22.77 → 395.07 |

Both variational rules select alternating signs in the model's fixed convention. Exact cancellation of every opening is impossible for a nonzero normalizable state. Minimizing the total settles near the bottom in the tests. Minimizing per port can approach zero only by sending mean size to infinity on a fixed base graph. This second rule naturally approaches the earlier expansion criterion but cannot select a finite starting scale. The phase test above uses the absolute values of the per-port optimizer at cutoff 32, then lifts that cutoff to 160 and 256 for evolution.

## 3. A different route through the energy condition

I tested whether the boundary can have little RMS generator mismatch per unit. This is a new hypothesis on the reduced generator, motivated by the question of a gravitational constraint. The paper has not identified this generator with its physical Hamiltonian constraint. An exact zero-energy eigenstate of this time evolution would be stationary.

Start with two neighbouring stacks, 98 total units and a smooth distribution of how they share them. No relative phases between different totals exist at this stage. Apply a real function of the unchanged Hamiltonian that weights energies near zero and then evolve reversibly. The filter prefers neither temporal direction. It supplies an extra boundary prescription and does not derive the initial size or smoothness.

![The initially prepared and final volume distributions](directions.png)

At r=−q/(2g)=0.85 the filtered starting mean was 99.09. After one time unit it was 150.47. The distribution had peaks around **42 and 247**. Only **0.26%** of probability lay between 130 and 170. About half lay below 70 and half above 130. Raising the cutoff from 408 to 498 extras changed the mean growth factor from 1.51815 to 1.51852. The separation persisted when the filter width was changed. The cuts below 70 and above 130 are descriptive, chosen after seeing the result.

I also decomposed the initial state by the sign of a collective phase observable and propagated the components separately. At r=0.85 the outward component led almost entirely to the larger-volume bin, and the inward one to the smaller bin. The absolute cross term between them in each bin was below 0.000007. This tests interference for these coarse histories. It does not construct an irreversible record or select a realized outcome.

**At the original r=0.99 this separation failed at the tested size and time.** The distribution remained single-peaked. The two directions had an absolute cross term of about 0.070 in the larger bin. Calling them two independent classical alternatives there would be misleading. The filtered state's RMS energy per volume was still 0.050, larger than the remaining distance 0.020 to the kinetic edge.

## 4. Why the split matters

For a large smooth packet whose neighbouring shifts agree and whose RMS energy divided by volume goes to zero, the [conditional argument](DERIVATION.md) gives two phase directions with cos p=−r. One has increasing volume and the other decreasing volume. In the large-density limit at fixed times the respective volume ratios are

    exp(+2√(1−r²) gt)    and    exp(−2√(1−r²) gt).

A time-reversal-symmetric preparation gives equal weights. Its limiting mean is a cosh, while the individual volumes separate. This provides a mechanism for obtaining an expanding branch without writing an expansion profile into the transition rule. It also shows the danger of using only the mean as a de Sitter test.

The conditions are stronger than minimal records. The numerical filter is a candidate way of approximating them, with a finite success and a finite failure. No theorem here says that this filter automatically satisfies them at all sizes. A low gradient state at one exact volume alone fails the phase test. Projecting onto a single starting volume **after** filtering would destroy the cross-volume coherence again.

## 5. One exported bit can change the prediction

I used a separate [record test](RECORD_PLAN.md) after the two directions turned up. Suppose the first permanent record says only whether V exceeds the input shell of 98. How well could that one bit distinguish the two separately prepared phase directions? And how much does retaining it at τ=0.5 change the final distribution at τ=1 for the original coherent state?

| Setting | Direction accuracy initially | At 0.5 | At 1 | Final distribution change if copied at 0.5 |
|---|---:|---:|---:|---:|
| Original r=0.99 | 50% | 75.73% | 83.72% | 22.13% |
| Comparison r=0.85 | 50% | 99.946% | 99.996% | 0.60% |

Accuracy assumes equal priors for the two nonzero diagnostic sectors. The two inputs are conjugates, so even a complete configuration readout starts at chance. At half time the full two-stack configuration gives 76.57% for r=0.99. The extra detail buys less than one percentage point.

The disturbance column uses the full state including the zero sector. It is total variation distance, the largest change in probability for any set of final volumes. It is **not a percentage increase in mean volume**. The two cutoffs, 360 and 498, agree on both distances within 0.000002. The imposed bit is a global diagnostic with a chosen threshold and time. A local complete vertex may export different data. These are model time units with no assumption about the duration of a physical renewal.

## Decision

The most discriminating missing datum is the **first physical record**. Does the actual complete-vertex export distinguish the two volume directions, distinguish volume itself before those directions separate, or carry neither? Those are different quantum histories. It would be circular to discard the contracting component by hand and then announce expansion. The priority is to compute the overlap of the exported states for those alternatives, holding the geometry operator fixed.

This work does not establish de Sitter spacetime, the cosmological boundary measure, an origin of the initial capacity, or a preferred arrow of expansion. No paper or earlier run was changed.
