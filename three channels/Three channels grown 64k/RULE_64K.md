# Does sustained alternation increase from 32k to 64k?

Authorized 31 December 2026 for two paths after the four 32k follow-ups finish and score. This adopts the draft from Three channels 64k draft. The effect thresholds are descriptive warnings. Earlier 32k results and partial follow-up results were known. No automatic promotion.

## Two lineages and one paired comparison

Continue both original flat-start lineages, 312558 and 332639. Use the two checkpoints in C:/cdt_phase_test/ordinary3_Grown32k01/measurement/block_00200000, preserving packed ordering, vertex keys and each original random stream. The verified manifest SHA-256 is 2c70bc4524c78d2fa4740b2a5fdc1d0406d6bf405bd75d5aa4e5e7887b9b1b43. Match the original per-file hashes in that manifest. No H ancestor, sibling substitution, new seed or selection by score.

The 32k comparator is the full 200k measurement on **each original parent**. The four paths of ordinary3_Opposite32k01 forked at 180k. They are a separate study of persistence within 32k. Keep its locked result intact. Do not average the four forks into the reference or choose a child based on their scores.

## Proposed run conditions

* Use the [three-channel postulate](../Three%20channels%2064k%20draft/POSTULATE.md), period 40 and the [accelerated ordinary engine](../R3%20collective%20moves/RESULTS.md), test2.dll through fast.py, collective and exchange moves disabled. Keep κ₀ = 2.20205311516, Δ = 0.326138328034, ε = 0.001. Preserve original move probabilities, acceptance tests and random stream semantics. One sweep is the nearest integer to 1.76 times the current target, reaching 112,640 ordinary proposals.
* The engine has matched ordinary replay at 32k. Before production require exact reference versus fast checks at both 32k and 64k under the actual launcher. Require matching packed arrays, streams, profiles and move counters, valid capacity limits, checkpoint/restart identity, successful full geometry audits and sufficient storage. Verify with a synthetic 40-layer product at 64k and repeat on both actual paths at the end of growth before settling. Discard all test transitions. Keep production random states unchanged.
* Grow by +2 every two sweeps for 32,000 sweeps, holding the common final parent κ₄ = 0.9270718249999998. Discard growth. Settle for 600,000 sweeps at target. In the first 60,000 use the original volume-only method. Every 1,000 through 59,000 add 0.0005 times the mean N41 offset over both paths and the last block, clipping the increment to ±0.003. Freeze one common mean of the twenty applied values in sweeps 40,001–60,000. No subsequent feedback. Longer settling is a precaution for slow memory, never a presumption that the starts were forgotten.
* Record 200,000 measurement sweeps per child. No extension or automatic increase. Save profiles every four, audit and checkpoint every 1,000. Verify hashes, target, proposal counts, streams, cadence and geometry as in the parent protocol. Stop on integrity failure. Report all offsets. Preserve the separate 32k shape and gravity checks. Also report the paired comparison for settled sweeps 300,001–500,000 at 64k, matching the age of the 32k measurement. That earlier window cannot replace the primary one.

## Marks frozen before any 64k data

Use [the 32k block classifier](../Three%20channels%20opposite%2032k/analysis32.py) unchanged. For both sizes reset the measurement clock to zero, take frames 200,400,…,200000, and make ten disjoint 20,000-sweep blocks. Revised Rule 71 gives low for L ≤ 0.135 without veto, high for L ≥ 0.165 with shuffle fraction ≤ 0.10, between for other measurable scores, unresolved if unscorable. Keep L, U, U2, veto, shuffle fraction and layer location. A veto does not remove a high reading. Show all ten readings and both disjoint 100k scores.

For each parent–child pair compare these three quantities. Positive differences refer to more stuttering in the child.

| Question | Statistic | Warning per lineage |
|---|---|---|
| More frequent? | High blocks out of ten | At least two more high blocks, a 20 percentage point increase |
| Stronger? | Median signed L across ten blocks | Increase of at least 0.030, the width of the existing grey band |
| Longer lasting? | Longest uninterrupted sequence of high blocks | At least two high blocks in a row at 64k and a longest observed run at least two blocks longer than at 32k |

Also report maximum L, number of distinct high episodes, a count of runs of at least two highs, and high-to-low returns with two consecutive lows. Count only adjacent high blocks for the duration measure. Between and vetoed non-high blocks interrupt confirmation. Flag episodes touching either edge of the record as censored. Durations refer to observed block spans in sampler sweeps. They do not measure physical time or the lifetime of a particular vertex. Check whether the affected layers and parity persist. Correlated blocks do not give ten independent trials.

For missing blocks give the minimum and maximum possible high counts and longest run by putting all missing blocks low versus high. No strength call with a missing score. Label the comparison unresolved if any block is missing or a profile fails coverage. Coverage requires a single connected mean hump and at least eight contiguous thin layers below the original 5% criterion in at least 95% of frames in the scored half at both sizes. Report the raw diagnostics even then. If 40 layers are too tight, flag finite-period ambiguity.

A **replicated warning** requires the same statistic to cross its warning mark in both lineages. A one-lineage signal or different warnings in opposite lineages is mixed. No crossed mark in either lineage means no large increase detected on these paths. Report any disagreement with the matched-age check. This decision cannot prove equilibrium, absence of a size effect, or the cause of H3/H4.

## Separate checks retained

On the final 100k at 200-sweep spacing, keep [the 32k parent rules](../Three%20channels%20grown%2032k/RULE_R3_GROWN32.md). Report the one-hump result, L ≤ 0.135 without veto, J.11 corrected gravity R in [0.80,1.25] with every fit and drift exclusion, eight-layer coverage, offsets and drift separately. Retain the period-40 fitted w limits [2.5,10.19]. Compare each child's mean full width at half maximum with its own parent's times 2^(1/4). Keep this width distinct from fitted w. Report size-adjusted spatial and busiest-point contrasts, parent leader retention and between-lineage differences. No pooling to rescue an individual path. Increases in autocorrelation alone can lengthen runs in sampler time.

## Implementation details

Keep the original mean hump and corrected gravity decisions separate from the coverage requirement for comparing stuttering. Compare the earlier settled window and the measurement window with the same parent using identical block definitions and no rounding. The earlier window is diagnostic only. Use the whole-hump spatial checks at the original parent endpoint and every 10k of the two comparison windows, keeping the sign and reference points from each parent. These checks do not affect acceptance or scores.

Automatic launch requires a completed and scored four-path experiment with matching hashes regardless of its outcome, successful verification, two independent final parent files, adequate disk and no conflicting production workers. Leave the source studies untouched. Keep a fresh directory for every launch. A STOP file in this rules folder or the new output directory suspends launch or stops at a checkpoint. No automatic extension.

Frozen 2026-12-31T11:57:25.571650-05:00
