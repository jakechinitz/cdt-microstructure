# Growing both fresh webs from 16k to 32k

29 December 2026. Jake authorized this continuation in place of A4 and A6. Their queue remains on HOLD. This is a separate test from the registered 80-layer pair. The original scoring records and checkpoints stay intact.

Start both branches only after the 16k measurement worker exits successfully with two verified 200,000-sweep endpoints. Use the two saved streams and arrays in order, no reseeding, relabelling, selecting a preferred hump, planting geometry, or adding layers. Use the same ordinary engine, no helper slots or exchange, period 40, k0 = 3.4215623928143537, Delta = 0.5849849021308499, k4 = 1.018461446276255 and epsilon = 0.001. Changing the spring target imposes a volume increase. The shape response and stability at fixed volume are the tests. This does not demonstrate spontaneous expansion.

## Schedule chosen before growth

1. Over 16,000 reference sweeps, raise target N41 by two every two sweeps. Use the same target sequence for both. The 16k endpoint is the initial state at target 16,000. The first two sweeps use 16,002 and the last two use 32,000. Actual volume fluctuates and no move is forced.
2. Spend 20,000 additional sweeps at target 32,000 for initial relaxation. Exclude both phases from measurement. Do not stop for fluctuating profiles or an unfavorable initial shape.
3. Record 200,000 sweeps at the same 32k target with no automatic extension. As at 16k, use 1.76 attempts per target unit per reference sweep, rounded to the nearest integer, giving 56,320 per sweep at 32k. This changes computational work with size and preserves the proposal rule. Save each sweep's volume counts and each fourth sweep's profiles. Audit and checkpoint every 1,000 sweeps. Monitor actual volume and composition over 5k and 20k blocks without adjusting k4. Safety stops are for integrity, extreme excursions or a manual STOP only.

## Interpretation

Use the last 100,000 measured sweeps sampled every 200. Retain both lineages even when they differ. Report drift and volume warnings, agreement across starts, the revised circular stuttering statistic and veto, and the single-hump and clearance checks from the 16k plan. The 16k absolute width band is not a 32k criterion. Compare widths by lineage with the conditional prediction 2^(1/4) for doubling. The two volumes in a lineage share history. Do not claim independent replications across sizes. Require settled single-hump profiles at both sizes before interpreting the ratio. If a thin interval of eight consecutive layers is missing in more than 5% of scored frames under the original 5% test, flag the comparison as inconclusive. This branch cannot erase the original 16k shortfall or stand in for the registered gravity result.

The planning estimates in room32.json apply the assumed quarter power only to check possible fit. Projected from the two concentrated 64k controls, median spare layers are 18 and 20. Projected from sweeps 100,001 to 160,000 of the 16k pair, the medians are 3 and 6. Multiple humps and noise can make these projections too pessimistic. Neither estimate enters the sampler. Use actual profiles for the test.

Data under C:/cdt_phase_test/ordinary5_Grown32k01. A file named HOLD_GROW32 in this folder pauses the pending queue or stops at the next safety check. No archived starts or additional jobs follow.
