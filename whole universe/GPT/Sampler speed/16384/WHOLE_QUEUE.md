# Active 16,384 queue, December 27

Use queue_whole.py for this batch. It replaces the earlier launch commands. It shares the original production lock, checkpoint format, pause flags and 8,192 completion gate. Only the four lanes in STRESS_QUEUE.md are scheduled. Each runs 100,000 fresh sweeps from its original sweep-zero checkpoint in blocks of 800. The 20 and 30 layer pairs each have an even start and a stuttering hump. No validation state is fed into production.

## What changed

A vertex can touch more than 1,024 simplices. The old builds refused some split and join proposals at that threshold, and block relabellings above it. The new bound is the entire 24,576-piece frame. Patch lists, separators, undo buffers and block scratch space cover that capacity. The undo buffer can hold ten edges per old simplex. Combined face checks have space for the old and new patch together. Large scratch arrays have static storage within each single-threaded executable. Whole-frame, vertex and unrelated proposal limits remain. The main code is in whole20 and whole30. The generator whole_build.py reads the earlier trees and writes separate copies.

The proposal mix, acceptance formulas, paired rule, time orientation, winding tests, angular weights, volume hold, random-number generator and seed states are unchanged. Newly reachable proposals can consume random draws that the old program skipped. A different trajectory alone cannot establish that a newly allowed move was accepted. The 1,024 counters in the logs now describe exposure to the former threshold. The older 8,192 data still reflect the old proposal restrictions.

## Checks and limits

The release gate recomputes checks in whole_final.py and verifies hashes against whole_release.json. The archive in tests/whole contains the original strict comparison, the restored-cutoff controls, the enlarged runs and the independent implementation checks. The reference shares the model and move formulas. Agreement checks implementation consistency and does not establish that the physical model is correct or that sampling has equilibrated.

The first 20-layer humped replay diverged from the old code. Restoring the old local gates recovered the archived trajectory. All archived humped segments therefore have two comparisons, one against the old output with gates restored, and one between the two versions with expanded buffers. The four archived even segments compare directly with the old output. State comparisons omit only elapsed CPU time. Each comparison also checks the trajectory files, including any saved frames. The four original starts and one high-order 8,192 checkpoint have additional short paired replays.

The zero-sweep checks in probe10 and probe20 test commits and rollbacks at orders 1,207 and 2,806. The 2,806 test proposed a 4,182-piece replacement that the existing paired rule vetoed. In inverse88800 a fixture built by 1,363 legal spatial subdivisions had order 4,143. A contact split added six simplices. Its inverse restored the geometry, winding, vertex and simplex counts, and the original free vertex. The ratio product was 0.99999999999999978. This test forces the acceptance coin in both directions.

The time-arrow probe did not find an accepted block move. The initial fixture searches in blockFast* and spoke* could not supply a positive example. A separate check in arrows tried both signs for each directed adjacency on six archived 10-layer webs, using the first incident simplex. Both implementations rejected all 129,724 attempts per build, including 1,730 centered above the former bound. This checks the rejection decisions on those samples. It does not test acceptance of such a block, prove a general obstruction or guarantee that large vertices can relax. No causality or weight rule was relaxed to force a success.

## Operation

Use `python -B queue_whole.py status` and `python -B report_whole.py` in this directory. For a stopped controller only, verify `python -B queue_whole.py check` before resuming with `python -B -u queue_whole.py start` in a hidden process. The pause file used to swap controllers is preserved under a new name after release. Avoid restarting earlier controllers. The two starts at each period are deliberately different. Compare late stuttering, amplitude, width and drift by start before pooling any measurements.
