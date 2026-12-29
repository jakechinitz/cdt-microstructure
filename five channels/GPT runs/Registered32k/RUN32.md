# Registered 32k pair, 29 December 2026

The pair starts only after both 16k production webs finish 200,000 measured sweeps, their final checkpoint digests and endpoint profiles agree, their worker exits, and at least two slots are free. A stopped or failed run does not release the pair. No shape score is used to time the launch.

## Inputs and interpretation

Both archived inputs match the December large-volume manifest and the original alpha7_vm endpoint hashes. Both pass the H audit including links. The old couplings in the input metadata describe the prior histories. Measurement starts under r = 5 with new, distinct RNG streams. The input at relative sweep zero is recorded separately from measured sweeps.

| Chain | Archived sweep | Final absolute sweep | New seed | B1 vertices retained | From B1 in top ten |
| --- | ---: | ---: | ---: | ---: | ---: |
| A4 | 470000 | 670000 | 59341 | 20 | 5 |
| A6 | 300000 | 500000 | 59342 | 46 | 10 |

A4 starts from N3 at 170,000, which starts from blob_8k_k80.json. A6 starts directly from the same B1 file. The earlier seed configs, start logs, N3 checkpoint record in RUN_NOTES.md and archive hashes establish the ancestry. Ten B1 vertex IDs survive in both. A6's busiest vertex has order 2,711 and also has order 977 in A4. A4's own busiest vertex differs. See staged.json for all ten and source hashes. Treat this as two long separated branches with independent future random draws. Shared history limits the evidence for independence of starting geometries. Report that limitation even if the two estimates agree. The registered comparison can measure scale dependence on these branches but cannot establish spontaneous hump formation.

## Run contract

Use the registered C40 and C15 H engine settings and exact slicing, 80 layers, r = 5, alpha = 19, k0 = 3.4215623928143537, Delta = 0.5849849021308499, epsilon = 0.001 and gate off. N41 target is 32000. Use the same volume feedback as the registered 64k H pair, starting both at the original r = 5 pilot template k4 = 1.126251546276258. The H engine updates k4 using its 40-sweep segment and 0.5 gain. Discard input feedback memory and random streams by reseeding. The exploratory 16k frozen volume control is separate. No helper bias or replica exchange.

Each H sweep uses the current N4 at its start. Record 200,000 sweeps from each specified archive, no preceding pilot and no automatic extension. Retain per-sweep profiles and k4 series, audit every 200, full links every 800 and at completion, and observe rolling checkpoints and archive every 10,000. Check coverage before scoring. Score only the last half, following RULE_R5.txt and its addendum for the registered comparisons. Report feedback and drift alongside the width and gravity estimates. No change to the acceptance marks.

Local output under C:/cdt_phase_test/r5_registered32k_2026-12-29. Watcher logs and compact metrics here. While pending, a HOLD file in this directory prevents launch. Active H jobs honor each job's STOP file. No source geometry, original rule or preceding simulation is edited.
