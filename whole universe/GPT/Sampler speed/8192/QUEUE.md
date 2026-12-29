# Native 8,192 queue and sampler timing

27 December 2026. The four 4,096 jobs keep their own controllers, binaries and sweep limits. The 8,192 jobs share a separate controller lock. All four final 4,096 manifests have to exist, each with 100,000 completed sweeps and the correct checkpoint hash, count and header, before release.

## Starts and output

Run 100,000 new sweeps per chain in 800-sweep blocks. Even starts are fresh equal products of 7,840 and 8,000 pieces for periods 10 and 20, with seeds 8192280 and 8192290. The humped starts use the verified humped 4,096 state at 4,100 new sweeps in each period. Both already have concentrated profiles and are distinct from the benchmark fixtures. They inherit the saved random streams. Their raw counters start at 104100 and 4100 respectively. The humped runs share history with the lower-volume runs. Treat comparisons between sizes accordingly.

The target is the total number of four-simplices. The volume hold, transition probabilities, transfer attempts, labels and sampling cadence are unchanged. Each chain has 500 binary frames at completion. For the humped starts the first lands after 100 new sweeps. Only committed block manifests in production are included. Uncommitted work directories and every prior checkpoint are retained. The times below refer to implementation tests, with no inference about the sampled physics.

## Timing and qualification

Four 100-sweep replays on saved 8,192 configurations. CPU seconds include startup, readback and recording. Each test ran at idle priority, serially alongside the four production workers. Wall times vary with other work on the PC. These are single pairs per start.

| Start | Earlier fast | Fully checked D | CPU ratio |
|---|---:|---:|---:|
| Humped, 10 | 10.875 | 5.953 | 1.83 |
| Even, 10 | 6.344 | 3.094 | 2.05 |
| Humped, 20 | 10.453 | 6.031 | 1.73 |
| Even, 20 | 5.641 | 2.953 | 1.91 |
| Total | 33.313 | 18.031 | 1.85 |

Summed elapsed seconds were 99.15 and 66.23. The measured elapsed ratio was 1.50. The experimental C build used 13.75 CPU seconds, 2.42 times faster than the earlier build. It skips the generic local causality traversal for two transfer families. It stays out of production. The 5 to 10 times speed target remains open.

The checked D build tracks the opposite simplex by facet, reuses signed vertex sets to test a relabelling, and visits just the affected equivalence class. The small-link connectivity check forms the same coloured cliques from the signed simplex partitions. Split proposals delay constructing the replacement until their original random comparison succeeds. The batch diagnostic for the intermediate end state is evaluated when logging or testing requires it. Reverse checks and the full local causality traversal remain enabled. No acceptance, random draw, weight or cadence change is intended.

bench4.py uses guarded.py and the earlier transformations to build D from the frozen fast sources. lab/results.jsonl holds timings. qualify.py compares the four timed outputs against the earlier fast version and separately replays the original six reference blocks. All saved files must match byte for byte, excluding just the eight elapsed-time bytes of the checkpoint. tests/checked/qualification.json records the successful gate, including the binary hashes. Finite replays cannot establish equivalence on every possible input.

## Operating the queue

From this directory use `python -B production.py status` for gates and verified sweeps or `python -B progress8192.py` to compute stuttering and widths on completed frames. The latter uses the existing Stutter and Twenty analysis modules. It reads every saved frame, so use it sparingly.

A PAUSE file in this directory stops the waiting controller or stops workers at block boundaries. The Main continuation and Twenty pause flags are also respected. To restart after an interruption, verify that the old controller and workers have exited and that pause flags have been archived. Use a new log name. Sleep delays jobs and a reboot requires restart.

~~~powershell
$log = 'checked_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
Start-Process -FilePath (Get-Command python).Source -ArgumentList @('-B','-u','manage_checked.py') -WorkingDirectory (Get-Location).Path -WindowStyle Hidden -RedirectStandardOutput "$log.log" -RedirectStandardError "$log.err"
~~~
