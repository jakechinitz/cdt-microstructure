# Native 16,384 run at periods 20 and 30

27 December 2026. This replaces the earlier plan in QUEUE.md. The original controller paused before launch. Its old files, including the period 10 validation runs, remain available. Use queue_large.py for this production group.

## Four chains

The controller waits for the release manifest, the exact-match checks and the four final verified 8,192 checkpoints (periods 10 and 20). It checks each recorded state hash, volume, period and raw sweep. The production starts are even20, hump20, even30 and hump30 only. No 16,384 production samples are taken at period 10.

- Period 20 retains the original even product of 15,680 simplices, with seed 16384290. Its humped start inherits the verified 8,192 humped period 20 checkpoint after 4,800 sweeps. Raw offset 8900.
- Period 30 has no same-period predecessor. Its even initial product has 14,520 simplices. Its humped start uses a product of 3,000 simplices with 866 legal subdivisions on four adjacent levels, giving 8,196 simplices. Seeds 16384300 and 16384301. Raw offsets zero. These concentrated additions apply only to initialisation. No constraint holds the profile during evolution.
- There are 100,000 new sweeps per chain, in blocks of 800. Each committed block records its input and output hashes, binary hash, elapsed time, measurements and local order exposure. Preserve all working directories and incomplete attempts. The four-start comparison is between the two initial shapes at each period first. Compare periods only after the two starts agree adequately.
- Both periods can exceed the local proposal limits. A site with at least 1,024 incident simplices can be skipped for some split or join attempts, and order above 1,024 prevents block relabelling there. These conditions remain unchanged. The per-block counts show how often high orders are present at sample times. They do not measure actual skipped proposals.

## Speed trials

Each variant replayed two frozen 16,384 starts at both periods, 20 sweeps apiece, twice with the version order reversed. These are timing repetitions of the same trajectories. Comparisons include checkpoint bytes apart from the eight timing bytes, random state, every emitted measurement and any frames present. The time screen required a 10% reduction in summed CPU time at a period, with no increase for either start summed over both orders. All variants reproduced the timed trajectories exactly.

| Variant | Period 20 CPU seconds | Period 30 CPU seconds | Overall CPU saving | Overall elapsed saving |
|---|---:|---:|---:|---:|
| Previous checked D | 10.766 | 11.719 | baseline | baseline |
| Wider neighbour sets | 9.094 | 10.328 | 13.62% | 7.10% |
| Cache move eligibility | 10.266 | 11.328 | 3.96% | 5.12% |
| Both | 9.125 | 11.297 | 9.17% | 3.08% |

The wider set operation processes as many as 128 neighbours within a colour class and keeps the general fallback for larger classes. The check uses the same connectivity and Euler conditions. The existing 1,024 local move limit is separate. Most gains came from the humped examples. The cache records eligibility by revision of the labelled neighbourhood at each endpoint, and reuses a known inverse list when no move intervenes. Its overhead offset much of the gain. It remains experimental. A diagnostic build recomputed cached answers and compared large-vertex checks to the original algorithm on a separate 10-sweep period 20 humped replay.

The wider version qualifies for the queue only after matching the original reference for an additional 100 sweeps per shape per period, including restarts. release_large.py records the binaries and verification results in large_release.json. Check the manifest and controller log for the actual release. The machine was simultaneously running other jobs. Elapsed speedups are noisy and neither short-run measurement predicts long-run sampling efficiency.

## Commands

Run from this directory with Python assertions enabled.

~~~powershell
python -B queue_large.py status
python -B limits.py
python -B report_large.py
python -B test_results.py 20 30
~~~

report_large.py reads committed frames after release and uses the same stuttering score and width formulas as before. The volume measurements are taken every 10 sweeps and frames every 200. Each chain has 500 frames at completion. The humped period 20 chain starts between frame boundaries, so its first frame lands after 100 new sweeps.

The queue uses a single controller lock. A PAUSE file in this directory requests a stop at block boundaries. The earlier production pause flags are also respected. Sleep delays the job and reboot requires a restart. After checking the previous controller and workers have exited and any pause flags have been archived, resume with a unique log name.

~~~powershell
$log = 'large_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
Start-Process -FilePath (Get-Command python).Source -ArgumentList @('-B','-u','queue_large.py','start') -WorkingDirectory (Get-Location).Path -WindowStyle Hidden -RedirectStandardOutput "$log.log" -RedirectStandardError "$log.err"
~~~
