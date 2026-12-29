# Queue and archive check, December 27

Use python -B status.py in this directory for the current queue. The parent status script predates the two additional controls. The old twenty-interval waiter exited via its own pause protocol before it started any production work. Its marker was preserved as Twenty/Queue hold 0850.txt. No native sampler was changed.

The parent controller runs both native sizes at period ten. control.py waits for the two verified native 2048 checkpoints, then runs the two 2048 sliced controls. After both controls reach 100000 verified sweeps, it starts Twenty/manage20.py. Do not launch the twenty-interval controller again alongside this queue. Up to four active sampler workers. A separate idle-priority reader track.py scores only saved data every 135 seconds. Its analyses are in readings. The first pass covers the four 1024 references before the current runs. A complete chain has 500 frames. Treat changing thirds as interim. A shortened chain is not a final result.

Both control settings use the parent driver with separate checks for exact slices, the specified couplings and no mixed transfers. The earlier diagnostic omitted the Delta N41 subtraction in its printed weight. Only the control build reports that subtraction explicitly. Acceptance already included the term. The control driver fixes the effective volume coefficient at 0.8 and applies the same soft total-piece hold as the main sampler. These are small sensitivity checks with different volume conventions from the original CDT runs. Check pilot and production outputs separately. The direct edge reconstruction is a second check on the assignment to slices in the exact-slice controls.

The archive summary in archive.json is derived from C:/cdt_phase_test/large_volume_2026-12-08/runs using scores.py. O matched incidence counts reconstructed independently from both C15 and C40 final snapshots at sweep 800000, including verification of the snapshot hashes. The 80-layer control pair gave last-two-thirds T of −0.367 and +0.145, alternating log amplitude 0.220 and 0.042. H3 and H4 had negative T in all 156 and 155 retained frames. The H4 log amplitude rose 0.210 to 0.247 between first and last thirds while T became less negative. H1 and H2 were much less clear. H5 has only 24 saved frames and is listed separately.

For background on the alternating highest-order vertices see [Ambjørn et al.](https://arxiv.org/pdf/1704.04373#page=6). The small-volume choice of Delta 0.15 and 0.40 is based on the saved local controls. The old runs have kappa0 approximately 2.20205. These new controls use 2.2 as requested.

If interrupted, preserve all attempts. Check that the old processes are gone before resuming. The parent controller can be restarted using its RUN.md instructions. Restart control.py only when there is no active control or twenty-interval controller. Both PAUSE flags and the Twenty/PAUSE flag should be absent. The scoreboard is independent and uses a lock. To restart a missing controller or tracker, use the following in this directory with the correct script name.

~~~powershell
$script = 'control.py'
$log = 'restart_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
Start-Process -FilePath (Get-Command python).Source -ArgumentList @('-B','-u',$script) -WorkingDirectory (Get-Location).Path -WindowStyle Hidden -RedirectStandardOutput "$log.log" -RedirectStandardError "$log.err"
~~~
