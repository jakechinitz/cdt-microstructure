# Four native 16,384 chains

27 December 2026. The checked fast build uses the D sources from the 8,192 queue. The independent reference uses the earlier reference sources. build.py verifies their archived hashes before generating separate trees. Both now allow 24,576 simplex records and 524,288 triangle slots. The D build has 1,048,576 face slots. The reference keeps its larger table. Old checkpoints acquire zero-filled unused simplex records, leaving the random streams, active geometry, labels, ordering, counters and bin fields intact. The source manifests record every changed hash.

## Release and starts

The controller requires a complete tests/validation/pass.json and reruns the comparison checks before release. It also requires the four block_100000.json records under the preceding 8,192 production directory, each verified against its checkpoint hash, count, period and sweep. It checks all four endpoints again before starting. Missing or failed validation leaves the simulation blocked.

There are 100,000 new sweeps per chain and 800 per committed block. The two even starts use equal products with 16,000 initial pieces at period 10 and 15,680 at period 20. Seeds are 16384280 and 16384290. The two humped starts inherit the humped 8,192 checkpoints after 4,800 new sweeps, including their random streams. The raw offsets are 108900 and 8900. The final 8,192 endpoints control release. The earlier snapshots supply concentrated starts to compare with the fresh even starts. Runs at consecutive sizes share some history.

All proposals, local cutoffs, weights, and measurement intervals stay as in D. Frames are saved at raw multiples of 200, giving 500 frames per chain. Relative to release the first frames occur at 100 sweeps for humped starts and 200 for even starts. No profiles or stuttering scores from validation count as production data.

## Local move limit

A vertex can have more than 1,024 incident simplices. The original proposal code declines certain whole-neighbourhood splits and joins at 1,024 or above, and time-arrow blocks above 1,024. Some candidate moves also have limits on the combined patch size. These are distinct from the enlarged whole-web storage. Raising the local limits could change accepted moves and random histories.

Every new block manifest records the maximum vertex order, how many 10-sweep samples reach or exceed 1,024, how many exceed it strictly, and the fraction of simplex corners at vertices above the threshold in saved binary frames as numerator and denominator. These measure exposure, not actual rejection counts or bias. Report them alongside any stuttering or mixing result. A reference match tests reproducibility under the same restrictions.

## Checks and recovery

Use these commands from this directory with assertions enabled.

~~~powershell
python -B production.py status
python -B limits.py
python -B progress16384.py
python -B verify.py audit
~~~

The first command shows the preceding endpoints and committed sweeps. The second aggregates local order statistics. The third reads all committed frames with the same width and stuttering functions as the prior runs. The last command rechecks the six reference pairs, two prior-size replays, frame reader and recorded hashes. The saved validation results are required before audit.

A PAUSE file in this directory requests a stop at the next block boundary. The controller also observes pause flags in production, the 8,192 run directory and its production subdirectory, Main continuation and Twenty. Sleep delays execution. After a reboot verify the old controller and workers have exited, check pause flags, then use the following to resume. The lock prevents duplicate controllers. Each restart verifies the chain of committed hashes. Interrupted attempts are retained separately.

~~~powershell
$log = 'controller_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
Start-Process -FilePath (Get-Command python).Source -ArgumentList @('-B','-u','production.py','start') -WorkingDirectory (Get-Location).Path -WindowStyle Hidden -RedirectStandardOutput "$log.log" -RedirectStandardError "$log.err"
~~~
