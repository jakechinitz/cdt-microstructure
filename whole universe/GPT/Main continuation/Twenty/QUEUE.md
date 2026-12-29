# 4,096 pieces, twenty intervals

Added 27 December 2026. The existing controller one folder up continues its two 2,048 chains and then its two 4,096 chains at period ten. manage20.py waits for both final 2,048 manifests, verifies offsets and hashes, then runs two additional 4,096 chains with period twenty. Up to four idle-priority workers total. Check all six with python -B status_all.py here. Check the latest controller logs and process status as well if progress stalls.

The 20-interval build uses the parent sampler with BINS=20, a larger checkpoint layout, and a label and count audit every 100 sweeps. The ten-sweep cadence stays unchanged. Seed construction is in initial.h. The equal product uses 196 pieces per interval, total 3,920, random seed 812121. The concentrated product starts with 20 pieces per interval plus 104 spatial subdivisions at four adjacent levels for a 1,024-piece initial state, seed 812127. This is a fresh initial condition. Hump shape is unconstrained in production. The 10-interval humped start comes from an older evolved 1,024 endpoint. Require start agreement separately at each period before interpreting a difference. The two 100-sweep pilot segments per start are replay tests excluded from production statistics.

The ensemble weight, target, measurement cadence, transfer attempts and 100,000-sweep budgets match the 10-interval 4,096 pair. Width analysis uses the last two thirds and circular indexing over all 20 bins. Interpret differences at fixed volume with care since longer periods can take more volume outside the peak. No later volumes scheduled.

A PAUSE file here stops only this pair at batch boundaries. A PAUSE file in the parent requests both controllers stop. After an interruption confirm the previous twenty-layer controller and its workers have exited and both pause flags are absent. The parent has separate recovery instructions in RUN.md. Preserve all attempts. From this directory restart the twenty-layer queue with

~~~powershell
$py = (Get-Command python).Source
$log = 'controller_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
Start-Process -FilePath $py -ArgumentList @('-B','-u','manage20.py') -WorkingDirectory (Get-Location).Path -WindowStyle Hidden -RedirectStandardOutput "$log.log" -RedirectStandardError "$log.err"
~~~
