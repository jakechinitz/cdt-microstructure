# Main continuation, 27 December 2026

Claude's Bigger webs plan, with two runs at each target. Both 2,048 chains finish before the pair at 4,096 begins. Budget chosen here follows the previous long run, 100,000 sweeps **at each size and from each start**. Runs use two idle-priority Windows workers, no time cap per reply. Sleep delays them. They do not restart automatically after a reboot.

| Chain | Initial condition | Counter at takeover | Final counter |
|---|---|---:|---:|
| even2048 | Bigger webs even2048.state | 28,400 | 100,000 |
| hump2048 | Bigger webs hump2048.state | 127,280 | 200,000 |
| even4096 | seed(10,10), product of equal layers with 4,000 simplices, seed 571221 | 0 | 100,000 |
| hump4096 | Long mixed run thin.state, a humped 1,024 endpoint | 100,000 | 200,000 |

For the humped runs, subtract 100,000 from the raw sweep. At 4,096 the exact choice of 1,024 endpoint and the even seed were ours. Verification replays in check/ are excluded. The earlier 2,048 measurements are included exactly once. The original saved states, sources and binary streams remain in the Claude folders.

## Method

build.py reads the archived Bigger webs kernel plus the earlier Long mixed run dependencies. The changes in longrun_k.h support Windows timing and independent input/output checkpoint paths, guard the settings, compare reconstructed counts with the saved counts, and flush live readings. See original/ for the unmodified driver. Sampler proposals, weights, random-state restoration and measurements stay in the supplied code. A restored state continues the ensemble. Bit-identical trajectories across compilers are not assumed.

Equal lengths, ten intervals, paired contacts, no strict period hold, both transfer moves. Log weight includes N0 ln(4) − 0.8 N4 − 0.02 (N4 − target)². No adjustment from the measured width. These runs retain a soft volume constraint.

## Reading the run

Run python -B status.py here. A fresh worker writes to work/ on every batch. Only verified/*.json entries mark complete checkpoints. The controller checks sweep spacing, volumes and the first harmonic, matching measurements, log weight, a geometry diagnostic and the final bins. Raw binary frames stay in work/. data/ contains the verified text series plus the inherited measurements. After the two starts finish at each size, width_*.txt reports Claude's width2.py summaries with the initial third excluded and background 16. Check controller logs and errors before interpreting.

Follow Bigger webs/RULE.txt including its 08:26 revision. Check agreement between starts against twice their combined errors before interpreting width. Recompute the 1,024 reference with the same background. An increase requires both effective and connected widths. A longer run alone does not establish equilibrium or a de Sitter limit.

## Recovery

A file named PAUSE requests a stop after each active batch. For a restart following an interruption, confirm that the prior controller and main.exe workers are gone and PAUSE is absent. Use the following in this folder. An exclusive controller lock prevents two simultaneous controllers. Preserve every old attempt.

~~~powershell
$py = (Get-Command python).Source
$log = 'controller_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
Start-Process -FilePath $py -ArgumentList @('-B','-u','manage.py') -WorkingDirectory (Get-Location).Path -WindowStyle Hidden -RedirectStandardOutput "$log.log" -RedirectStandardError "$log.err"
~~~
