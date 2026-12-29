# How the screen works

All original sources, logs, manuscripts and runs are preserved. The source of the main chain is the pre-rotation Local mixing implementation. The fixed-period guard, symmetry convention, time-arrow and cone checks and topology are unchanged. A block changes a related set of incident arrows at once. It never changes the underlying adjacency directly. The control parameter is a Monte Carlo proposal frequency. Sweep count is sampling effort, without an interpretation as physical time.

## Timing and precision

Pilot records start inside previously evolved histories. For each setting and observable, sum the two within-chain effective-count estimates and divide by total measured seconds after discarding the first quarter. Use the harmonic mean across the four observables in PLAN.md. This is a short scheduling comparison, with potentially large errors. Timer readings come from the Windows C runtime during production. Initialization, process management, compilation and writing final snapshots are outside the budget.

Fresh period-ten size runs use a product of the boundary of a four-simplex and a circle as the thin start. Spread starts use a spatial join of two cycles of length 4, 5 or 7, with initial volumes 640, 1,000 or 1,960. Each sweep attempts as many moves as the target number of pieces. Record every 10 sweeps. For each pair take the largest common prefix of whole 40-sweep groups and compare its second half. Each mean distance averages breadth-first traversals from 32 random pieces to every other piece across tetrahedral walls. The share is the number of pieces incident on the busiest vertex divided by the total number of pieces. N₀/N₄ is a per-sample ratio. Unit timing mismatch means the fraction of pieces for which ±1 per arrow and 0 on spatial edges fail to integrate around triangles.

ESS uses the initial-positive monotone sequence of adjacent autocorrelation pairs. During drift this measures serial dependence and cannot guarantee independent equilibrium draws. The quoted R-hat is the greater of the rank-normalized split and folded estimates. Two starts cannot meet the original four-start test. The threshold of 1.10 is a preliminary diagnostic. See GATES.md for the stricter 1.01 and 100-effective-sample criteria. Neither sample counts across drifting chains nor near agreement of volumes alone can establish convergence.

## Length scan

Assume a common squared length ratio α and keep the unsigned Euclidean length of a time edge equal to √α. The triangle areas in spatial triangle units are 1, √[α(4−α)/3] and √[(4α−1)/3] for zero, one and two time edges. For α = 0.8, 1, 1.2, lengths.py checks all 1,024 label masks in 34 classes and 98 representative normal sectors per setting with exact arithmetic. The same six types and local cone tests are valid there. The non-unit settings relax the one-channel spatial area plus integral area-count convention. No alternative is derived here from the paper.

Compute the angular log weight by summing ln 2 times area times deficit divided by 2π. Subtract λV + 0.0005(V−512)², where V is the sum of Euclidean four-volumes in units of a regular isotropic simplex and λ = 0.8 + ln 2 × (2 − 5 arccos(1/4)/π). This choice reproduces the old log weight ln(4)N₀ − 0.8N₄ − 0.0005(N₄−512)² at α = 1 on this topology. The extension of the volume term is an explicit modeling assumption. The coefficient is never retuned. The soft target does not hold the realized volume equal across ratios.

The scan generator takes the pre-rotation kernel and adds a second acceptance test to all move types. If the base move from x to y passes, accept the change with the additional probability min(1, exp[D(y)−D(x)]), where D is new log weight minus old. The ratio of these extra factors in opposite directions is exp[D(y)−D(x)]. Thus a balanced base proposal preserves balance at the new weight, possibly with reduced acceptance. A rejected move rolls back. Period tests use the unchanged feasibility rule. At unit ratio the second stage consumes no random numbers.

The sufficient counts are the six simplex multiplicities and the three triangle multiplicities. Every patch uses each of its triangles once. Shared boundary terms cancel, and all occurrences affected by a label change are included. Each measurement asserts agreement with the counts recomputed over the whole web. An independent check embeds the Euclidean simplex and projects its opposite vertices away from every hinge to compute angles, then recomputes the full sum and the volume share at the busiest point. It verifies the signed geometry and winding at both ends. These tests do not certify the full chain's ergodicity or an emergent physical clock.

## Files and rerunning

In the archive use Block size screen. Use a fresh sibling directory for new outputs. Copy the Python and Markdown files, timed.c and correct.h there. Leave the included dependencies beside the working folder. Use Zig 0.13 on Windows with Python, NumPy, SciPy, SymPy and Matplotlib. Preserve existing outputs. Timed runs are machine dependent. To replay an exact number of sweeps, timed.exe takes a negative sweep count in place of positive seconds. Use the last first-column value of each .times file. Keep the saved choice 6 for the block slots to reproduce production. For the continuation, continued.py reads the final snapshot of each main 2048 run. wide.py reads its sweep budgets from these same traces.

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
zig cc -O3 -march=native timed.c -o timed.exe
python -B runs.py pilot
python -B scores.py
python -B runs.py production
python -B analyze.py
python -B continued.py
python -B evaluate.py size
python -B lengths.py
python -B make_scan.py zig
python -B scan_run.py quick
python -B full_check.py quick
python -B scan_run.py full
python -B full_check.py full
python -B evaluate.py lengths
python -B wide.py zig
python -B post.py wide
python -B post.py ends
python -B chart.py
~~~

In .times, columns are sweeps, elapsed seconds, attempted blocks, successful blocks, successful blocks altering the mismatch count, and cumulative absolute change in that count. In the large-buffer variant the final extra row gives attempts centered above 400 and successes there, tent centers incident on at least 240 pieces and successful tent patches above 240. In .geom columns are sweep, V, log weight, difference from unit log weight, volume-weighted peak share, attempted and successful second-stage counts, then six simplex and three hinge counts. At α = 1 the extra test is bypassed and the success column counts base moves. The .wind data give offsets of the last four vertices relative to the first vertex in each signed simplex row.
