# GPT's volume moves work when mixed in. Check of Volume transfer, 26 Dec 2026, from 23:39

GPT's code and its four saved starts, in my own copy. Its folders untouched. RULE.txt was written before running.

## 1. Mixed test: mark MET
Arm O: 200 ordinary sweeps with GPT's grouped moves. Arm M: the same sweeps, and every 10 sweeps 5,000 tries of the time-edge move and 14,000 of the vertex move. 20 resets per start and arm. A is the size of the first harmonic of the ten layer volumes.

| start | seconds O / M | rms change of A, O / M | (change of A) squared per second, M / O |
|---|---|---|---|
| thin | 2.33 / 3.19 | 0.037 / 0.074 | 2.87 |
| spread | 2.72 / 4.16 | 0.029 / 0.042 | 1.40 |
| contact A | 2.89 / 3.77 | 0.044 / 0.060 | 1.45 |
| contact B | 2.81 / 3.58 | 0.050 / 0.077 | 1.87 |

Pooled: 1.85, bootstrap 95% range 1.20 to 2.83. Whole layer profile: 1.48, range 1.25 to 1.76. The final web of each mixed arm has 10 layers, passes the layer bookkeeping and has Euler number 0.

## 2. Why alone they stall
V_j = S_j + S_(j+1) + R_j is confirmed on every web read here. A move that changes only S or only R must stall by itself. That is normal: in standard sliced CDT the 2-to-8 and 4-to-6 moves change only 4+1 pieces, and the 2-to-4 move only 3+2 pieces. The full set works because the moves alternate. So the freezing is a limit on each move used alone, not a limit on the simulation, and a single coupled move is not required.

## 3. The runs have been too short
Settling time of A in saved runs without the new moves: about 350 to 2,300 sweeps, mostly 1,000 to 1,500 (these are likely underestimates in 6,000-sweep runs). Runs used so far at 1,024: 3,000 to 6,000 sweeps. For 100 independent looks the ordinary sampler needs roughly 100,000 to 200,000 sweeps. My 80,000 from 23:15 was too low.
At 512 pieces with 14,000 sweeps the four starts give A = 0.21, 0.21, 0.20, 0.15. Gap between start classes 0.04, within a class 0.045.

Limits: horizon is 200 sweeps only. A faster start does not prove faster settling. One mixing ratio tried. No equilibrium result and no de Sitter measurement.
