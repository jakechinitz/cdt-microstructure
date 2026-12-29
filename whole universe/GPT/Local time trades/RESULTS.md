# What a local trade can change

26 December 2026 | Free time, with a separate fixed-period implementation check

**A time interval can be gained or lost at exactly fixed point count and four-volume.** I observed four such changes at individual trades in an unforced run. The broader starts still disagree. No equilibrium result or de Sitter signal follows from this test.

## Free-time results

Each row starts from an already evolved web. The two experiments use different starting snapshots and budgets. Compare each with its own control. No existing sampler source, manuscript or saved history was changed.

1. **Same face.** Remove a point y subdividing a spacelike face F and reuse it as the future copy of a vertex x of F. Require the two uses to add exactly the same number of simplices to the common parent. The initial experiment used the three old 14,000-sweep endpoints at target 512, with 1,200 additional sweeps each. There were 41 accepted trades. No change in shortest odd or directed circumference was visible at any of the ten checkpoints per trajectory. One control changed temporarily.
2. **One edge away.** Allow x to be in the closed neighbourhood of a marked vertex w of a spacelike tetrahedron F. The tetrahedron subdivision and time split each add six pieces and one vertex. The same physical weight applies to both states. A forced example using vertex 13 and point 21167 gives period 3 → 4 → 3. Its two distinct marked paths have forward acceptance 0.126 and 0.152, with exact reverse restoration.
3. **Free choice.** Start the second experiment from the three older 4,000-sweep tent continuations, now of actual periods 4, 3 and 8. Run 2,000 sweeps per start with a matched control. One twelfth of proposals use the new trade, one twelfth the existing time split/merge rule, and ten twelfths the original moves. The control replaces the trade slot with a hold. One sweep is 512 attempts. A total of 9,830,400 attempts covers both experiments and their controls. Replays are excluded.

| One-edge start | Accepted trades | Odd loop changed at trade | Directed loop changed at trade | Last odd loop | Control last odd loop |
|---|---:|---:|---:|---:|---:|
| Spread, 4 | 184 | 0 | 0 | 4 | 4 |
| Originally 3 | 275 | 4 | 4 | 3 | 3 |
| Originally 6, now 8 | 122 | 0 | 3 | 10 | 10 |

The second chain changed at sweeps 337, 350, 391 and 842. Two increases and two decreases took the loop between 3 and 4. All four involved vertex 13. The checkpoints every 200 sweeps missed all four. The original moves and tent updates remain active between trades. Endpoint changes alone cannot be credited to the new kernel. The time-circle length here is a graph observable, with no inference of physical expansion.

The enabled one-edge chains had second-half mean distances of 6.57, 6.72 and 14.46 dual steps. The busiest shares were 21.8%, 30.0% and 16.2%. Rank-normalized split R-hat was 1.79 on distance and 2.71 on peak share, beyond the 1.10 preliminary limit. Controls gave 2.10 and 1.95. One trajectory per condition does not establish a speed advantage.

## Why the spread start resists

For every accepted trade in the spread trajectory, I enumerated the distinct vertex sets supporting shortest odd-winding loops on the incoming web. The two-sheet cover comes from triangle parity constraints. Each of the 184 trades left at least one shortest loop avoiding both changed vertices. No one of those trades could lengthen the circumference.

| Minimum vertices meeting every shortest loop | Number of pre-trade snapshots |
|---:|---:|
| 7 | 24 |
| 8 | 62 |
| 9 | 84 |
| 10 | 14 |

The minimum is a binary covering optimization on the exact loop list. Every candidate cover was checked against every listed loop. Any operation confined to changing edges incident on fewer vertices leaves an old shortest loop, assuming the same winding on the untouched exterior. This is a lower bound for those states. It imposes no requirement to split seven vertices simultaneously. A sequence may thin the collection of loops before changing the minimum. In the four observed changes the period-three side always has vertex 13 common to all shortest loops.

**Next discriminating question.** Can the original weight naturally carry the spread start from many independent shortest paths to a single shared bottleneck? Track the covering number over whole chains, including ordinary moves, before introducing any more rules. Decreasing it by adding an energy reward would change the theory.

## Proposal accounting

Both branches share the point y, face arity k, coin for neutral assignments and marked inverse. Every trade preserves vertex count, simplex count, the signed exterior and vertex IDs. The intermediate removal is a private construction and is not sampled as a separate state. The two children are both required to pass the existing causal checks. Failed reconstructions are holds. Alternative marked paths are paired separately.

For the same-face move draw y by a random simplex corner, giving incidence h/(5N). Pick k uniformly from 2,3,4. Require a unique recoverable spatial face of that arity. In the spatial child draw x uniformly from F. In the time child x is determined by the unique past neighbour, and B possible spacelike faces in the parent contain x with the required cost. Before clipping, the ratio from space to time is h_time k / (h_space B), and the inverse uses its reciprocal. I verified 59 successful marked trials in both directions across 15 earlier webs. Maximum reciprocity error was below 10⁻¹⁵. Some webs offered no such trades. Independent Python reconstruction checked the counts and signed geometry of the saved representative transitions.

In the one-edge experiment y is uniform among active vertices. In the spatial child choose w from four face vertices and x from the closed neighbourhood of w in the parent. In the time child choose w from the closed neighbourhood of x and F from B compatible-size spatial tetrahedra incident on w. Each tetrahedron is counted once before checking the proposed child's legality. With D the closed neighbourhood size, the space-to-time ratio is 4 D(w) / [D(x) B]. Both directions use the same neutral sign coin, rejecting any reverse assignment mismatch. The face donor always copies the labels at w. There is no fitted coupling or global volume payment.

The event replay reproduced all 30 one-edge enabled checkpoint files byte for byte. I reconstructed the exact inverse of every accepted trade, checked N₀ and N₄, then replayed forward. All 581 returned to identical signed geometry, with maximum reciprocal error below 2 × 10⁻¹⁶. The Python checks cover all checkpoints, with additional spot checks inside the event streams. Loop lengths were computed for every before and after state. See events0.csv, events3.csv, events6.csv, obstructions_exact.csv, metrics512_4703.csv and metrics512_7849.csv.

## Reproduction

Run in a fresh copy with the archive's sibling directories intact. Keep existing results and use fresh output names or a new work folder for generating data. Python needs NumPy and SciPy. Compiled on Windows with Zig cc at -O3. The archived generated C and headers are sufficient to build. build.py, hop_run.py with no arguments, and tracebuild.py generate derived sources in a fresh directory.

~~~text
zig cc -O3 audit_trade.c -o audit_trade.exe
zig cc -O3 -march=native run_local.c -o run_local.exe
zig cc -O3 -march=native run_hop.c -o run_hop.exe
zig cc -O3 -march=native tracer.c -o tracer.exe
zig cc -O3 undo.c -o undo.exe
python -B audit.py
python -B experiments.py 512 1200 4703
python -B measure.py 512 1200 4703
python -B hop_run.py 512 2000 7849
python -B -c "from measure import group;group(512,2000,7849,'h')"
python -B replay.py
undo.exe r0_events.bin back0.bin
undo.exe r3_events.bin back3.bin
undo.exe r6_events.bin back6.bin
python -B analyze_events.py
python -B barrier.py
~~~

Regenerate binary event streams from replay.py. These machine-dependent files are omitted from the portable archive. See FIXED_PERIOD.md for the separate guard experiment.
