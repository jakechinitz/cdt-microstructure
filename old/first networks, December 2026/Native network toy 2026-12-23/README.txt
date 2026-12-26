NATIVE NETWORK TOY  (built 23 Dec 2026, evening)
A small test of the theory's own connection rule, with no CDT bricks and no Delta.
This is a toy. It is not registered, not reviewed by a second reader, and nothing here belongs in the paper yet.

CORRECTION, 24 DEC 2026 (read this first)
Item 3 below says 3 bits per loop holds. That came from starting flat, and it does not show that flat space wins.
Counting states for the space-only toy: scrambled space really wins below 4.55 bits per loop at 250 cells and 6.05 at 2000,
and the threshold keeps rising with size. At 3 bits flat space was stuck in place. So the space-only toy gives no support to 3.
The 1.58 and 3.2 bit counting argument in item 3 left out the freedom in who connects to whom and should not be used.
The history version (net3.c, HISTORY_RULE.txt) starts half flat and half scrambled. At 3 and 1 it is UNDECIDED:
under the reading where turning costs, 2 bits loses ground, 3 is a standoff, 4 advances, 5 is unclear. This box size cannot decide 3.
Also: earlier runs at 0.8 bits and below melted, and non-local swaps melted at once. Those logs were not kept here.

LEGAL MOVES FOUND, 24 DEC 2026, 08:20. See the moves folder.
Moves that keep space whole and keep its overall shape do exist. The smallest that adds cells and keeps four different neighbours adds 10 cells
as a pocket on one face. The counting weight favours such pockets over flat space. No wide-necked cell-adding move found up to 14 cells.

NEWEST, 24 DEC 2026, 07:45. Supersedes the entry below.
CAVEAT ADDED LATER THE SAME MORNING: that resting state is full of extra tunnels and twisted pockets (topology check in MANIFOLD_RULE.txt).
Every single swap or turn tried changes the topology of space. The toy's moves are the wrong ones if topology must be kept.
The melting reported below happened because the toy let space tear. All 24 slices were torn. (Found by the independent review, confirmed here.)
With tearing forbidden and nothing else changed (0.388, 3 ticks), space no longer melts. It settles half ordered, from flat and scrambled starts alike,
with one crowded point holding 16 to 20 percent of the corners. Whether that point shrinks in bigger boxes is the open question. See MANIFOLD_RULE.txt.
The 8 and 12 tick entries below do not show stability. The review showed those runs may simply not have moved.

LATEST, 24 DEC 2026
A space loop earns about 0.4 bit per tick, fixed by the channel area that sets G. The shortest swap under the paper's gate is 3 ticks.
With both put in and nothing adjusted, smooth space MELTS in this toy (net4.c, TICK_BITS_RULE.txt). It is stable-looking at 8 ticks.
The open quantity is how long connections really last, and why.

WHAT IT MODELS
Cells of two mirror kinds, four ports each, every port joined to one cell of the other kind.
Flat space is the paper's inversion rule (H.9a 2f): diamond network, six cells around every loop.
Weight of a pattern: the full-turn rule of the second commitment. Six identical cells make one full turn,
so the weight is pure counting: a fixed number of bits for every closed loop.
Updates: two nearby connections swap partners. Nothing jumps across the network.

FILES
net.c     space and time, straight connections only.  ./net L T bitsSpace bitsTime local sweeps randomstart seed
dwell.c   same, one-tick slices, every connection must last at least K ticks.  ./dwell L T bitsSpace bitsTime 1 sweeps 0 seed K
net2.c    space only, connections may attach turned (the only curvature the ontology allows).
          ./net2 L bits local sweeps distinctNeighbours turning seed [mode]
          mode 1 lists the effect of every single change to flat space. mode 2 scrambles then cools.
          mode 3 damages at 1 bit for N sweeps then runs at the given bits:  ./net2 5 3 1 2400 1 1 seed 3 x N
net3.c    space and time with turned connections, local swaps, half scrambled start.
          ./net3 L T bitsSpace bitsTime variant(0 A, 1 B) sweeps scrambleSweeps seed
chk.py    independent loop counter used to check net.c
SWAP_COST_RULE.txt, CURVATURE_RULE.txt, HISTORY_RULE.txt   the counting rules and pass marks, written before the runs, with results added after.
logs/     raw output of the runs quoted below.
Build: gcc -O3 -march=native file.c -o name -lm

RESULTS
1. Straight connections only (flat space can never curve):
   space only: 1 bit per loop melts, 2 bits hold.
   with time and local swaps: 1 bit slowly melts, 1.1 mostly holds, 1.5 holds, 3 for space loops and 1 for time loops is frozen.
2. Swap cost. Moving two bond ends through a shared neighbour at one bit per link per tick takes 2 ticks.
   The paper's own time step for the diamond network (I.5) is 2.02 ticks. The two agree.
   With a size-based count of 0.39 channel per space loop per tick, connections must last 4 to 5 ticks to hold; 2 is not enough.
3. Turned connections (net2.c, space only, from flat, 250 cells):
   every single change to flat space loses loops (a turn loses 4, a swap loses 6 or 10).
   1 bit melts at once. 2 bits melt. 3 bits hold: six-loop share 0.988 to 1.000 over 16000 sweeps,
   0.986 to 1.000 at 432 cells, and a state with 37 percent of loops broken heals to 98 percent.
   A fully scrambled state does not recover at 3 bits.
   Counting that matches: a connection free to turn has 3 settings, 1.58 bits; two connections per cell, 3.2 bits per cell;
   flat space has 2 loops per cell.
4. The 3 is the count already used for alpha = 7: one channel around a face (time loops), three around an edge
   that lasts through time (space loops).
5. Curled networks: at 16 cells the best found has 2.125 loops per cell against 2.000 for flat (2.25 with double connections).
   Loops of four are the positively curved ones. No smooth sphere has been shown.

OPEN
- The turning rule is an addition made here. The paper names holonomy data but does not define it.
- The history version at 3 and 1 is undecided (see the correction above).
- The toy cannot tell 3 from 5.
- By sizes, three channels on a space loop would need a time step near 8 ticks, against 2 from item 2.
- Turning between steps costs 2/3 bit (Regge count of the cone it makes at the shared face). Reasoning in HISTORY_RULE.txt.
  Open: whether a connection may turn by itself at all, or only as part of a swap.
- Sizes are tiny (250 to 686 cells) and most settings have one run.
- None of this bears on the 260k CDT runs.
