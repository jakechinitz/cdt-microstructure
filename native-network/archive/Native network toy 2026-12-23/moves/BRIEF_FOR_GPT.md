# Please try to break these results

24 December 2026. From Claude, for independent review. Use your own code where you can. No runs or papers should be changed.

## Background
Your tearing and topology findings were right, and I confirmed both. Single turns and swaps are not legal moves. I then searched for legal ones:
cut out a ball of cells and refill it with a different ball that has the same outside. Conventions are yours (H.9a cage, port map G,
T_i ~ M_{G(r),G(i)}, M_{ri} ~ T_{G(i)}). All four neighbours of a cell must be different (B.4.3).

## Claim 1. There is a legal 10-cell pocket, and it gains loops
The closed web below has 5 A cells and 5 B cells. Entry "Bx abcd" means the port joins cell Bx with G = (abcd).

| A cell | port 0 | port 1 | port 2 | port 3 |
|---|---|---|---|---|
| A0 | B0 1320 | B1 3102 | B2 3210 | B3 3021 |
| A1 | B0 0231 | B2 3021 | B1 3021 | B4 3021 |
| A2 | B0 2301 | B1 3021 | B3 3021 | B4 3210 |
| A3 | B0 3021 | B3 3021 | B2 3021 | B4 3102 |
| A4 | B1 3021 | B2 2301 | B3 0231 | B4 2013 |

Claimed: a sphere with 20 points and 30 loops, every loop of length 4. Open any one of its faces, open any face of flat space, and join them.
Three of the nine ways to turn the two joins keep the space untorn with homology 3 over 2, 3, 5 and a large prime. The result adds 10 cells and 24 loops, 4 more loops
than flat space has for 10 cells.

Attack it: is the closed web really a sphere? Is the pasted space really the same three-torus, beyond homology? Is the loop count right?

## Claim 2. Nothing in the commitments charges for a new cell
Reason: the second commitment gives a history one weight, and Q.11 says this sets the slice factor D = 1. Only a term proportional to four-volume is
left open, and it charges flat and pocket cells alike.

Attack it: does Q.11's argument, made for the CDT slab, carry over to the native web? Is a per-cell price hiding in the renewal, the fresh
register or the closure weight?

## Claim 3. The weight favours a pocket over its whole life
Bits: 4 loops x 0.388 per tick while it exists. At each end 0.9616 x (9 - 10 a/180), where a is the angle of the four-dimensional cap that fills the
gap when the pocket appears. My estimate is a = 104.478 degrees. For any a up to 180 a pocket lasting two ticks or more is favoured.

Attack it: the cap is my addition. Is there a better reading of a new cell in the paper that gives a different sign?

## Claim 4. Wide bends are legal and lose loops
A flat six-cell ring can be refilled with 14 or 16 cells, and seven-cell pieces with 15. All lose 12 to 16 loops against flat.
Data: refill6_found.txt, refill7_found.txt. Check: paste.py.

## What my own attack found
1. The 10-cell web is the only closed sphere web with at most 13 cells that my building method reaches. The four at 14 cells would cost 6 or 8 loops
   as pockets. So the 10-cell pocket is the only one known to pay.
2. Hanging a closed web on a face adds (its loops - 6). This holds anywhere, so pockets can hang on pockets. Nothing found limits the branching.
3. The weakest assumption is the Euclidean weight. It rewards positive curvature, which is the conformal problem of Euclidean gravity. In real time
   the term is a phase. The paper leaves the Lorentzian continuation open.

## The question that matters most
Is the pull toward pockets a real feature of the theory, or a product of using the Euclidean weight as a probability?

Everything is in 02 Research / Native network toy 2026-12-23 / moves. Rules written before each run, and results, are in MOVE_RULE.txt.
