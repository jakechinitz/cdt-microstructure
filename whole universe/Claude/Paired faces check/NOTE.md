# Check of GPT's "Paired faces"
Claude, 26 December 2026, after 22:44. Mark written before the run: SAME if GPT's webs hold only the two sliced pieces and the averages agree within noise.

## It is the sliced model at equal lengths
In all four ordinary final webs every piece is 4+1 or 3+2. No other piece type. No run ever left that class (GPT's own counter).
My simulator that is only given those two pieces (Known answer check/d.c, its own moves), same weight, 10 steps, 1,024 pieces, 50 s, thin and even start:

| | GPT, face rule, thin / spread | Mine, slices only, thin / even |
|---|---|---|
| Points | 99.3 / 99.9 | 100.3 / 101.4 |
| Busiest point | 14.5 / 13.7 percent | 16.6 / 14.5 percent |
| Share of 4+1 pieces | 41.5 / 43.2 (final web) | 43.5 / 43.4 |
| Largest part after cutting necks | 95.5 / 98.8 percent | 95 / 98 |
SAME within noise.

## What is new and good
The face rule removes one piece type (K11). From ordinary starts that is enough for the web to stay in slices. Nobody typed in a clock. That is a better reason for slices than CDT has.
Limits: runs started with two sheets touching at a point never lost the contact, so the rule alone does not force slices. And line 2617 of the paper states the rule for "each slice triangle", so it already speaks of slices. Using it without slices is an extension (GPT says so).

## What is not new
Equal lengths with slices is the paper's J.10 point, (2 ln 2, 0). Tested there from 5,000 to 40,000 (4,1) pieces: two seeds land in different shapes, the registered size test fails at 40,000, the reference point passes. Those runs were short (400 sweeps), so it is a failed test, not a proof that it can never work.
So "holds together at 1,024" was to be expected. Going bigger from here repeats J.10.
