# Check of GPT's Contact bridge, 26 Dec 2026, from 22:59

GPT's sampler (window.c), one edit in my own copy: the slack limit raised from 1 to 7 so the shortest loop can go below 9. GPT's folder untouched. Equal lengths, paired faces, full angular weight, thin start, 10 layers. My own analysis script (look.py) computes the layer count D and shortest loop L from the saved frames.

| target pieces | lowest loop allowed | D | loop seen (late) | touching points | unsliced pieces |
|---|---|---|---|---|---|
| 1,024 | 10 | 10 | 10 | 0 of 103 | 0% |
| 1,024 | 9 | 10 | 9 | 2 of 100 | 5% |
| 1,024 | 7 | 10 | 7 to 8 | 6.3 and 3.9 | 15% and 11% |
| 1,024 | 4 | 10 | 6 to 8 | 3.8 and 4.5 | 10% and 12% |
| 512 | 4 | 10 | 5 to 7 | 7.0 of 67 | 32% |
| 2,048 | 4 | 10 | 6 to 9 | 5.9 of 157 | 8% |

(touching point = a point holding a piece in which all its edges are spacelike)

1. Confirms GPT: D stays 10; holding L at 10 removes all contacts; allowing 9 brings them in.
2. With the lowest limit at 4, zero moves were refused for being too short or too long, at all three sizes. In these runs the loop hold does nothing, and L settles by itself. D alone fixes the duration, and the moves conserve it.
3. Contacts do not multiply without limit. About 4 to 7 points touch at every size. The share of unsliced pieces falls with size. Against RULE.txt: part one lands between the two marks (mark was under 10 percent, seen 10 to 15). Part two passes.
4. Contacts favour the thin layers at 1,024. At 2,048 that pattern is not clear.

CORRECTION to what I told Jake at 22:49. "Slices appear when every face belongs to two cells" is too strong. The exact slices in the earlier runs were held by L = 10. The face rule gives a layer count and mostly sliced webs with a few touching points.

Limits: one minute per run, one run each at 512 and 2,048, thin start only, same two seeds reused across limits, 10 layers only. No de Sitter measurement.
