# Long mixed run, 26-27 Dec 2026, 23:50 to 01:12

Marks in RULE.txt were written before running. Four starts, 100,000 sweeps each, 1,024 pieces, 10 layers, equal lengths, paired faces, weight 4^points, no loop hold. GPT's sampler with both of its volume moves mixed in. Code in source.tar.gz, chains in data/, scores in result.txt (judge.py), profile.py for the layer volumes.

## 1. Do the starts agree? Verdict by the rule: NOT SETTLED, by a small margin
R-hat (mark: below 1.05): hump size 1.043, distance 1.022, busiest share 1.009, points 1.012, unsliced share 1.056. Independent looks per chain: 17 to 131 (mark 100; only one entry reaches it).
GPT's own replication (different seeds, extra relocation move, read at about 89,000 sweeps, not finished) gives the same averages: hump size 0.45, 0.46, 0.45, 0.39 against mine 0.45, 0.42, 0.44, 0.48.
The disagreement between starts reported at 6,000 sweeps (R-hat about 2) was short runs.

## 2. The volume moves keep their gain
Settling of the hump size: mixed 2,600 to 3,400 sweeps, ordinary 7,800 to 8,000 (control.tar.gz, two chains of 100,000). Two and a half to three times fewer sweeps. A mixed sweep cost about 1.3 to 1.5 times an ordinary one in the reset test.
Safety check at 512 pieces: mixed and ordinary averages agree within 1.2 combined errors on points, hump size and busiest point. Weight bookkeeping: worst error 3e-13 in 4,000 checks.

## 3. Volume per layer (descriptive, since the agreement mark was narrowly missed)
Each snapshot turned so its fat side is centred, average of four chains:
41 42 51 93 190 244 175 91 54 45
One hump with a thin part, the same in every chain within 2 to 25 percent per layer. Hump size 0.45. The same layers in shuffled order give about 0.22, so it is not made by the centring.

## 4. WARNING: the hump does not widen with size
| pieces | hump volume above background 25 | width, rms layers | background = thinnest layer: volume | width |
|---|---|---|---|---|
| 512 | 263 | 2.02 | 186 | 1.50 |
| 1,024 mixed | 776 | 1.73 | 616 | 1.26 |

De Sitter needs width to grow as volume^(1/4), so about 1.3 times here. It shrank to about 0.85 times. The sizes are tiny, and centring blurs the weak 512 hump, which makes it look wider. So this is a warning, not a verdict. Paper J.10 also saw the equal-length sliced model concentrate from 5,000 to 10,000 pieces.

## Next
Width at 2,048 and 4,096 from existing code. Mark for de Sitter-like: width grows by about 1.19 per doubling of hump volume. Same or smaller width: the volume is condensing into a few layers.
