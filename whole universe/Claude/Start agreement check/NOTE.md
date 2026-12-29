# Do the starts really disagree? Check of GPT's Free shortest loop, 26 Dec 2026, from 23:09

GPT's loop.c with one edit in my copy (layer count of the thin start read from an environment variable). GPT's folder untouched.

## 1. The disagreement at 1,024 is slow wandering, not shown to be memory of the start
- GPT's contact B starts at a busiest-point share of 13.6 percent, like thin, and reaches 20.6 by the end. Contact A and B start at distance 10.9 and 11.2, like thin (11.5), and drift down.
- Settling (autocorrelation) time in GPT's late halves: busiest share 370 to 800 sweeps, distance 170 to 620, unsliced share 320 to 720. The late half is 3,000 sweeps, so about 4 to 18 independent looks per run.
- 512 pieces, four starts, about 14,000 sweeps each, second-half means (thin, spread, contact A, contact B):

| quantity | thin | spread | contact A | contact B | gap between classes | gap within a class | R-hat |
|---|---|---|---|---|---|---|---|
| busiest % | 20.90 | 18.88 | 19.09 | 16.71 | 1.99 | 2.38 | 1.28 |
| distance | 9.79 | 9.84 | 9.98 | 10.20 | 0.28 | 0.22 | 1.18 |
| unsliced % | 35.18 | 29.26 | 34.32 | 24.36 | 2.88 | 9.96 | 1.27 |
| points | 66.51 | 66.44 | 66.81 | 66.71 | 0.29 | 0.11 | 1.02 |

Against RULE.txt (busiest, distance, unsliced): two pass, distance misses narrowly. The class order for busiest share and distance is the reverse of GPT's at 1,024, which a memory of the start would not do. R-hat is still above 1.05. Verdict: NOT SETTLED YET. Neither agreement nor disagreement is established.

## 2. The touching count already agrees
Late mean touching points at 10 layers: GPT's four runs 6.1, 5.1, 6.1, 6.5. Mine at 512: 6.0, 6.3, 6.4, 5.4. At 5 layers, 512 pieces: 3.0, 2.8. So about 0.6 per layer, at 512, 1,024 and (previous check, one run) 2,048 pieces.

## 3. Returning to a fully layered web
RULE mark was 10 or more returns at 5 layers. NOT MET: one return (sweep 12,770, after 12,767 sweeps in contact) in one run, none in the other. The state can be reached with a free loop, but it is rare. The count itself moves freely (1 to 6 at 5 layers, 2 to 10 at 10 layers).

## 4. J.10
The paper's equal-length sliced test used 400 sweeps and two seeds that landed in different shapes. It says longer runs from both starts are the test. The reference point passing under the same 400 sweeps does not show that the equal-length point had settled. Sweeps are defined differently there, so the numbers cannot be compared directly.

Limits: 50 seconds per run. Pieces per layer at 512 with 10 layers are few, and those webs still split (largest part 66 to 89 percent at the end). No de Sitter measurement.
