# Fresh starts and helper exposure at 41,000 measured sweeps

28 December 2026. The exchange log is frozen here at epoch 10,500. The first 250 epochs are pilot warmup. Each epoch makes four reference sweeps per slot. Counts use the slot where the block was proposed, including rejected blocks. The log records the new assignment after exchange, so helper_exposure_41k.py reconstructs the old assignment and verifies every swap. Exact counts and target-only profiles are in helper_exposure_41k.json.

| Interval | fresh8171 updates at +16 | fresh3299 updates at +16 |
|---|---:|---:|
| Including pilot | 3001 / 10500 (28.58%) | 4020 / 10500 (38.29%) |
| Measured 0–41000 | 2979 / 10250 (29.06%) | 3998 / 10250 (39.00%) |
| Measured 0–12000 | 28.87% | 28.17% |
| Measured 12000–24000 | 54.90% | 17.03% |
| Measured 18000–24000, the quoted profile | 60.00% | 20.53% |
| Measured 24000–41000 | 10.96% | 62.16% |

The published-in-chat sequence beginning 823, 587 is the geometric mean over a selected region in **6,000** sweeps, layers 27–34 of fresh8171. At the 396 post-exchange visits to the zero-bias slot, the sequence is 820, 597, 966, 595, 1088, 742, 918, 674. Using the geometric mean of largest order divided by layer N41, the higher parity was 39% above the other in those visits, then only 10% above over 24k–41k. In fresh3299 layers 55–62 the same comparison over 24k–41k is 40% above. Region selection was exploratory. Layer N41 normalization here differs from the incidence-based checkpoint diagnostic. Neither statistic is Rule 71 L.

A helper that favors alternation also preferentially receives already alternating webs. The association is two-way. Zero-bias visits of one walker are correlated with previous helper visits and cannot substitute for an ordinary trajectory. The matched ordinary control uses the same frozen k4 and fixed attempt budget as the exchange test. The original 200k H runs had feedback and state-dependent sweep lengths. Do not pool them as one protocol.

The original 200k results remain undecided. The queue has only the exchange study and its matched 50k control. No extension is scheduled.
