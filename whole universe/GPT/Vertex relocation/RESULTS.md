# Vertex relocation works, with no clear gain over the mixed sampler

27 December 2026 · Target 1,024 four-simplices · Four saved signed starts

**Decision. Keep the existing mixed sampler for the long run.** The new proposal passed the reversal checks and moved real vertex membership between intervals. It missed the predeclared requirement to improve the broad profile on at least three starts. The current data leave the size and even the sign of the average benefit uncertain.

## Direct comparison

Both arms included ordinary grouped moves, 5,000 time-edge attempts and 14,000 simple vertex attempts every ten sweeps. The experimental arm added 100 random incidence attempts every ten sweeps. Each arm used 12 independent resets of 200 sweeps per start, 96 trials altogether. Failed searches count in the measured seconds.

The broad statistic A is the absolute first Fourier coefficient of the ten interval volumes divided by total volume. The rate is the sum of squared changes in A divided by elapsed seconds. Full profile uses the sum of squared differences in normalized interval counts after best cyclic alignment. Values above one favor adding relocation.

| Input | A rate ratio | Full profile rate ratio | Relocations accepted |
|---|---:|---:|---:|
| Thin | 1.40 | 1.27 | 50 |
| Spread | 4.36 | 1.45 | 41 |
| Contact A | 0.82 | 0.92 | 51 |
| Contact B | 0.75 | 0.69 | 47 |
| Pooled | **1.14** | **1.06** | **189** |
| Pooled 95% reset bootstrap | 0.70–1.87 | 0.83–1.33 | |

Both pooled scores exceeded one. Only two inputs improved on A. The centered A variance-rate ratio was 1.29 (0.68–2.26). RMS displacement in A was 0.05635 for the reference and 0.06189 with relocation. Total measured trial time rose from 147.14 to 155.78 seconds, about 5.9%. Two jobs ran in parallel. Intervals use 5,000 resamples within each start and method. These intervals cover variation among resets, with no allowance for changing PC load or choice of the four inputs. The apparent Spread gain has a very wide interval of 1.16–17.60.

## Search and verification

* On the 73 earlier selected contractions, a single spanning-tree draw had an estimated yield of 0.21%. Matching a donor template gave 0.71%. Both missed the 1% pilot threshold. These were preliminary destination screens.
* The common-parent retry method produced 119 fully checked moves in 1,168 trials with preselected donors. At least one worked for 51 of 73 donors. Each moved the vertex out of two intervals and into two disjoint intervals, keeping the same total four-volume and vertex count.
* With realistic donor search, the native forced-reversal audit accepted 44 relocations in 20,000 attempts. The independent reader reproduced all 44 including tree probabilities, signs and winding. All four endpoint checks passed.
* During the mixed comparison, 96,000 attempts produced 12,910 spatial edges of a selected degree, 1,898 usable contractions, 567 locally screened proposals, 366 separated proposals and 189 accepted relocations. The overall success rate was 0.197%. The independent checks of the saved endpoints, weights and volume measures passed.

The transfer is a way of sampling histories at the existing weight. It adds no new physical coupling. These short trials cannot establish effective sample counts, convergence from different starts, or de Sitter emergence. The previous failure of transfers used alone did not establish a problem for the mixed sampler. The most informative outstanding result is the separate long-run agreement check. None of its files or processes were changed.

See [method and replay](METHOD.md), [timing and intervals](benchmark.csv), [frozen comparison](NATIVE.md) and [native proposal](relocate.h).
