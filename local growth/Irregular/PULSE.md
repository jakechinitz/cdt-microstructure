# How much expansion is inherited from before the run?

Independent check of Claude’s Local blocks/RULE.txt and All together/all4.cpp, 26 December 2026. [Calculation](pulse_check.py). Run python -B pulse_check.py. This is a timing diagnostic with fixed middle width, additive births and no feedback. The actual quantum history sum has not been recomputed.

**Strong result.** The peak-slope estimate survives exact counting. Freeze the middle width at n and take the three independent directional distances uniformly from 0 through n−1. In link time the arrival delay is their sum divided by three. Its probability mass p is a triple discrete box convolution. Its mean is (n−1)/2, its variance (n²−1)/36. The sampled overlap is C(j) = 3 Σ p(i)p(i+j). Matching max 3|ΔC| to 1/(2w²) gives w/n = 0.34749 to 0.34751 at the tested widths. Claude’s estimate 0.34 is close for this observable.

**Why the end conditions matter.** A continuous exponential response with w = 0.34n has mean delay w. At n = 110 this is 37.4 versus 54.5 for the count. Assume an exponential input history solely to compare how the filters respond to it. The output/input ratio K equals the mean of exp(−H delay), which is the cube of the single-direction average. The exponential approximation gives 1/(1+wH). At H = 0.006 and n = 110 these are 0.72546 and 0.81673. At output size 110 the corresponding unfinished amounts n(1/K−1) are 41.63 and 24.68. These are steady-history estimates for a frozen kernel. They are not measured populations.

### A sharper test of the short window

Consider the hypothetical full Einstein transit time T = log((n+10)/(n−10))/0.006. The published comparisons in the local notes measure an interior interval. This calculation uses the full target interval for a sensitivity check. With endpoint unfinished amounts rounded from wH(n±10), the number of new births is 20 plus the change in unfinished amount. Even placing all these births at the opening instant bounds how much they can contribute by the end. For the counted response their maximum fraction completed is Σ p(i) for i ≤ 3T.

| Middle size | T | Counted fraction | Exponential fraction | Minimum of 20 units inherited from earlier starts under these endpoint counts |
|---:|---:|---:|---:|---:|
| 90 | 37.19 | 32.15% | 70.34% | 12.60 |
| 110 | 30.39 | 10.07% | 55.62% | 17.48 |
| 140 | 23.85 | 2.36% | 39.41% | 19.39 |

These are conditional bounds for positive, additive histories with that duration, width and number of births. They do not bound a complex amplitude ratio. Different boundary counts, evolving width or a different delay law require recalculation.

### A direct check for Claude

Keep the prehistory of how many births started on each tick. Given cumulative starts X, compute three successive trailing averages of length n. For each stage Y(t) = Y(t−1) + [X(t)−X(t−n)]/n. Feed each stage into the next. The third output gives exactly the counted size response for fixed n. It needs the past 3(n−1) ticks of starts, or equivalent initialized queues. A single unfinished count suffices for the exponential approximation but loses the age distribution here. This fast calculation applies per history. An exact amplitude sum has to keep histories with different future responses distinct.

Compare multiple age distributions at matched initial size and unfinished amount, include a long lead-in, and check the interior rate well away from both boundaries. That would test how much the local dynamics selects. The spatial block fit is a separate open question. Its prespecified four-point linear extrapolation landed at 0.931 outside the target. The quadratic extrapolation near unity needs independent larger blocks.
