# Does a six-tick distance change the history?

26 December 2026 · Fixed duration and physical four-volume · Research test

**The large difference in the finite-volume windows comes mainly from two births at the same site.** Treating the geometry of that event differently changes the number of expansions followed by contractions. A strict equal-volume comparison between the two length rules is impossible in this library. The distinction matters for interpreting the result.

[Plan](PLAN.md) · [Volume profiles](profiles_20261226_100024.png) · [Main sums](windows_20261226_095645/counts.csv) · [Longer sums](long_20261226_095751/counts.csv) · [Crossed controls](cross_20261226_100827.csv) · [Single event control](single_term_20261226_100907.csv)

**Follow-up.** I also allowed delayed births. In that larger library the default rule can distinguish exactly matched histories. The first possible difference requires at least 38,068 layers. The alternative still cancels. [Proof, assumptions and explicit pair](EXACT.md)

## What was allowed

I used the existing four-family copy construction with regular spatial tori of width 4, 5 and 6. The regular sections have 64, 125 and 216 sites. A history starts and ends at width 4. It can wait one layer, add or remove one family set between adjacent widths, or go directly between 4 and 6 with any of the eight simultaneous placement classes. Each transition uses 34 layers including regular collars. The integer time span between the outermost vertices is the reported layer count D plus three. The reversible sewing convention permits missing output arrows on the time-reversed birth. This is an extra assumption about contractions and idle capacity. No rule for restoring a microscopic register follows from this test.

The baseline takes the previous maximum-determinant extension, with q(6) = 4/3. The control sets q(6) = 3/4. Only that squared Euclidean length changes. I use the previous angular log weight 0.04593 times the sum of triangle area times deficit angle. I use the counting and symmetry convention of the prior sewing calculation, following the manuscript's Q.11b. A transition between n and m with n < m has the same multiplicity factor M (m/n)^(3/2) in both directions, where M counts placements on the smaller chart. On a closed walk this reproduces the boundary group factors by splitting each boundary normalization equally. Regular waiting contributes one. A counted placement does not imply an orthogonal quantum record.

## Exact constraint

One unit of four-volume is the Euclidean volume of 24 ordinary four-simplices. For each simplex divide its Gram determinant by the ordinary determinant, take the square root and divide by 24. All entries before taking the square root are rational. Summing coefficients of each square-free radical gives an exact volume vector. Distinct square-free radicals are linearly independent over the rationals. A term proportional to total four-volume cancels at exact fixed volume.

* Every growing or shrinking transition under 4/3 has a positive coefficient of √3. The control has no √3 term. Regular waits have rational volume. There is no common exact total for a history with any transition under either rule. The common no-change history is trivial at the imposed endpoints.
* Within each rule, the original 13 columns (three waits and ten transitions) have rank 11 under duration and volume. The two independent differences exchange 152 waits at width 5 for 91 at 4 and 61 at 6, or two 1223 transitions for 1133 and 2222. Both changes preserve the angular sum exactly, by cancellation of integer hinge and wedge counts. The action cannot select among equal-volume histories in this library. Multiplicities can.
* A direct example at D = 356 uses two 45 steps, two 56 steps and two 46 steps. The two exchanges generate four count vectors. Within each rule they agree in volume and angular score. For 4/3 the volume is 48,020.927 and log weight −94.437. For 3/4 these are 47,561.271 and −126.817. The log weights here exclude multiplicity.

[Exact calculation](exact.py) · [Rank and null vectors](exact_20261226_095529.json) · [Independent checks](validate.py)

## What happens with finite volume resolution

The primary band has center 125 D and half-width 0.1% of the center. The volume fugacity is set to one inside the band. A physical volume term would still vary across the band. An excursion starts on leaving width 4 and ends at the next return. Reaching width 6 via 5 can be part of one excursion.

| Layers | Excursions at 4/3 | Excursions at 3/4 |
|---:|---:|---:|
| 136 | 1.000 | 1.000 |
| 204 | 2.000 | 2.000 |
| 272 | 2.995 | 1.999 |
| 340 | 3.000 | 1.022 |
| 408 | 4.000 | 1.526 |

At 408 layers the allowed band is 51,000 ± 51. The mean volumes are 51,018.23 and 50,991.47. There are 407,295 and 478,367 eligible count vectors. No history qualifies under both volume rules. Even the smallest per-transition volume change is 56.95 units and a return needs at least two transitions. The table therefore compares two ensembles at common resolution.

### Which part of the rule matters?

Hold the accepted list fixed and change the angular weights on those same histories. The mixed rows below are diagnostics. They do not represent a third geometry.

| 408 layers, mean target 125 | Volume cutoff at 4/3 | Volume cutoff at 3/4 |
|---|---:|---:|
| All angular scores at 4/3 | 4.000 | 4.000 |
| Switch only the same-site score to 3/4 | 1.644 | 1.661 |
| Switch everything except the same-site score | 4.000 | 4.000 |
| All angular scores at 3/4 | 1.523 | 1.526 |

The angular log weight for the repeated placement 0000 changes from +4.180 to −9.162 for one transition. Within the 4/3 volume list, changing just that term accounts for about 95% of the full shift in the mean. At targets 100 and 150 the same term still moves the result strongly, although the cutoff matters more there. The effect concerns how often these events occur. Under either consistent rule almost every weighted 408-layer history contains at least one. Counting alone gives about 5 excursions and a 17% probability of using a repeated placement. Excluding repeated placements gives 1.062 versus 1.000 excursions with the respective angular rules. The earlier construction allows repeated placements. This sensitivity does not justify vetoing them.

### Limits

At 272 layers and 3/4 the chance of exactly one excursion changes from 0.14% to 82.14% when the tolerance is widened from 0.1% to 0.5%. Adding one layer at the primary tolerance also makes one excursion almost certain. Changing the minimum transition length from 30 to 38 layers by trimming or appending regular waits changes the 4/3 mean from 3.88 to 2.00. This last check is a timing control on the counts.

The episode means come from summing the allowed counts, including all width orders, permutations of placement classes and compositions of waiting time. The curves use independent draws from those sums, with 2,048 draws per 408-layer profile. They measure intrinsic spatial section volume, a different quantity from the conditioning four-volume. The pointwise fluctuation RMS is about 67 under both rules. A smooth average over displaced plateaus can conceal irregular individual histories. The width ceiling, topology, return endpoints, and minimum spacing preclude a de Sitter scaling conclusion. The test leaves open the large-volume limit and gives no free-growth probability.
