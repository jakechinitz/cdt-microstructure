# Does crowding fade with size?

**The first-minute peak shares fall with size. The longer check reverses that trend on one start.** At 2,048 pieces the sampler spends its time in very different configurations depending on how it starts. This experiment cannot establish a size law, an equilibrium phase, or a de Sitter profile.

![Crowding, density, distance and timing traces](size.png)

## What changed

I used the collective arrow update and the 4↔6 update from Local mixing. I left the later rotation off and added no move targeting a busy point. The earlier slice-free screens without the block update are classified as restricted-sector diagnostics in STATUS.md. Claude's period-six switch-back experiment shows dependence on the starting sector over the observed times. Correct odds need independent balance checks, and global reachability remains unproved.

The 18-second pilots tested two evolved starts per setting at target 512. The score is the harmonic mean of the estimated effective readings per second on busiest share, point count, distance and timing mismatch. It optimizes computer time. It has no role in the physical weight.

| Block attempt fraction | Score | Busiest share / s | Point count / s | Distance / s | Mismatch / s |
|---|---:|---:|---:|---:|---:|
| 1/48 | 0.786 | 0.522 | 1.411 | 0.805 | 0.818 |
| 1/16 | 0.791 | 0.892 | 0.836 | 0.563 | 1.040 |
| **1/8** | **1.063** | 0.657 | 1.794 | 1.492 | 0.988 |
| 1/4 | 1.022 | 0.617 | 1.491 | 1.103 | 1.402 |

One in eight won the pilot, about 35% above the earlier frequency. The margin over one in four is small given the short pilots. The same frequency was used at every size.

## Fixed circumference, original weight

The winding-one graph circumference is ten. Each one-minute chain starts afresh. Within each pair the comparison uses the second half of the common sweep budget, rounded down to whole groups of 40. Peak is the average fraction of all four-simplices touching the busiest point. Distance counts hops across shared tetrahedral walls in the full four-dimensional web. Mismatch means the local arrows cannot be read as unit time increments inside a piece.

| Target | Start | Common sweeps | Mean N₄ | Peak | N₀/N₄ | Distance | Mismatch |
|---:|---|---:|---:|---:|---:|---:|---:|
| 512 | Thin | 12,040 | 643.6 | 14.36% | 0.206 | 21.09 | 91.7% |
| 512 | Spread | 12,040 | 642.1 | 15.13% | 0.210 | 21.76 | 91.8% |
| 1,024 | Thin | 5,000 | 1,126.1 | 14.03% | 0.198 | 32.02 | 92.2% |
| 1,024 | Spread | 5,000 | 1,133.5 | 12.55% | 0.168 | 24.39 | 77.3% |
| 2,048 | Thin | 2,520 | 2,136.0 | 12.59% | 0.169 | 41.29 | 86.4% |
| 2,048 | Spread | 2,520 | 2,152.5 | 8.94% | 0.077 | 12.43 | 3.4% |

The spread start first crossed 50% mismatch at sweep 760 at 512 and 2,320 at 1,024. At 2,048 it never crossed in either minute. The largest spread start accepted only 503 of 820,740 attempted blocks during minute one. At its first endpoint it contained zero complete five-wall spatial cross-sections of the earlier type. The thin start had 100 candidate boundaries, which can overlap. A count of candidates does not count elapsed moments.

| Target | R-hat, peak | R-hat, density | R-hat, distance | R-hat, mismatch | Peak effective samples, thin / spread |
|---:|---:|---:|---:|---:|---:|
| 512 | 1.122 | 1.037 | 1.104 | 1.021 | 24.6 / 37.3 |
| 1,024 | 2.200 | 1.855 | 2.157 | 2.107 | 4.4 / 4.0 |
| 2,048 | 2.359 | 2.326 | 2.215 | 2.258 | 9.0 / 3.7 |

None passed the preliminary 1.10 screen on all six variables. Within-chain effective counts can overstate precision when chains remain trapped. These short two-start tests cannot meet the four-start and 100-effective-sample gates. All six original endpoints passed the independent local causality, arrow, paired-wall and period checks. These checks do not guarantee global clock feasibility.

## One more minute at 2,048

I restarted from the actual saved endpoints with new random streams. On the common second-half window the thin start reached **19.9%** peak share versus **9.6%** for spread. The distances were 54.0 and 14.1 hops. Mismatch reached 91.5% and 12.6%. The final two webs had 2,140 and 2,130 pieces. The similar final sizes hide a large difference in shape.

Two implementation limits became relevant. The original block proposal skips centers with over 400 incident pieces. The tent proposal, which splits or merges a point, has a 240-piece work limit. The 400 threshold was exceeded in 57.5% of recorded samples in the thin continuation's comparison window, even though no first-minute recorded peak exceeded it. This statistic concerns samples with a point over the limit, not the fraction of blocked proposals.

I repeated the largest pair with the same initial seeds and attempt counts, raising both work limits to 1,024 and enlarging the corresponding rollback storage. The thin trajectory accepted 280 tent changes affecting more than 240 pieces in the first stage, and 225 such changes plus seven block changes above the previous center limit in the continuation. The spread trajectory accepted none above those limits. The widened trajectories have different random histories once the available proposals change. All four widened endpoints passed the independent geometry and period checks. Over each widened continuation's own final half, thin and spread had peak shares of 16.0% and 9.6%, distances of 51.5 and 12.4 and mismatches of 93.1% and 5.6%. Enlarging the buffers did not restore agreement. I would use the larger buffers going forward.

## Length sensitivity after the size screen

I scanned only the smallest target. These are 10,000-sweep runs per start, using the last 5,000. At α = 1 the complete trace matched the corresponding first 10,000 sweeps of each original size run exactly. The other two ratios relax the integer channel-area assumption. I recomputed triangle areas, angles and four-volumes and held the coefficients fixed. No ratio was selected by matching the observations.

| α | Start | Mean pieces | Mean four-volume | Peak by pieces | Peak by volume | N₀/N₄ | Distance | Mismatch |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 0.8 | Thin | 878 | 726 | 13.0% | 13.3% | 0.170 | 23.4 | 57.6% |
| 0.8 | Spread | 1,078 | 826 | 11.7% | 11.6% | 0.094 | 12.0 | 4.8% |
| 1.0 | Thin | 645 | 645 | 14.1% | 14.1% | 0.208 | 21.4 | 92.4% |
| 1.0 | Spread | 646 | 646 | 15.0% | 15.0% | 0.211 | 22.2 | 92.2% |
| 1.2 | Thin | 584 | 620 | 15.8% | 15.8% | 0.220 | 21.1 | 97.4% |
| 1.2 | Spread | 582 | 618 | 16.1% | 16.0% | 0.217 | 20.3 | 97.4% |

Maximum discrepancy in independent checks of full log weight, four-volume and weighted peak share was below 5 × 10⁻¹⁰ on the saved starts and endpoints. The soft volume target resulted in substantially different actual volumes. Distance R-hat was 1.866, 1.182 and 1.302 respectively. No setting passed the complete screen. The small peak at 0.8 does not isolate a gain from the length rule.

## Decision

Keep the original ratio as the reference and do not infer that more frequent block proposals open all sectors. The first useful question is whether the spread web at 2,048 is simply very slow to leave its starting geometry. Compare the time to cross into high mismatch and to return under the same weight, with multiple independent starts, and test sampling methods that move between sectors without changing the target. No evidence here establishes or excludes de Sitter emergence.

See METHODS.md for the action, timing conventions, tests and commands. The gate criteria, trial plan and separate scan plan accompany the results. Earlier source files and publications are unchanged.
