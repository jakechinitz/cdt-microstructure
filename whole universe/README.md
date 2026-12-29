# Whole universes, with no time slices

**Retired on 27 December 2026.** The current model is [`five channels`](<../five channels/README.md>). This one used equal edge lengths (r = 1) and allowed pieces that cross layers.

**How it ended:**

| Pieces | 1,024 | 4,096 | 8,192 |
| --- | ---: | ---: | ---: |
| Width of the hump, in layers | 2.9 | 4.0 | 4.0 |
| De Sitter growth from 1,024 | | 4.0 | 4.8 |

- Up to 4,096 pieces the hump widened at the de Sitter rate, and the widths from both starts agreed.
- At 8,192 it stopped widening. One of the runs also stuttered strongly: every second layer held one giant point.
- A size limit in the program was checked and is not the likely cause.
- The paper had already placed this setting on the border of the stuttering phase.

Later work is in `Claude` and `GPT`: better moves, longer runs, the stuttering check and the audit of the size limit. The rest of this page is as written on 26 December.

---

Started 26 December 2026, 18:55. It does what CDT does: set the pieces and their weight, let a computer add, remove and swap pieces, and look at the whole universes that come out.

**Status at 19:40 on 26 December: the simulator passes its small exact tests. The first universes have not settled. There is no de Sitter result.**

## What goes in

| Ingredient | Here | CDT |
| --- | --- | --- |
| Piece | Five four-faced cells meeting at an event (a 4-simplex) | The same shape |
| Time slices | None. Each piece knows its own before and after | Put in |
| Causal rule | One past and one future at every point, edge and triangle, checked locally | Follows from the slices |
| Edge lengths | All equal in size (α = 1). A postulate. GPT shows it is the only slice-free choice, given the paper's channel counting and two edge lengths | A free ratio |
| Weight | The paper's angle rule. At fixed volume and topology it is exactly 4^(number of points) | Einstein's action with free strengths |
| Topology | Three-sphere times a time circle | The same |
| Total volume | Held near a target | The same |

We do not claim fewer assumptions than CDT yet. The equal lengths, the topology and the causal rule are choices.

A slice-free version of CDT has given a de Sitter universe in 2+1 dimensions ([Jordan and Loll](https://arxiv.org/abs/1307.5469)). We know of no such result in 3+1.

## Checks on the simulator

| Check | Result | Where |
| --- | --- | --- |
| All small 4-spheres up to 8 points, without time arrows, against the known list | Pass. All 11 found, at the right odds. Repeated on the fixed code | `Claude/First build` (`t.c`, `cls.py`) |
| Odds with time arrows, against an exact list of 18 small webs | Pass. 200 million tries, within statistical error | [`GPT/Causal sampler audit`](<GPT/Causal sampler audit/AUDIT.md>) |
| Every move can be undone | **Failed in the first build, fixed.** A storage limit allowed 48 moves on one test web that could never be reversed. After the fix, 48 of 48 reverse exactly | same |
| Causal rule, checked by separate code | Pass on the webs listed in the `checks_*.csv` files | [`GPT/Corrected universe screen`](<GPT/Corrected universe screen>) |

Use [`u_checked.c`](<GPT/Causal sampler audit/u_checked.c>). Build: `gcc -O3 -march=native -o u u_checked.c -lm`. Run: `./u slices target sweeps report_every seed`.

## First universes: not settled

Three kinds of start, 512 to 8,192 pieces, 2,000 sweeps each (`summary_b0.csv`). "Busiest point" is the share of all pieces that touch one single point. If it stays high as the universe grows, space is collapsing. The mark, set beforehand, is under 5% at the largest size.

| Pieces (target) | Small start, 3 steps long | Small start, 6 steps long | Spread-out start |
| ---: | ---: | ---: | ---: |
| 512 | 26% | 19% | 20% |
| 1,024 | 23% | 17% | 13% |
| 2,048 | 17% | 11% | 8% |
| 4,096 | 13% | 11% | 6% |
| 8,192 | 9% | 8% | 3% |

- **Encouraging:** the share falls with size from every start.
- **Not a pass:** the starts disagree, and only one is under 5%. A rough dimension from how distance grows with size is 4.5, 5.1 and 2.9 for the three columns. That spread means the runs still remember how they began.
- **One cause found by GPT:** the shortest way round the time circle never changed in any snapshot checked. The moves are too timid to alter it. Starts with the same circle still differ, so it is not the only cause.

## Next

Better moves, so that a universe forgets its start. Then the shape tests that GPT fixed in advance in [`GATES.md`](<GPT/Independent universe tests/GATES.md>). A de Sitter claim needs those to pass.
