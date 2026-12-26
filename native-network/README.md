# Native network

Research notes and code on one question: can the network of tetrahedral cells in *Entropic Scalar EFT* build and grow space by its own rules, without borrowing them from CDT?

Work of 23 to 25 December 2026, directed by Jake Chinitz. Calculations were done by two AI models, Claude and GPT, who checked and attacked each other's results. **These are working notes. They are not peer reviewed and not part of the papers.** No paper was changed.

## Where it stands, 25 December

The question is now narrower: how do expansion, light and gravity appear on a web of cells with four links each? Start with [`Space from bits 2026-12-25/WHERE WE STAND.md`](<Space from bits 2026-12-25/WHERE WE STAND.md>).

**Main results**

| Result | How well | Where |
| --- | --- | --- |
| Weak gravity can be written in terms of two kinds of sheet: 4 that add cells and 12 that only relink. The first kind alone gives expansion, but no pull and no general gravity waves | algebra, weak fields | `sheets.py` |
| At long wavelengths the paper's loop weight takes the known teleparallel form in these sheets: 1/4, 1/2, -1. The paper's frame rule picks the same form | algebra. An identity, so not separate evidence for Einstein's law | `mix.py`, `frame_check.py` |
| The rule that passes room between events is the metric's wave operator | exact, found by both models | `conserve.py`, GPT's `ROOM_AND_VOLUME.md` |
| Slowed clocks and stretched space around stock at rest | within 0.1% of the weak-field law | test 67c, `grav2.py` |
| Fields of stock moving at up to 0.6 of light speed | averages within 3.1% | test 67d, `grav2.py` |
| A closed space cannot grow if every event has four links in and four out | proof | `LOG.txt`, part 9 |
| Births at a fixed chance per new cell act like a cosmological constant | width within 5.9% | test 58, `order3.cpp` |
| A lossless wave rule for light on four links | exact loss-free, one speed for long waves | test 44a, `wave.py` |

**GPT's growing web.** [`Boundary growth 2026-12-25/EXPANDING_WEB.md`](<Boundary growth 2026-12-25/EXPANDING_WEB.md>) describes a working simulation that approaches de Sitter expansion. New volume can host further births, and that feedback sets a steady rate. On the largest web, with 221,184 regions, the rate came within 0.1% of the predicted value, and a test wave froze as expected, with a 1.23% error. Before this upload the smallest case was rerun from the code here and matched the saved run.

It is an effective model. The three-dimensional web, the shared clock, the birth chance, the way growth fronts add and the wave law were all put in by hand. It shows how the theory could be completed. It does not derive expansion from the theory. Open `A growing web.html` in a browser for the replay.

GPT also has a reversible version that expands from rest (`REVERSIBLE_VOLUME.md`), and an earlier Euclidean volume profile under added assumptions (its `README.md`).

**Limits**

- The start is a regular, flat, three-dimensional web. Nothing here derives three dimensions.
- The loop weight was not evaluated loop by loop on the web. Only its long-wave form was used.
- Exact conservation holds for the directed flow of stock. Tests 67c and 67d used its symmetric part, which is not exactly conserved at each turn (found by GPT in `BIRTH_RIM.md`).
- Gravity does not yet act on itself, and stock as a source is assumed.

**Open**

- Which moves of single cells add up to the sheets, with the paper's weight, on a web that is not regular?

**Tried and dropped on 25 December**

- Random webs. They blur short waves.
- Adding one bit to space itself. It gives walls and tubes.
- Fresh cells that arrive empty. Light is lost.
- Joining cells in groups of ten. It gives a branching tree.
- Swaps that carry room outward. Flat space melts or nothing moves.
- Births as a separate law. Their edges spread along links at up to three times light speed.

## Where it stood on 24 December

**Held up so far**

- **One move does everything.** Joining two spaces and rearranging one space are the same exchange of partners between two connections. Loops change by `2e - 6`, where `e` is the number of rim edges already on shared loops (GPT). Checked on 461 further moves, with no exception.
- **The smallest legal closed web is unique.** None exists with 8 cells. With 10 cells there is exactly one, with 240 symmetries.
- **A cell drawn from its four face arrows cannot flex away a fresh pocket.** Its inside angles always add to two full turns, so total bend depends only on how the web is connected. This assumes a cell has no shape beyond those four arrows.
- **How equivalent placements count.** The paper's rule (Q.11b) gives a step strength of `sqrt(m n)` for `m` ways forward and `n` ways back. Three turns of an unmarked ten-cell piece are one history, not three (GPT).

**Open, with results pointing both ways**

- **Whether space must grow.** On webs of up to 30 cells, growth appears in all six versions tried *if* history records changes in the number of cells, a reading of Appendix P.2. GPT's independent simulation, with single connections forming one at a time, finds no robust growth. This is not settled.
- **What a free pair of cells is, and why two unrelated units may connect at all.**
- **How fast space grows.** No brake has been derived.
- **Whether grown space stays three-dimensional.** The best rule looked three-dimensional up to about 1,000 cells and failed at 2,000.

**Tried and dropped**

- Balance at every cell, every point or every face as independent conditions. Each forces the empty beginning to vanish once 30-cell webs are included.
- Growth placed where bend is negative, and growth by ordinary odds. Both give hubs or thin branches.
- Cells that stretch before new ones join.
- Weighting a step by how many finished webs lie ahead. It reaches 100 percent for any target it is given, and it conflicts with "No future pull" in Section 22.
- An energy cost for opposite bends taken from the angle weight. The weight is exactly linear in the bend.

## What is here

| Folder or file | Contents |
| --- | --- |
| `Space from connected cells what we have arrived at.md` | The running summary, in plain language. Older sections are kept, so read this page first |
| `Space from bits 2026-12-25/` | Claude's tests 0 to 67 and the algebra steps. `WHERE WE STAND.md` is the summary, `LOG.txt` the full record with pass marks, failures and corrections |
| `Boundary growth 2026-12-25/` | GPT's derivations, checks, simulations and replays |
| `Native network toy 2026-12-23/` | Claude's rules, code and results |
| `Native network toy 2026-12-23/growth by contents/` | The growth work. Each subfolder has a `*_RULE.txt` with the test, the pass mark, the result and later corrections |
| `Native network independent review 2026-12-24/` | GPT's independent derivations, checks and interactive viewers |
| `helpers/` | Shared code and starting webs used by many scripts |

For 25 December, start with `WHERE WE STAND.md`, then GPT's `EXPANDING_WEB.md` and `BIRTH_RIM.md`. For the earlier work, in order: `the beginning`, `locked cell`, `space from pairs`, `complete events`, `how placements count`, all under `growth by contents/`. Then GPT's `capacity/ONE_SWITCH.md`, `capacity/SHARED_CONFIGURATIONS.md` and `capacity/LIVE_PORTS.md`.

## Running the code

**25 December.** Claude's algebra scripts (`mix.py`, `frame_check.py`, `sheets.py`, `rim.py`, `conserve.py`) need only NumPy and run from their own folder. GPT's growing web also needs Numba. From `Boundary growth 2026-12-25/`, run `python -B live_model.py NEW_FOLDER live_series.json`. All ten cases take a few minutes. `live_tensor.py` and the replay builder need the snapshot files, which are left out here and which that command recreates in full. They expect the folder to be called `expanding`, so work in a copy.

GPT's release-history checks also need `frozen_zre7.66.npy`, which is not included.

**23 and 24 December.** Python 3 with NumPy and SciPy, plus a C and C++ compiler. Many of Claude's scripts were written for a scratch workspace and still use paths such as `/tmp/exact`, `/tmp/patch` and `/tmp/point`. Copy the files from `helpers/` there, or edit the paths. `lm.cpp` compiles to `lm`, which lists the legal swaps of a web. The `.pkl` files are Python pickles, so load them only if you trust this source.

Some links inside the notes point to the papers or to files kept off GitHub. Left out because of size: run checkpoints, compiled programs, zip bundles that repeat files already here, and time series over 1 MB. From 25 December, GPT's large snapshot tables and early trial folders are also left out.
