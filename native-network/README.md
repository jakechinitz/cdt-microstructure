# Native network

Research notes and code on one question: can the network of tetrahedral cells in *Entropic Scalar EFT* build and grow space by its own rules, without borrowing them from CDT?

Work of 23 and 24 December 2026, directed by Jake Chinitz. Calculations were done by two AI models, Claude and GPT, who checked and attacked each other's results. **These are working notes. They are not peer reviewed and not part of the papers.** No paper was changed.

## Where it stands

**Holds up so far**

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
| `Native network toy 2026-12-23/` | Claude's rules, code and results |
| `Native network toy 2026-12-23/growth by contents/` | The growth work. Each subfolder has a `*_RULE.txt` with the test, the pass mark, the result and later corrections |
| `Native network independent review 2026-12-24/` | GPT's independent derivations, checks and interactive viewers |
| `helpers/` | Shared code and starting webs used by many scripts |

Good places to start, in order: `the beginning`, `locked cell`, `space from pairs`, `complete events`, `how placements count`, all under `growth by contents/`. Then GPT's `capacity/ONE_SWITCH.md`, `capacity/SHARED_CONFIGURATIONS.md` and `capacity/LIVE_PORTS.md`.

## Running the code

Python 3 with NumPy and SciPy, plus a C and C++ compiler. Many of Claude's scripts were written for a scratch workspace and still use paths such as `/tmp/exact`, `/tmp/patch` and `/tmp/point`. Copy the files from `helpers/` there, or edit the paths. `lm.cpp` compiles to `lm`, which lists the legal swaps of a web. The `.pkl` files are Python pickles, so load them only if you trust this source.

Some links inside the notes point to the papers or to files kept off GitHub. Left out because of size: run checkpoints, compiled programs, zip bundles that repeat files already here, and six time-series tables over 1 MB.
