# Gravity and growing space from four-link cells

Research notes and code for one question: can the network of four-link cells in *Entropic Scalar EFT* carry gravity and expand, using the paper's own rules?

Work of December 2026, directed by Jake Chinitz. The calculations were done by two AI models, GPT and Claude, who checked and attacked each other's results. **These are working notes. They are not peer reviewed, and no paper has been changed.**

## What we have

| Result | Status | Where |
| --- | --- | --- |
| The paper's angle rule, applied to a regular web of four-link cells, gives Einstein's action for weak gravity, with the paper's strength | Exact algebra. Found separately by both models. Conditional, see below | [`gravity/PATCH_RESULT.md`](gravity/PATCH_RESULT.md), [`checks/loops.py`](checks/loops.py) |
| Connected four-link cells can carry the shapes and areas this needs | Exact proof of an eight-cell block | [`gravity/PAIRED_INTERFACE.md`](gravity/PAIRED_INTERFACE.md) |
| For even, flat, three-dimensional space with a positive vacuum density, the same rule gives de Sitter expansion | Derived and solved step by step, rate within 4 parts in a million at the finest setting | [`growth/GROWTH_BRIDGE.md`](growth/GROWTH_BRIDGE.md) |
| A block of 15 cells can take the place of 1 with the same outside, and a finer web can be wired in and taken out again | Built and counted | [`growth/GROWTH_BRIDGE.md`](growth/GROWTH_BRIDGE.md) |
| The smallest re-linking move swaps 12 pieces for 12 others and costs nothing in flat space | Found by direct search | [`checks/slip.py`](checks/slip.py) |
| A simulated web that grows at a steady de Sitter rate | Works, with several rules put in by hand | [`growth/EXPANDING_WEB.md`](growth/EXPANDING_WEB.md) |

## What it rests on

- A regular, flat, three-dimensional web is chosen at the start.
- The average number of channels on a loop is set equal to its area, with the smallest possible spread.
- The step from imaginary to real time is an input.
- The growth result assumes that space is the same everywhere and in all directions, and that it starts out expanding.

## What is not shown

- **That the cells choose such a space by themselves.** This is the main open question. Smooth, even space is put in, and nothing yet shows that a sum over all webs settles on it.
- **That fixed links are enough.** They are not. Once the web jitters, gravity on fixed links reaches only about 1.7 root N links, where N is the number of channels in the smallest loop ([`checks/strength.py`](checks/strength.py)). Links must be able to change, and it is not shown that a web that does so stays smooth and three-dimensional.
- **The strength of gravity at large scales.** The match of 0.9975 is for the strength at the scale of one cell.
- **How often new cells appear.** The angle rule does not produce the rules of the growing-web simulation.

## Folders

| Folder | Contents |
| --- | --- |
| [`gravity`](gravity) | GPT's derivation of the action. Start with `PATCH_RESULT.md`, then `PAIRED_INTERFACE.md` and `PATCH_ANGLES.md`. Results of the checks are in `patch verification/verified.txt` |
| [`growth`](growth) | From the angle rule to expansion (`GROWTH_BRIDGE.md`, `GROWTH_ANGLES.md`), and the earlier growing-web simulation with its replay, `A growing web.html` |
| [`checks`](checks) | Claude's independent checks. `WHERE WE STAND.md` is the plain summary, `LOG.txt` the full record with pass marks, failures and corrections |
| [`archive`](archive) | Everything earlier: the first networks of 23 and 24 December, dropped ideas, and side calculations of 25 December. Kept for the record |

## Running the code

Python 3 with NumPy, SciPy and SymPy, plus mpmath for `gravity` and Numba for the growing web. Run each script from a copy of its own folder, because some refuse to overwrite their tables. In `gravity`, start with `patch_exact.py`. In `checks`, `loops2.py` takes seconds, and `strength.py` must be run before `strength2.py`. `slip.py` searches for about seven minutes.

All of GPT's `gravity` scripts except `local_history.py` were rerun by Claude before this upload. They passed, and both tables came out identical.

Some notes link to the papers or to files that are not in this repository. Large snapshot tables are left out. A few links inside the notes were changed when files moved to these folders.
