# Gravity and growing space from four-link cells

Research code and notes for *Entropic Scalar EFT* by Jake Chinitz. The question: can a web of events, each linked to a few others, carry gravity and grow into de Sitter space, using the paper's own weight and no more assumptions than causal dynamical triangulations (CDT)?

Work of December 2026, directed by Jake Chinitz. The calculations were done by two AI models, GPT and Claude, who checked and attacked each other's results. **These are working notes. They are not peer reviewed, and no paper has been changed.**

## Stage 1, 26 December 2026

Put in the paper's weight, a positive dark energy and one rule for distance, and a web that only follows local link rules grows at Einstein's de Sitter rate, from every start tried. This is shown **to leading order, with all of space treated as one size**. It is not yet a full sum over webs. Start with [`web/STAGE 1 SUMMARY.md`](<web/STAGE 1 SUMMARY.md>).

| Result | Status | Where |
| --- | --- | --- |
| Whole births (rows of new events) exist as proper webs, and can start and end | Built, sizes 1 to 4. No impossible piece, at most four links in and out | [`web/Ending births`](<web/Ending births>) |
| Whole slides (rows that shift, no new events) exist, and can start and end | Built, sizes 1 to 3, with an exact solver | [`web/Slide puzzle`](<web/Slide puzzle>), [`web/Ending births`](<web/Ending births>) |
| Births and slides together reach every shape gravity needs. Small gentle waves come in two kinds, at light speed, in every direction | Linear algebra, and the web's own weight agrees to 0.07% at a wavelength of 100 links | [`web/Gravitational waves`](<web/Gravitational waves>) |
| With distance taken as what long waves measure, whole births give Einstein's growth term | Ratio 0.98 at the largest box (width 7). Fits put the limit between 0.96 and 1.05 | [`web/One rule`](<web/One rule>), [`web/Averaging`](web/Averaging) |
| Einstein's rate is reached from rest and from half, double and triple the rate, with the true delay of each birth | Within 1% from size 70 on. Leading order | [`web/Long lead-in`](<web/Long lead-in>) |
| The same with rows added and removed, and the births step keeping its total | 1.00 from size 70 on. Leading order | [`web/Both ways`](<web/Both ways>) |
| Every place with its own size, ordinary (not quantum) growth: the rates settle to the same value | GPT. One condition of full gravity is not met at the start | [`local growth/Local expansion`](<local growth/Local expansion/RESULT.md>) |

### Against CDT

- **Assumptions: level with CDT or fewer.** The rules hold no free number to tune, and no clock shared by all of space is needed.
- **Completeness: CDT is ahead.** It sums over whole webs. Here space is treated as one size, and only the leading quantum effect is kept.

| | CDT | Here |
| --- | --- | --- |
| Length rule | One, with a free ratio | One, nothing free |
| Time layers shared by all of space | Assumed | Not needed |
| Strength of gravity | Free number | From the paper, with two readings not yet settled (0.0459 and 0.0768) |
| Layer asymmetry | Free number | None |
| Dark energy | Tuned | Size from the paper. The left-over vacuum price is not solved (below) |
| Shape of space | Chosen | Chosen |
| Links per event | Free | At most four in and four out |
| Sum | Over whole webs, by computer | Leading order, one size |

### What is not shown

- **The left-over vacuum price.** Small slides cost thousands of times more than the dark energy term in the test runs. Reading distance with long waves shrinks this fast, but not enough unless the waves are extremely long. This is where a hidden tuning could still come in.
- **The full sum**, with every place on its own. One exact test with a single size for all of space scrambled and said nothing about de Sitter.
- **Crumpling.** Small slides pile up to about a fifth of all links. Large ones are not tested.
- **The length rule** is chosen, not derived. So is the calm branch of the births step.
- **Keeping the total** was shown for all of space at once, not built from single events.
- **Flat space** is a starting choice.

Failed attempts are kept. Births alone cannot carry gravitational waves. Raw births without the length rule fail: their growth term falls from 11.4 to 1.4 as the box widens. The full record, with pass marks written before each run, is [`checks/LOG.txt`](checks/LOG.txt).

## Folders

| Folder | Contents |
| --- | --- |
| [`web`](web) | Claude's work of 26 December: births, slides, waves and growth on the four-link web. `STAGE 1 SUMMARY.md` first, then `README.md` for a guide to the folders |
| [`local growth`](<local growth>) | GPT's work of 25 and 26 December: whole births in three dimensions, networks that split and carry waves, and growth with a separate size at every place |
| [`gravity`](gravity) | GPT's derivation of the action. Start with `PATCH_RESULT.md`, then `PAIRED_INTERFACE.md` and `PATCH_ANGLES.md`. Results of the checks are in `patch verification/verified.txt` |
| [`growth`](growth) | From the angle rule to expansion (`GROWTH_BRIDGE.md`, `GROWTH_ANGLES.md`), uneven space with an interactive page (`Uneven growth/Uneven expansion.html`), and the earlier growing-web simulation with its replay, `A growing web.html` |
| [`checks`](checks) | `LOG.txt` is the full record up to stage 1, with pass marks, failures and corrections. The scripts and `WHERE WE STAND.md` are from 25 December and older than `web` |
| [`old`](old) | Earlier work, kept for the record. `CDT simulations, summer 2026` has the simulation code, run guides and results. `first networks, December 2026` has the first networks, dropped ideas and side calculations |

## Before stage 1

### Results of 25 December

| Result | Status | Where |
| --- | --- | --- |
| The paper's angle rule, applied to a regular web of four-link cells, gives Einstein's action for weak gravity, with the paper's strength | Exact algebra. Found separately by both models. Conditional, see below | [`gravity/PATCH_RESULT.md`](gravity/PATCH_RESULT.md), [`checks/loops.py`](checks/loops.py) |
| Connected four-link cells can carry the shapes and areas this needs | Exact proof of an eight-cell block | [`gravity/PAIRED_INTERFACE.md`](gravity/PAIRED_INTERFACE.md) |
| For even, flat, three-dimensional space with a positive vacuum density, the same rule gives de Sitter expansion | Derived and solved step by step, rate within 4 parts in a million at the finest setting | [`growth/GROWTH_BRIDGE.md`](growth/GROWTH_BRIDGE.md) |
| Different expansion rates even out in this setting, both between directions and between neighbouring places. The difference falls to about 1% or less of its start. Differences in size freeze, they do not vanish | Derived from the angles and solved step by step | [`growth/GROWTH_SHEAR.md`](growth/GROWTH_SHEAR.md), [`checks/neigh2.py`](checks/neigh2.py) |
| Uneven space that is already expanding settles towards de Sitter. Seven of seven uneven starts did, including one with places growing 11 times too fast. Average curvature error at the end is at most 0.056% | Solved with up to 20,480 layers that vary along one direction. A second solver built on the angles agrees | [`growth/Uneven growth/UNEQUAL_RESULT.md`](<growth/Uneven growth/UNEQUAL_RESULT.md>) |
| A smooth strip of new space, put into an expanding and uneven history, is absorbed. The added volume stays, and the disturbance falls from 12% to 0.011% | Solved in two ways that agree. New space must copy the size, rate, slope and bending at the cut | [`growth/Uneven growth/Cell additions/RESULT.md`](<growth/Uneven growth/Cell additions/RESULT.md>), [`checks/seam_check.py`](checks/seam_check.py) |
| Webs that re-link hold steady de Sitter-like shapes at 16,000, 32,000 and 64,000 cells, at one chosen setting | Registered CDT runs, reported in the companion paper. The setting is not fixed by the theory (see below). Larger sizes and independence of the start are not settled | Not in this repository |
| A block of 15 cells can take the place of 1 with the same outside, and a finer web can be wired in and taken out again | Built and counted | [`growth/GROWTH_BRIDGE.md`](growth/GROWTH_BRIDGE.md) |
| The smallest re-linking move swaps 12 pieces for 12 others and costs nothing in flat space | Found by direct search | [`checks/slip.py`](checks/slip.py) |
| A simulated web that grows at a steady de Sitter rate | Works, with several rules put in by hand | [`growth/EXPANDING_WEB.md`](growth/EXPANDING_WEB.md) |

### What those results rest on

- A regular, flat, three-dimensional web is chosen at the start.
- The average number of channels on a loop is set equal to its area, with the smallest possible spread.
- The step from imaginary to real time is an input.
- The growth result assumes that space is the same everywhere and in all directions, and that it starts out expanding.

### What was not shown on 25 December

- **The shape of a cell in time.** The CDT runs use the setting 0.326. It comes from a choice of three channels on the side faces of the CDT bricks, and the theory's own web does not single out that number. The runs test this choice, not the theory as such. How long one tick is compared with one link still has to be derived, or shown not to matter.
- **That space stays smooth at any size.** This is the main open question. In imaginary time the angle rule by itself favours uneven space ([`checks/neigh3.py`](checks/neigh3.py)). Only the number of ways to build a web can hold it smooth. The registered runs show that this works at the sizes tried. Whether it lasts at larger sizes, and whether it depends on the start, is open.
- **That single cells can be added smoothly.** Replacing 1 cell by 15 behind the same four connections fails, and it fails worse for smaller cells. The runs that work add a whole smooth strip. Their equations see layers of space, and the wiring of the cells only marks which layers are new.
- **That every start recovers.** The seven starts were expanding on the whole. A pocket that was shrinking got worse in the short time tested. Differences in size remain after the rates agree.
- **That fixed links are enough.** They are not. Once the web jitters, gravity on fixed links reaches only about 1.7 root N links, where N is the number of channels in the smallest loop ([`checks/strength.py`](checks/strength.py)). Links must be able to change, and it is not shown that a web that does so stays smooth and three-dimensional.
- **The strength of gravity at large scales, to high precision.** The match of 0.9975 is for one cell. The registered runs give a large-scale strength of 1.064 times that, with an error of 0.089. That agrees, but it holds for the chosen setting, and only one run counted for the result.
- **How often new cells appear.** The angle rule does not produce the rules of the growing-web simulation.

## Running the code

**`web`**: Python 3 with NumPy and SciPy, JAX for some, OR-Tools for the exact solver, and a C++ compiler with OpenMP (`g++ -O3 -march=native -ffast-math -fopenmp`). Run each script from its own folder. The folders use each other, so keep the layout. The key scripts were rerun from this copy and gave the logged numbers. **`local growth`**: see the notes in each folder. Its scripts were not rerun by Claude.

For the work of 25 December:

Python 3 with NumPy, SciPy and SymPy, plus mpmath for `gravity` and Numba for the growing web. Run each script from a copy of its own folder, because some refuse to overwrite their tables. In `gravity`, start with `patch_exact.py`. In `checks`, `loops2.py` takes seconds, and `strength.py` must be run before `strength2.py`. `slip.py` searches for about seven minutes.

All of GPT's `gravity` scripts except `local_history.py` were rerun by Claude. They passed, and both tables came out identical. `growth_shear.py` was rerun too and matched apart from rounding. `Uneven growth` was rerun up to 4,096 layers and matched, and its equations were checked symbolically with `checks/uneven_check.py`. Its large snapshot files are left out, and `layers.py` makes them again. In `Cell additions`, the flat opening was rerun up to 1,792 layers, with the ball runs and the full angle sum. All matched. `checks/seam_check.py` runs from inside that folder. In `checks`, `neigh2.py` and `neigh3.py` need JAX. `neigh.py` holds the angle sum they use, and its own stepping is a kept first attempt that fails.

Some notes link to the papers or to files that are not in this repository. Large snapshot tables are left out. A few links inside the notes were changed when files moved to these folders.
