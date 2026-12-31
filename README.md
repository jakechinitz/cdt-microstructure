# De Sitter space from four-link cells

Research code and notes for *Entropic Scalar EFT* by Jake Chinitz.

**The goal:** show an expanding, de Sitter-like, three-dimensional space coming out of the theory's own microscopic rules, with an assumption budget that stands up next to causal dynamical triangulations (CDT). We do not need to finish the whole theory first.

Work of December 2026, directed by Jake Chinitz. The calculations were done by two AI models, GPT and Claude, who checked and attacked each other's results. **These are working notes. They are not peer reviewed, and no paper has been changed.**

**Where we are (31 December):** in the current model, [`three channels`](<three channels/README.md>), universes that start flat form one hump by themselves, with about the right strength of gravity. One has passed every check written in advance. The model has one assumed whole number, r = 3, where CDT has two free couplings.

- **Gravity:** measured over predicted is **0.93** for two flat starts together, with a passing range of 0.80 to 1.25 fixed beforehand. The same test failed at r = 5 (1.66). All readings: [`GRAVITY.md`](<three channels/GRAVITY.md>).
- **"Stuttering":** the model sometimes shows the pattern CDT links to its bifurcation phase. In four related webs of 260,000 pieces, the stuttering ones kept about the same gravity, spectral dimension and spacetime distances as the calm ones. That is not proof that it is harmless.
- **Not shown:** a derivation of r = 3, good behaviour at any size, or gravitational waves.

## 1. What we are measured against

CDT assumes:

- four-dimensional building blocks
- a fixed shape (topology) of space
- a causal order and a preferred slicing into time steps
- a discrete version of Einstein's action
- a rule for counting histories
- adjustable couplings
- a switch to imaginary time for the simulation

Within those assumptions, summing over microscopic geometries gives a large de Sitter-like universe with the expected fluctuations and scaling. See the [original de Sitter result](https://arxiv.org/abs/0807.4481) and a [review](https://arxiv.org/abs/1905.08669).

CDT does not explain where capacity comes from, how time begins or why quantum mechanics works. Matching it does not require that either.

## 2. Where we stand

| Requirement | CDT | Here |
| --- | --- | --- |
| Microscopic building blocks | Assumed | Four-link tetrahedral cells, from the paper |
| Gravitational action | Assumed | Largely derived from the paper's weight, given some geometric assumptions |
| Starting geometry | Topology and dimension assumed | A postulate |
| Changing connections | Yes | Yes, in restricted families |
| Quantum evolution | Sum over histories | A reversible reduced operator |
| Exponential expansion | De Sitter shape, in imaginary time | **Derived, with conditions** |
| Space becoming smooth | Seen at large scale | Partial numerical evidence |
| Three-dimensional space while growing | Yes | Incomplete |
| Strength of gravity | One of two couplings left free to set it | **Measured, and agrees with the count** at 32,000 pieces ([`GRAVITY.md`](<three channels/GRAVITY.md>)) |
| Fluctuations and scaling | Shown | Partial. Widths grow about as expected in older webs, but single webs wander a lot |
| All in one microscopic simulation | **Yes** | **Yes at small size.** One hump from flat starts, one full pass ([`three channels`](<three channels/README.md>)) |
| Couplings | Two free numbers | One odd whole number, r = 3, assumed |

## 3. Three working versions

| Version | What works | What is missing | Start here |
| --- | --- | --- | --- |
| **A. Tetrahedral angle action** | De Sitter expansion follows mathematically | Assumes space is the same everywhere | [`growth/GROWTH_BRIDGE.md`](growth/GROWTH_BRIDGE.md), [`gravity/PATCH_RESULT.md`](gravity/PATCH_RESULT.md) |
| **B. Changing four-link web** | Local expansion, smoothing and added cells. Births and slides give both kinds of gravitational wave | Ordinary (not quantum) growth, restricted shapes, and one condition of full gravity is not met at the start | [`local growth/Local expansion`](<local growth/Local expansion/RESULT.md>), [`web/STAGE 1 SUMMARY.md`](<web/STAGE 1 SUMMARY.md>) |
| **C. Quantum growth operator** | Reversible growth, with a proven expanding limit | Assumes a suitable quantum start and a fixed map of which regions are neighbours | [`quantum growth`](<quantum growth/README.md>) |

## 4. The build

**Now: the three-channel model.** We run whole universes directly, as CDT does, with the paper's weight. At this setting it is an ordinary CDT weight whose two couplings follow from r = 3. Start with [`three channels`](<three channels/README.md>). A pair of 64,000-piece webs is running.

**Before that: five channels.** r = 5 gave smooth universes with one hump, but gravity came out about 66% too strong. It was closed on 29 December ([`five channels`](<five channels/README.md>)).

The first version, from 26 December, had equal edge lengths and no time slices. At 8,192 pieces it stopped widening and one run stuttered, so it was dropped on 27 December ([`whole universe`](<whole universe/README.md>)). In the new version time edges are longer, and layers follow from the lengths. The earlier plan is kept in [`final build`](<final build/README.md>). A direct sum over four-link webs was tried first and failed: [`four-link sum`](<four-link sum/README.md>).

It counts as a success only if these come out **together**:

- steady exponential expansion
- three-dimensional space
- space getting smoother at large scale
- distances that grow in step with volume
- quantum fluctuations of a sensible size
- the same behaviour as the simulation gets bigger
- **no** exponential growth when the vacuum term is taken away, where the model says so

## 5. Are we ahead of CDT?

- **In demonstrated results: no.** CDT has more sizes, more independent runs and published scaling. CDT has shown a large universe emerging from a microscopic ensemble. Our strongest quantum result works on a one-dimensional chain just as well as on a three-dimensional network. So exponential growth alone is not enough evidence.
- **In economy of assumptions: possibly.** The current model has one odd whole number where CDT has two free couplings. That number, 3, is a postulate. Six ways of deriving it were tried and failed ([`Deriving r`](<three channels/Deriving r/NOTE.md>)). Some things CDT puts in may be derived here. This is not established for a complete simulation. Counting our five broad postulates against CDT's seven would be misleading, because ours contain further choices. They are listed one by one in [`final build`](<final build/README.md>).

## 6. Set aside for later

These are interesting, and not needed to match CDT. They are not being worked on now:

- where unused capacity comes from, and whether it renews
- why the universe expands rather than contracts
- whether an empty past fixes the first quantum state
- the microscopic origin of every single modelling choice

The work done on them so far is kept in [`quantum growth`](<quantum growth/README.md>), under "Set aside".

## Folders

| Folder | Contents |
| --- | --- |
| [`three channels`](<three channels>) | **The current model.** Results, gravity, stuttering checks, rules and programs |
| [`five channels`](<five channels>) | The r = 5 model, closed 29 December. Its reasoning, engine source and run programs are still in use |
| [`whole universe`](<whole universe>) | The first whole-universe model, with equal edge lengths. Retired 27 December |
| [`four-link sum`](<four-link sum>) | Why summing over four-link webs directly did not work |
| [`final build`](<final build>) | The earlier plan for a unified simulation: assumptions, tests, known traps |
| [`quantum growth`](<quantum growth>) | Version C. The reversible growth operator, afternoon of 26 December. `GPT` and `Claude` have separate folders |
| [`web`](web) | Version B. Claude: births, slides, waves and layers on the four-link web |
| [`local growth`](<local growth>) | Version B. GPT: growth in three dimensions, splitting networks, a separate size at every place |
| [`gravity`](gravity) | Version A. GPT's derivation of the action |
| [`growth`](growth) | Version A. From the angle rule to expansion, uneven space, and an earlier growing-web simulation with its replay |
| [`checks`](checks) | [`LOG.txt`](checks/LOG.txt) is Claude's full record, with failures and corrections. The scripts there are from 25 December |
| [`old`](old) | Earlier work, including the CDT simulations of summer 2026 |
| [`RESULTS SO FAR.md`](<RESULTS SO FAR.md>) | Detailed result tables up to stage 1, limits, and how to run that code |

Failed attempts are kept everywhere. Large raw tables, zip files and duplicate checks are left out, so some links inside the notes point to files that are not here.
