# The unified build (earlier plan)

**Superseded on 26 December, 18:55, by [`whole universe`](<../whole universe/README.md>).** Kept for its list of assumptions and traps.

**Status, 26 December 2026: being prepared by GPT. Nothing has been run.** This page fixes what goes in and what counts, before there is a result. The plan is GPT's. The notes on traps and the ledger of choices were added by Claude from the tests so far.

## Frozen assumptions

1. A geometrically consistent starting web: three-dimensional, built from tetrahedral four-link cells.
2. The paper's gravitational weight and vacuum term.
3. The reversible, local rule for adding and removing cells.
4. Background renewal that keeps quantum coherence.
5. A broad starting quantum state with its phases lined up.

## What those five contain

| Choice | Where it comes from |
| --- | --- |
| Four links per cell | The paper |
| Weight of a history (area times missing angle) | The paper. The strength has two readings, 0.0459 and 0.0768, not yet settled |
| Size of the vacuum term | The paper gives the dark energy. How it sets the price in the growth operator is **not** derived |
| Starting web and its dimension | Postulate |
| Strength of adding a cell: `h [(k+1) + ½ Σ min(k+1, neighbour)]` | Postulate. Needs equal strength for every port, used or not, and an even split of each port between two uses |
| Every place to insert a cell counts as its own past | From the paper's counting rule, by our reading |
| Renewal exports the same thing whichever geometry was there | Postulate. The paper gives only 0.0006 of the interference left after one extra renewal in one worked example, and calls the general case an additional condition |
| Broad, smooth, phase-aligned start | Postulate |
| Number of cells = physical volume, and step parameter = physical time | Not shown |

## Tests

The build has to pass these together. **The numbers for pass and fail must be written here before the run.**

| Test | Pass mark |
| --- | --- |
| Steady exponential expansion | to be fixed |
| Three-dimensional space: how volume grows with distance, measured on the web itself | to be fixed |
| Smoother at large scale | to be fixed |
| Distances grow as the cube root of volume | to be fixed |
| Quantum fluctuations | to be fixed |
| Same result at larger sizes and looser cut-offs | to be fixed |
| Control: no exponential growth without the vacuum term | to be fixed |

## Traps found so far

Each cost us at least one wrong conclusion. Details are in [`quantum growth`](<../quantum growth/README.md>).

- **Zero dark energy is not zero price.** In the growth operator `H = qV − A`, growth switches off at the edges `q = ±2g`. The middle, `q = 0`, is where it is *fastest*. The control has to sit at the edge.
- **Growth does not show dimension.** The same law holds on a chain and on a cubic grid.
- **The older "net new links" rule locks space into layers** and stops growth. Use the nearby-rank rule.
- **Seven lines, the true neighbour count, close to the edge is unproven.** At 0.97 of the edge a small start shrank. Estimated smallest safe sizes for a start with alternating signs: 13 units a line at 0.97, 70 at 0.99.
- **A start with every height exactly known does not grow.** It has to be smooth in size and shape.
- **An average can hide two outcomes,** one expanding and one contracting. Report the whole distribution.
- **Limits on size and on height differences can look like physics.** Repeat with both loosened.
- **Do not count the weight twice.** The paper's weight is the whole weight of a history. A growth strength on top of it has to be the same thing in real time, or replace it.
- **Recording the size at every step breaks the link between growth rate and dark energy.** Growth goes on, at a rate set by the step length.
