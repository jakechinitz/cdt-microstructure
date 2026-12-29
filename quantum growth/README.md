# The quantum growth operator

Work of 26 December 2026, 15:00 to 17:30. Version C of the three on the [front page](../README.md).

A region is a **line** of cells that can get longer or shorter. Every step adds or removes one cell, and the reverse step has the same strength, so nothing is lost. `V` is the number of cells, `A` adds and removes one cell, `q` is the price of a cell: `H = qV − A`. The two ends of the growing range, `q = ±2g`, are called the **edge**. Being near the edge is what small dark energy looks like here.

## What holds

| Result | Status | Where |
| --- | --- | --- |
| Large, smooth, phase-aligned starts expand, with a formula for the size and no growth rate put in | GPT. Proof for the reduced operator on any network with a fixed number of neighbours, plus exact checks on two lines | [`GPT/Three dimensional growth`](<GPT/Three dimensional growth/RESULT.md>) |
| Near the edge the growth rate goes as √(dark energy), as in Einstein's equation | Exact for even lines. Two lines with uneven strengths follow the predicted rate within 10% up to 0.97 of the edge | [`Claude/Moving shapes`](<Claude/Moving shapes/RULE.txt>) |
| A new cell put before or after an old one makes two different pasts with one present | Exact on the links (Claude). Matching boundaries and lengths in four dimensions for two examples (GPT) | [`Claude/Before or after`](<Claude/Before or after/RULE.txt>), [`GPT/History counting`](<GPT/History counting/RESULT.md>) |
| The nearby-rank rule keeps seven lines (each with six neighbours, as in the web) growing and evening out | Exact runs at 0.85 and 0.93 of the edge. Times 4.1 and 2.7 | [`Claude/Nearby ranks`](<Claude/Nearby ranks/RULE.txt>), [`GPT/Port returns`](<GPT/Port returns/RESULT.md>) |
| Layers of new cells that keep going hold their extra space | Built and measured | [`web/Continuing layers`](<../web/Continuing layers/RULE.txt>) |

## What does not hold, or is open

- The operator says nothing about dimension. It works the same on a chain.
- With the earlier rule (strength = net new links) space fills layer by layer, and the layers throw growth back. A formula for when this happens was tested on six new cases and got all six right. See [`Claude/Seven lines`](<Claude/Seven lines/RULE.txt>).
- Seven lines at 0.97 of the edge, from a small start, shrank. A larger start was not run.
- From the barest start (no extra cells) a 14-site web returns to where it began.
- Unevenness fixed in place stops growth ([`Claude/Smooth strength`](<Claude/Smooth strength/RULE.txt>)). A local rule does not produce that kind.
- The web's own weight gives no preference for smoothness (GPT, 0.95 to 1.00 across its tests).
- The strength rule, the start, and volume and time as physical quantities are assumed. The full list is in [`final build`](<../final build/README.md>).

## GPT, in order

| Folder | Question | Outcome |
| --- | --- | --- |
| `Partial layers` | Can layers grow a piece at a time, and does volume then grow? | Pieces fit. Patches that end give their volume back |
| `Persistent fronts` | What if new links stay open? | Growth, but slowing down. Growth inside the bulk can be exponential |
| `History counting` | Do "before" and "after" count as two pasts? | Yes, if both are allowed and nothing records which |
| `Valley test` | Does the paper's weight prefer filling gaps? | No |
| `Vertex inversion` | What rule would? | Strength equal to net new links. A postulate |
| `Return phase` | What is the energy of doing nothing? | Two consistent answers |
| `Port returns` | Can the price come from counting ports? | Yes, with a postulate. Gives the nearby-rank rule |
| `Three dimensional growth` | Which starts expand on a 3D grid? | Large, smooth, phase-aligned ones |
| `Integrated geometry` | Can the shapes be summed over while space grows? | The refill rule passes length scaling, the split rule fails |
| `Angular feedback` | Does the angle rule steer the shape? | No. Once every region is filled it only acts as a price per point |

## Claude, in order

In each folder `RULE.txt` has the question and pass marks, written before the run, then the results with failures. Scripts were moved here from a scratch folder. The ones that use the web find it at `../../../web`.

| Folder | Question | Outcome |
| --- | --- | --- |
| [`web/One cell at a time`](<../web/One cell at a time>), [`web/Crossing layers`](<../web/Crossing layers>), [`web/Continuing layers`](<../web/Continuing layers>) | Do partial, crossing and open-ended layers exist as proper webs? | Yes, except three directions meeting at one event, which is not solved |
| `Before or after` | Two pasts or one? | Two. The number of new places depends on the shape |
| `Layer shape` | Do new places run out? | No. At least one per cell on average |
| `Smooth strength` | Does unevenness trap growth? | It does if it is fixed in place. Shrinking like 1/√size is the borderline |
| `Valley factor` | Is a bonus for filling gaps needed for new places? | No |
| `Moving shapes` | And if unevenness follows a local rule? | Growth at the predicted rate, but sometimes lopsided |
| `Even growth` | Does GPT's net-link rule make growth even? | Yes on two lines |
| `Seven lines` | And with six neighbours each? | It stops, because of layers |
| `Nearby ranks` | Does GPT's newer rule avoid that? | Yes. One pass mark missed |
| `Solver and loop` | Is there a cheaper way to store many regions at once? | Yes for up to four (6, 8 and 12 plain products for 2, 3 and 4 regions). Larger is not known |

## Set aside

Not needed to match CDT, and not being worked on now.

| Folder | Outcome |
| --- | --- |
| `Claude/Start phase` | A smooth start with all-positive signs grows too, and faster |
| `GPT/Record root` | An empty past does not choose the signs of the start. An energy condition gives an expanding and a contracting half |
| `Claude/Records` | Recording the size at every step still gives growth, but the rate no longer follows dark energy |
| `GPT/First export` | A record that keeps coherence cannot say which geometry was there. That needs a shared pool of places, an extra assumption |
| `Claude/Leak` | A leak has to be smaller than the dark energy itself, or it sets the growth rate. Recording only the total number of renewals does no harm |

## Left out

Matrices, zip files and tables that the scripts make again: the `.npz` files over 200 kB, the time tables of `Partial layers`, and the largest fillings of `Valley test` and `Three dimensional growth`. Claude reran a few key scripts of his own from this copy and got the logged numbers. GPT's scripts were not rerun from this copy.
