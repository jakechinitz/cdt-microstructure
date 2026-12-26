# Where we stand

25 December 2026, evening. Covers tests 0 to 67 and the paper steps in LOG.txt and GPT's notes in `Boundary growth 2026-12-25`. No paper has been edited.

## The short version

On a regular web of cells with four links each, Einstein's law for weak gravity can be written entirely in terms of sheets. Some sheets add new cells, the others only relink. The paper's weight for closed loops is already Einstein's law at scales much larger than a step, and this is the form it takes on the web, provided that counting sheets supplies the lengths and angles which the weight reads. With only the first kind space can expand but there is no pull and there are no gravity waves. With both, the weak-field results come out, with the paper's strength of gravity. The cell-by-cell moves behind the sheets are not known yet.

## What holds

### Gravity on the regular web

| Result | How well | Test |
|---|---|---|
| The room rule is the metric's own wave operator in link steps | exact, found separately by GPT | 67, ROOM_AND_VOLUME |
| Two kinds of gravity wave, at every wavelength | exact | 67a |
| Conservation of the directed flow of stock, also when it breaks in two (see the limit below) | 4 parts in 10^16 | 67b |
| Clock slowing and space stretch around stock at rest | within 0.1% from 6 to 22 steps | 67c |
| Same field for moving stock, up to 0.6 of light speed | averages within 3.1% | 67d |
| Push on total volume, the matter law of expansion | exact, same constant | 65 |
| Counts for light, stock at rest and moving stock | within 1.1% | 66 |

**A limit found by GPT (BIRTH_RIM, section 6), checked here.** The exact conservation in 67b holds for the directed flow: which link stock leaves by, times what it carries. Tests 67c and 67d used the symmetric part of that flow as the source, and the symmetric part is not exactly conserved at each turn of the path (`frame_check.py`). So 67c and 67d are good numerical matches. They are not yet backed by an exactly conserved source.

### Light

| Result | How well | Test |
|---|---|---|
| Lossless wave rule on four links, one speed in all directions for long waves | exact loss-free, direction error falls as wavelength squared | 44a |
| Light stretches with growing space and keeps its number | errors fall about in step with wavelength | 55 |

### Growth by births

| Result | How well | Test |
|---|---|---|
| Closed space cannot grow if every event has four links in and four out | proof, found separately by GPT | part 9 |
| Finished births give back the perfect web | exact | 38 |
| A constant birth chance gives a constant expansion rate | proof sketch and runs, 4 to 12% | 40 |
| Birth order leaves no trace, once copies are indistinguishable | exact in all tests | 57 |
| New cells with a fixed birth chance act like a cosmological constant | width within 5.9% with the corrected rule | 50, 58 |
| Renewal stops births from being undone | one in 139,000 ticks for a patch 4 wide | 47 |

The paper fixes the size of that chance, about 1.1 in 10^122, through its derived vacuum density (0.709).

## What is assumed

1. The starting web is regular, flat and three-dimensional.
2. Stock is a source of the field.
3. (No longer needed. A turn of stock counts the same on a tick and on a space link. The paper's weight now gives this.) The count 2 for released stock uses the paper's own pressure.
4. The wave rule for light.
5. In a birth, a sheet is copied with its contents, copies are indistinguishable, and a copy shares its original's weight.

## Where the two halves clashed (before the last two sections)

- A birth spreads along links at up to three times the speed of light (test 59). The room wave spreads at light speed.
- The gravity result was shown on a web where two steps in different directions give the same place in either order. At the edge of an unfinished birth they do not. GPT showed that filling in the missing links cannot repair this. The section on the edge of a birth explains why it should not.
- Room is a number on the web. It does not add cells.
- The field is weak and does not act on itself.

## Closed roads

- Random webs: they blur short waves (28).
- Adding one bit to space itself: walls and tubes (34).
- Fresh cells that arrive empty: light is lost (44b).
- Joining cells in groups of ten: a branching tree (62).
- Swaps to carry room outward: flat space melts or nothing moves (63, 64).
- The time-symmetric count alone: growth far too uneven (46).
- Reaching Einstein from order-free births alone: a hidden state of rest (59).

## Numbers that no longer count

- 0.66 and the power 0.305: from the old birth rule. The corrected rule gives 0.59, within 14%.
- 0.27 in test 39: births were lost.
- The matter law from starting births alone (48): only rough, see 52.

## What the edge of a birth is (on paper, 25 December, late)

The question was whether the broken squares at the edge of a birth are curvature. They are not. They are a shift.

1. Inside a finished birth the web is perfect, and across each new sheet it is perfect too. The metric change of a full sheet without edges is only a relabeling (its Einstein tensor is exactly zero).
2. Go once round an edge, where sheets i and k both begin. Nothing is turned. You come back shifted by one step, along link k and back along link i. In a crystal this is called an edge dislocation, and in geometry torsion.
3. The metric curvature a birth makes sits only at its edges.
4. The shift is purely sideways, with no part in time and no part along the edge.
5. The surface swept out by an edge is spacelike. That means the edge moves faster than light. This is the fault of test 59, now found at its root.

There is a known form of Einstein's theory built on exactly this: directions are carried along without turning, and all of gravity is in the shifts (teleparallel gravity). The web fits it naturally, because its four links are the directions.

Three consequences.

- Do not demand that two steps always agree. A web where they agree everywhere is flat and has no gravity.
- Ask for conservation around the shifts instead. Flow through links is already conserved at a birth.
- One birth does not match the room wave. Its change is limited to a finite region, so its total energy is zero in the weak field. The pull of stock falls as 1/distance and cannot be made by births afterwards. It has to come with the stock.

## Can four families of new sheets carry gravity? No, and here is what is missing

Weak field, worked out by algebra (`sheets.py`). No simulation.

There are 16 kinds of sheet, one for each pair: which links it lies across, and which way crossing it shifts you.

- **New-room sheets (4 kinds).** Crossing them shifts you along the same link. They add cells. The births used so far make only these.
- **Slip sheets (12 kinds).** Crossing link b also moves you one step along another link a. They add no cells. They only relink.

| | New-room sheets only | With slip sheets |
|---|---|---|
| Uniform expansion | yes | yes |
| Kinds of gravity wave | 0 in 2,000 random directions (2 only for waves running exactly along a link, one way) | 2 in all 200 directions tried |
| Pull of stock at rest | cannot be made, 7 to 97% missing depending on direction | exact |

This is why expansion worked and gravity did not. Equal births in all four families only scale space up. Scaling bends no light and carries no waves.

**The pattern around stock.** With s = GM/(c^2 r), crossing link b shifts you by s x (1 if a = b, minus 1/2 in all four) along link a. So each family gets +1/2 of its own sheets and -1/2 slip in each of the others. This is minus the matrix (1/2 everywhere, less 1 on the diagonal), the same lossless four-port matrix met as a candidate rule for waves.

**GPT was right that a birth must rearrange the links around it.** The slip sheets are that rearrangement.

**A correction.** The demand that no edge ever outruns light was too strict. The still field of stock also has edges of that kind, because its clocks run slow, and nothing travels there. What must not outrun light is a change. If all 16 kinds follow the room rule, changes go at light speed.

## What drives the slips: the paper's own weight

The paper fixes the weight of a history (Q.11): exp(b x channels x missing angle) for every closed loop, with b = ln 2 / (2 pi). It comes from the second commitment and the full-turn rule. It was not chosen to give Einstein's law on this web.

**What was calculated.** At long wavelengths the paper's weight is Einstein's action (this is the paper's own argument, through Regge). I wrote that action in terms of sheets (`mix.py`). I did not evaluate the weight loop by loop on the web.

1. **The action becomes one mix of squared shifts: 1/4, 1/2, -1.** This is the known teleparallel form of Einstein's theory. The match, 4 parts in 10^16, checks the algebra. It is an identity, so it is not separate evidence for Einstein's law.
2. **The frame rule alone picks the same mix.** H.9a says that only relative transport between cells can be observed, so turning the frame differently at each place must change nothing. Take all mixes of the three squares that treat space and time together. Exactly one passes, and it is the same one. The three turnings of space in H.9a are enough (`frame_check.py`). This does not use the angle weight.
3. **It gives two kinds of gravity wave.** Counting loops that fail to close, with one fixed cost each, gives extra waves.
4. **Half the trace comes with it.** Clocks and space around stock then change by equal amounts. The matter rule that I had chosen by hand is not needed for this.
5. **The strength is the paper's:** G0 = A_ch / (4 ln 2), which the event and volume calibration puts at 0.9975 +- 0.0010 of the measured G.

What is new is the picture: which sheets carry which part of gravity. That the paper's weight leads to Einstein's law was already in the paper. The step to the shift form holds for strong fields too in smooth space. Here it was checked for weak fields only.

**What this still leans on**

- The web has a metric: lengths and angles follow from counting sheets. Whether the sheets supply the weight's own angles loop by loop, and not only at long wavelengths, is open.
- The paper's weight is for imaginary time. Going to real time is an input, as the paper says.
- The size of the volume term is a separate choice in Q.11. The vacuum density of O.3 fills it.
- Stock feels the same metric (H.9a).
- The start is a regular web in three dimensions.

**What this does to births.** Births stop being a separate law. New-room and slip sheets are the variables, and the weight decides how they move. The birth rule that spread three times faster than light is replaced, not repaired. Its results on expansion agree with this law because equal new room in all four families is exactly expanding space.

## The one question left

Which moves of single cells add up to these sheets, with this weight, on a web that is not regular? This includes the loop-by-loop check above. If it fails, the web is not a realization of the paper's weight, and only the long-wave match remains.

## What could go into the paper now

Suggestions only.
- The exact identity between the four-link rule and the linear Einstein operator, as a statement about regular webs.
- The two-polarisation count, and the conservation of the directed flow, on that web.
- The proof that four in and four out forbids growth, as a constraint on any growth mechanism.
- The 4 + 12 count: new-room sheets alone give expansion but no gravity waves and no pull, and slip sheets supply both.

- The main one: on the four-link web, the long-wave limit of the Q.11 weight takes the teleparallel form in the sheet variables, and the frame rule of H.9a allows no other quadratic form that treats space and time together.

These need no birth rule.
