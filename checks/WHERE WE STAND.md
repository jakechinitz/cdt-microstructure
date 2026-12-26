# Where we stand

25 December 2026, evening. Covers tests 0 to 67 and the paper steps in LOG.txt and GPT's notes in `Boundary growth 2026-12-25`. No paper has been edited.

## The short version

On a regular web of cells with four links each, Einstein's law for weak gravity can be written entirely in terms of sheets. Some sheets add new cells, the others only relink. The paper's weight for closed loops is already Einstein's law at scales much larger than a step, and this is the form it takes on the web. The weight has now been worked out loop by loop on the regular web, and it agrees. With only the first kind space can expand but there is no pull and there are no gravity waves. With both, the weak-field results come out, with the paper's strength of gravity. But once the web jitters, fixed links stop gravity from reaching far. The links must be able to change. The cell-by-cell moves behind the sheets are not known yet.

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

**What was calculated.** At long wavelengths the paper's weight is Einstein's action (this is the paper's own argument, through Regge). I first wrote that action in terms of sheets (`mix.py`). The next section works the weight out loop by loop.

1. **The action becomes one mix of squared shifts: 1/4, 1/2, -1.** This is the known teleparallel form of Einstein's theory. The match, 4 parts in 10^16, checks the algebra. It is an identity, so it is not separate evidence for Einstein's law.
2. **The frame rule alone picks the same mix.** H.9a says that only relative transport between cells can be observed, so turning the frame differently at each place must change nothing. Take all mixes of the three squares that treat space and time together. Exactly one passes, and it is the same one. The three turnings of space in H.9a are enough (`frame_check.py`). GPT's qualification: this needs the transport along links to be held fixed while the frame turns, which is an extra assumption. The loop-by-loop result below does not need it.
3. **It gives two kinds of gravity wave.** Counting loops that fail to close, with one fixed cost each, gives extra waves.
4. **Half the trace comes with it.** Clocks and space around stock then change by equal amounts. The matter rule that I had chosen by hand is not needed for this.
5. **The strength is the paper's:** G0 = A_ch / (4 ln 2), which the event and volume calibration puts at 0.9975 +- 0.0010 of the measured G.

What is new is the picture: which sheets carry which part of gravity. That the paper's weight leads to Einstein's law was already in the paper. The step to the shift form holds for strong fields too in smooth space. Here it was checked for weak fields only.

**What this still leans on**

- The web has a metric: lengths and angles follow from counting sheets. For weak fields on the regular web this now works at every wavelength (next section).
- The paper's weight is for imaginary time. Going to real time is an input, as the paper says.
- The size of the volume term is a separate choice in Q.11. The vacuum density of O.3 fills it.
- Stock feels the same metric (H.9a).
- The start is a regular web in three dimensions.

**What this does to births.** Births stop being a separate law. New-room and slip sheets are the variables, and the weight decides how they move. The birth rule that spread three times faster than light is replaced, not repaired. Its results on expansion agree with this law because equal new room in all four families is exactly expanding space.

## The weight, loop by loop

By algebra, for weak fields on the regular web (`loops.py`, `loops2.py`, `loops3.py`, `reading.py`, output in `loops_output.txt`).

**What the paper already had.** Appendix H.13 does this kind of check on a cubic grid and finds Einstein's law with two kinds of wave. New here are the four-link web, the reading from sheets, the signs at every wavelength, and the failure as a tick-by-tick rule. The table was rebuilt H.13's way and agrees to 10 digits.

**How the web is cut.** The four links can be used in 24 orders. Each order gives one four-dimensional piece. Nothing else has to be chosen. Loops run round triangles between the pieces, 50 kinds per event.

| Check | Result |
|---|---|
| The flat web has no missing angle | 9 parts in 10^16 |
| Moving events about costs nothing, at every wavelength | 2 parts in 10^15 |
| Turning the four links place by place costs nothing, at every wavelength | exact, with the reading below |
| Long waves give Einstein's law with the right strength, nothing adjusted | error 0.04% at wave size 0.05, falling as wavelength squared |
| No extra free waves in the weight as the paper writes it (imaginary time) | none in 20,000 random waves |
| Used as a tick-by-tick rule in real time | **fails**: extra fast flickers, some grow by up to 10% a tick |

**The reading.** The weight needs the length of the diagonal across two links a and b. Walking the links gives a wrong cost to turnings (GPT's counterexample). Taking both links at one corner gives a wrong cost to relabelings. One reading is exact for both: use the two far sides and the angle at the near corner. In formulas, the change of the squared diagonal from x is h_aa at x+b, plus h_bb at x+a, plus 2 h_ab at x.

**What it means.** The regular web carries the paper's weight, not only a long-wave likeness of it. It is a weight on whole histories. It is not a rule for stepping from one tick to the next.

**Not covered.** Strong fields, stock, and webs that are not regular. In imaginary time one of the 11 costs has the opposite sign. That is a known difficulty of Einstein's action and is not solved here.

## Areas in whole channels

The paper counts loop areas in whole channels. By algebra (`channels.py`, `channels2.py`):

| Question | Answer |
|---|---|
| Can every smallest loop of the flat regular web have a whole number? | **No.** The areas are in ratio root 2 : root 3 : 2 |
| Does flat space stay flat with whole numbers? | Yes, exactly. Every term multiplies a missing angle |
| A still web with sharp rounding | **Fails.** Ripples of less than one channel change no number, and the weight then has exactly the wrong sign |
| The web jittering under its own weight | **Smooth gravity survives for short waves only** (see the next section). The jitter is at least 0.86 root N channels. The steps left over are below one part in a million, even at N = 1 |

Here N is the number of channels in the smallest triangle.

**The price.** The areas jitter by about 86% at N = 1, 27% at N = 10 and 9% at N = 100. So space is smooth only over regions with many channels. The paper says this too (N.10 and N.12).

**Limits.** This is an average argument for small fluctuations in imaginary time, with the one wrong-signed direction left out. It is not a full sum over histories.

## Fixed links stop gravity at long range

The question was how much the jitter shifts the strength of gravity between one cell and large scales. By algebra (`strength.py`, `strength2.py`), the first correction is not a shift of strength. It is worse.

- **The jitter notices the shape of the web.** A squeezed web is the same flat space, so squeezing should cost nothing. With fixed links it changes the weight, by the same amount at every wavelength.
- **So gravity has a finite reach.** Einstein's law holds only for waves shorter than about 1.7 root N links, where N is the number of channels in the smallest triangle. At one channel nothing is left.
- **A different way of counting lengths does not repair it.** No power of the length works. It is known that no local rule can (Dittrich, Kaminski and Steinhaus, arXiv 1404.5288).

**Why.** A web with fixed links behaves like a solid. A solid resists squeezing. If links can change, a squeezed web can slip back to even without changing the space, as a liquid does. The slip sheets are exactly those changes.

**What speaks for re-linking.** In the paper, flat scaffolding carries no weight. So in flat space every way of linking weighs the same, and slips are free. The paper's sum over histories (Q.11b) already runs over different ways of linking. This is an argument. It does not prove that the re-linked web stays three-dimensional.

**The strength of gravity.** It cannot be read from a fixed web. The companion paper's registered runs, where cells do re-link at one chosen setting, give a large-scale strength of 1.064 times the bare one, with an error of 0.089. So the two agree within the error. (An earlier version of this note quoted an old pilot value, 1.498. That is superseded.)

**Limits.** Smallest fluctuations only, imaginary time, the wrong-signed direction taken by its absolute value.

## The smallest re-linking move

By direct search (`slip.py`, `slip2.py`):

- **The move.** Twelve pieces are swapped for twelve others in the same region. One diagonal goes out and the crossing one comes in. Everything outside stays the same, it can be undone, and in flat space the paper's weight for it is exactly 1.
- **Four of these per event make one slip.** Link b then runs to where b+a ran before, and the web is regular again.
- **The cost of squeezing no longer grows.** After a full slip it is back to where it started.
- **Not shown.** Whether a web full of slips stays smooth and three-dimensional, and how often slips happen. A slip that keeps every link one tick long needs 7 or 8 moves.

## GPT's derivation, checked

`PATCH_RESULT.md` and its two companion notes were rerun here and pass. They reach the results of the last sections independently, with exact fractions. They add an exact eight-cell block of four-link cells that can carry the shapes. The derivation is conditional: it assumes a regular history, a mean count equal to the area, the smallest spread, and independent loops. It does not yet include the jitter of the lengths.

## Are we sure about de Sitter?

- **Sure, as mathematics:** if space is even, flat and three-dimensional, and the vacuum density is constant and positive, the paper's angle rule gives de Sitter expansion. GPT's `GROWTH_ANGLES.md` works this out, and the key step was checked by hand here.
- **Partly supported, for one chosen setting:** that cells free to re-link keep such a space. The registered runs show it at the sizes tried (next section). Larger sizes are open. Also open are why it expands and does not shrink, how fast new cells really appear, and the step to real time.
- **The growing-web simulation** has its rules put in by hand. The derivation does not produce those rules.

## Two neighbouring regions of different size

From the angle sum alone (`neigh.py`, `neigh2.py`, `neigh3.py`), with every block flat and nothing forcing the regions to be equal:

- **In real time they settle.** Regions that start at 1.3 and 0.7 grow at different rates. The difference falls to under 1% of its start in one and a half expansion times. The ratio of sizes stops changing at about 1.5. It does not go back to 1, and it does not run away.
- **GPT took this much further** (`Uneven growth/UNEQUAL_RESULT.md`). Three free directions, up to 20,480 layers, seven kinds of uneven start, some growing 11 times too fast in places. All seven settle to the de Sitter rate, with a curvature error of at most 0.056% on average. Rerun and checked here up to 4,096 layers. It is classical, varies along one direction, and starts out expanding. A pocket that was shrinking got worse in the short time tested.
- **The weight alone prefers bumps.** In imaginary time every pattern of unequal sizes is favoured, 20,000 out of 20,000. The pull grows with the number of channels per loop. This is a known trouble of Einstein's action.
- **So only the number of ways to build a web can keep it smooth.** That cannot be read from the angles. It has to be counted, and that is what the CDT-type runs do.

**What those runs already show.** Cells re-link there under the paper's angle rule, with one setting chosen by hand (see the next section). Shapes like de Sitter space are steady at 16,000, 32,000 and 64,000 cells, and the sign of the bad phase does not grow up to 128,000. Two things are not settled: whether the result depends on the start, and what happens at larger sizes.

## The setting of the CDT runs is a choice

The runs use Delta = 0.326. That number is not fixed by the theory. It follows from giving the side faces of the CDT bricks three channels, the first odd number above one that lets the channels of a tetrahedron pair up. The theory's own web has loops of six, and there the pairing works for any number. So the runs test that choice. They do not test the theory as such.

The angle rule and the strength of gravity it gives do not depend on this. What is missing for a full simulation is the shape of a cell in time: how long one tick is compared with one link, or a reason why it does not matter.

## Adding cells to expanding space

GPT put new strips of space into an expanding, uneven history (`Uneven growth/Cell additions/RESULT.md`). Checked and rerun here.

- **A smooth strip is absorbed.** 14% more space is added, the old region is disturbed by up to 12%, and three expansion times later 0.011% is left. The added space stays.
- **One addition of 1 to 15 cells is not.** It breaks the vacuum balance and gets worse for smaller cells. The new cells are squashed almost at once.
- **What the strip runs do not show.** The equations see layers of space, not cells. The wiring of all 344,064 cells is real, but it only marks which layers are new.
- **The curved opening is solved** (`seam_check.py`). GPT's strip left an error where space was curved at the cut. New space must copy four things there: size, rate, slope and bending. With the bending included, the error falls with the grid, and both solvers agree.

The missing step is how single additions open up into a smooth strip.

## The one question left

Which moves of single cells add up to these sheets, with this weight, on a web that is not regular? The target is now exact on the regular web: the moves must change the 15 lengths per event with the weights in `loops.py`. The smallest move is now known. What is missing is whether space made with these moves stays smooth and three-dimensional.

## What could go into the paper now

Suggestions only.
- The exact identity between the four-link rule and the linear Einstein operator, as a statement about regular webs.
- The two-polarisation count, and the conservation of the directed flow, on that web.
- The proof that four in and four out forbids growth, as a constraint on any growth mechanism.
- The 4 + 12 count: new-room sheets alone give expansion but no gravity waves and no pull, and slip sheets supply both.

- The main one: on the four-link web, the long-wave limit of the Q.11 weight takes the teleparallel form in the sheet variables, and the frame rule of H.9a allows no other quadratic form that treats space and time together.

These need no birth rule.
