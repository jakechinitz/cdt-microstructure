# Space from connected cells: what we have arrived at

Dec 24, 2026 · @Jake

## In short

Space is the map of which cells share faces. One shared face is one relation, one bit of entanglement and one fixed patch of area. Cells come from an unlimited pool of unconnected cells, and the first stable connections are the beginning.

Matter forms once and then stops. Space keeps growing as fresh cells join. Growth needs no rule from outside: the contents of space set it through one balance. What remains is to show that the cell network keeps that balance.

- **Where the picture comes from.** Almost all of it is the paper’s own statements. One claim is new: the pool. It fills a gap the paper names in Appendix P.9.
- **What the simulations add.** With only legal moves and the paper’s loop weight, connected space leans toward staying smooth. These runs keep the number of cells fixed, so they do not test growth.
- **What was set aside.** The fixed CDT setting (Δ = 0.326) is not taken as the theory’s own rule. The large CDT runs are paused at about 75%.
- **Paper status.** No paper has been edited. Everything here lives in research notes.

## The picture from the beginning

Nothing sits outside this list. There is no container, no outside clock, no hidden archive and no price or budget set from outside.

1. **The pool.** Cells are unlimited in number. A cell with no connections has no relations, so it is nowhere and at no time.
2. **The beginning.** The first stable connections are the beginning. “Before” them is not an earlier time, because nothing holds a record of it.
3. **Space.** Space is the map of shared faces between connected cells. A cell is four shared faces closing up.
4. **How much space.** One shared face carries one bit and the area 4 ln 2 L\*². Area, volume and horizon capacity are all counts of shared faces. N cells have 2N of them.
5. **Time.** A tick is an event: a fresh state comes in and the old state goes out to history. Time is chains of events, and the longest chain between two events is the time between them.
6. **The past.** The past is the set of records the present still holds. History is not space.
7. **Matter.** Matter is capacity that stays committed while everything around it renews. Its mass is the entanglement it commits.
8. **Matter stops.** Committed stock forms once, on net charge that has no label yet. It fills to a cap of 5.333 per unit of baryonic mass, and nothing is recruited afterwards.
9. **Space keeps growing.** Every cell’s four faces are already taken, so more space always means new cells. Growth is a fresh cell joining with no old one going out. It runs the same way as time’s arrow.
10. **What a history weighs.** A history has one weight. Each closed loop of connections counts 0.388 bit per tick, measured from flat space, which has two loops per cell. A change of partners counts about one bit against.
11. **Nothing set from outside.** There is no price for joining, no budget of events and no outside clock. How long a moment lasts at a place is part of the history.
12. **The balance.** At each place, contents plus ripples equal the bend plus the square of the growth. Empty flat space without ripples has none of the four. This is Einstein’s constraint counted in cells, and it is what sets how fast space grows.

## What fixes each piece

Each piece of the picture has a source and a grade. Section numbers refer to the full paper, *Entropic Scalar EFT*.

| Piece | Source | Grade |
| --- | --- | --- |
| Space is counted in shared faces | Q.11, H.9a 4a, C.8 | Follows from the face-wise lock, which the paper lists as a premise. The G result (G0/G\* = 0.9975 ± 0.0010) rests on it. |
| One bit and area 4 ln 2 L\*² per shared face | Q.11, F.5 | Exact within the second commitment |
| A tick replaces the old state with a fresh one that remembers nothing | H.4, H.8 | Derived |
| The old state goes to history | H.8, P.2 | Derived |
| Renewal needs an unlimited supply of fresh capacity | P.9 | Derived as a requirement. The paper lists its source as open. |
| The supply is a pool of unconnected cells | Jake, 24 Dec 2026 | New claim. Consistent with P.4, P.9 and Q.9. Not in the paper. |
| The beginning is the state with the fewest records | P.4, P.9 | Derived |
| History is not geometry | P.9, O.3 | Stated. Its zero gravitational weight is a selected rule. |
| Volume is the number of events | O.1, C.8 | Premise |
| Stock cap of 5.333 and no later recruitment | Section 20, O.15 | Closed for the specified transfer. The formation step itself is open. |
| Matter excess over antimatter | Appendix T | Conditional. Added fields, with the coupling strength and thermal history fitted. |
| Weight of a history | Q.11, Q.11b | Fixed by the second commitment |
| A new cell has no price of its own | Q.11 (single weight) | Follows from the second commitment |
| A mass counts against a history by its survival weight per tick | H.6 | Derived within the paper’s transfer construction |
| Nothing is set from outside: no price, no budget, no outside clock | Jake, 24 Dec 2026 | Principle. Agrees with Section 4.1 and P.4. |
| Growth is set from inside, by contents, bend and ripples | Sections 10 and 19, O.5 | Einstein equations on the selected branch, at large scales. Dark energy starts at zero. |
| The loop weight is the gravity side of Einstein’s constraint | Arithmetic from Q.11 and H.9a | Exact. One pocket equals 1.076 Planck masses. |
| Only balanced histories count | H.10, N.13, N.14 | In the paper for uniform geometries and for the linear response. Open for uneven geometries and for this network. |
| Which changes of connection are allowed | Not in the paper for this network | Open. Two-bond swaps beside a pocket were found on 24 Dec. |

## What the simulations show

These runs do not settle whether space stays smooth. Flat space holds under the main settings and starts to crumple under the kinder clock. They use the loop weight as a reward and a fixed number of cells, so they are a record of that reading and not a test of the balance.

**Legal moves.** Two connections trade partners. The move is allowed only if space stays untorn, keeps its topology, and every cell keeps four different neighbours and ten distinct points. Flat space alone has no such move. Beside one pocket there are 18. GPT found them and separate code gave the same 18.

**Space only, no time.** Flat space has 2.0 loops per cell. With no reward for loops, space crumples to about 1.3. With a reward of 1.94 bits per loop, crumpled space heals back to flat from both starts, at 138 and at 442 cells. The tipping point lies between 1.55 and 1.94 bits.

**With time.** Each loop earns 0.388 bit per tick and each swap costs 0.96 bit. A connection made by a swap cannot swap again for a set number of ticks. Two ticks is the floor from the speed limit. Three ticks holds if swaps use the paper’s tetrahedral gate. The table shows the finished runs at 138 cells and 60 ticks, on Jake’s PC.

| Connection lasts | Start | Seed | Loops per cell at the end | Score |
| --- | --- | --- | --- | --- |
| 2 ticks | Flat | 1 | 1.99, held | 0.812 |
| 2 ticks | Flat | 2 | 2.00, held | 0.813 |
| 2 ticks | Crumpled | 1 | 1.67, stayed crumpled | 0.774 |
| 2 ticks | Crumpled | 2 | 1.99, healed | 0.813 |
| 3 ticks | Flat | 1 | 2.00, held | 0.809 |
| 3 ticks | Flat | 2 | 2.00, held | 0.809 |
| 3 ticks | Crumpled | 1 | 2.00, healed | 0.810 |

Loops per cell is the plain average over the last third of the run. Flat space with its one pocket is 2.03. The score is the growth of total weight in bits per cell per tick, and the higher score wins over long times.

**Reading.** In the table, flat space has the higher score in every case. One crumpled start at each setting had not settled back to flat by 60 ticks. The rule written before the runs calls both settings undecided. The pass marks used a second, noisier reading, which puts the flat-ending runs at 1.80 to 1.89 and labels them “between”. Both readings are kept.

**The kinder clock (scale 1.5, 2 ticks).** All four 2-tick runs count as crumpled by the marks, from flat and from crumpled starts. The first 3-tick run with this clock, from a flat start, also counts as crumpled. The rule says results that differ between the two clocks count as undecided.

**Not finished.** Three of the 3-tick runs with the kinder clock, the 260-cell box and the control. The second crumpled seed at 3 ticks averages 1.78 and was climbing at the end.

**Limits.** Fixed number of cells, a box with the topology of a torus, positive weights with no phases, small sizes and few seeds. No run can add cells, so none tests whether pockets multiply once cells are free. A space made only of pockets has 2.4 loops per cell, more than the 2.0 of flat space. If cells are allowed to pinch, one point collects 25 to 40% of space when there is no reward, and healing needs a stronger reward.

## What was ruled out

These ideas were tested during the work and dropped or narrowed.

| Idea | Verdict | Reason |
| --- | --- | --- |
| The fixed CDT setting (κ0 = 2.202, Δ = 0.326) is the theory’s own geometry rule | Set aside by decision, 24 Dec | The CDT bricks and this setting do not come from the cell network. |
| A space loop earns 1 bit per tick | Wrong | The paper’s sizes give 0.388. One bit would make G about six times too small. |
| Moves that tear space | Excluded | They opened extra tunnels. Results from those early toys are withdrawn. |
| Space grows by cells getting bigger | Out | Every shared face has one fixed area. |
| Space grows by more information per face | Out | Each shared face carries exactly one bit. |
| Space grows as exported history | Out | The paper says history is not geometry (P.9). |
| Cells can never be born | Holds only under an assumption the pool removes | The proof assumed a new cell’s start must join something already in spacetime. All 29,859,840 one-tick pocket births were checked. 1,800 pass the local checks, and under that assumption each one reverses the direction of time. With the pool, a start joins nothing. |
| Births and deaths balance to 1 part in 10⁶⁰ | Withdrawn | Counted per horizon, the same growth is 1.46 new cells per horizon face per tick at every epoch. That number is a geometric identity. |
| Growth is a local move with ordinary odds at every cell | Out | Space would expand at the tick rate. With amplitudes in place of odds, such a move gives no growth in empty flat space. |
| “A swap takes 2 ticks” means half as many chances | Withdrawn | Swaps in different places can start on any tick. The rule now limits how soon the same connection can swap again. |

Two more ideas are out on principle: a price for joining and a fixed budget of events. Each would be a constraint from outside. The worry that empty space fills with pockets came from treating the loop weight as a reward, and it is withdrawn as a prediction.

## Growth: set by the contents

Empty flat space without ripples does not grow. Contents, bend, ripples and growth are tied together by one balance, and nothing in it is set from outside.

```latex
\frac{m + w}{m_P} = \frac{\theta^{2}}{39.6} + 0.269\,b
```

Here m is the contents of one cell and w its share of ripple energy, both in Planck masses. θ is the growth, in new cells per cell per tick. b is the bend, in loops above flat per cell. The balance is Einstein’s constraint written in the network’s own counts, using the paper’s cell volume, hinge length and channel area.

### What the balance says

1. **Empty flat space is balanced.** It has no contents, no bend, no ripples and no growth, so it stays as it is.
2. **A still bend needs contents.** A pocket is 4 loops above flat in total, which is the bend that belongs to 1.076 Planck masses.
3. **The loop weight and the paper’s mass are the two sides.** A loop above flat counts 0.269 nat per tick for a history. A mass counts against it by its survival weight per tick (H.6). On a still slice the two totals cancel exactly when Einstein’s constraint holds.
4. **Even contents make space grow.** Where contents are spread evenly there is no bend, so the balance is met by growth.
5. **Empty space can also grow.** Bend below flat, or ripples, balance growth without contents. The paper’s own Kasner solution is a case. In the observed universe the drivers are radiation, matter and stock, then released stock (O.5).
6. **Growth levels off because matter is capped.** Stock forms once (O.15). As matter thins out, growth settles to the rate set by the released stock, and the horizon stops growing.
7. **New cells are blank.** They carry no stock and no label, so the 5.333 does not drift. A fresh cell joins with no old one going out, along time’s arrow.

### The numbers

| Quantity | Value | Status |
| --- | --- | --- |
| One loop above flat | 0.269 Planck mass | Exact, given the paper’s sizes |
| One pocket (4 loops above flat) | 1.076 Planck masses | Exact |
| One electron | 1.6 × 10⁻²² of a loop | Follows. Real particles bend space by far less than one loop. |
| Contents per cell today | 3.3 × 10⁻¹²³ Planck mass | From H0 = 69.3 km/s/Mpc |
| Growth today | 3.6 × 10⁻⁶¹ new cells per cell per tick | About 3 divided by the age in ticks |
| Growth counted per horizon | 1.46 new cells per horizon face per tick | Geometric identity, any epoch |
| Smallest insertion that keeps every cell whole | A 10-cell pocket on one face: 10 cells, 20 shared faces, 24 loops | Checked by two independent codes |
| Wider insertions (6 cells to 14 or 16, 7 to 15) | Each pinches a cell and loses 12 to 16 loops | Found by a capped search |

### Draft rule for simulating the balance

1. **Amplitudes, not rewards.** Each allowed web has a complex amplitude.
2. **Balance at every cell.** A state counts only if contents plus ripples equal growth plus bend, cell by cell.
3. **Changes of size and of shape have opposite signs.** The strength of size changes follows from the paper’s cell sizes. The strength of shape changes is not fixed yet.
4. **The contents keep the time.** Their own renewals count the ticks. The paper’s stock already carries such a clock (Section 20, O.3).

| Check of the draft | Result |
| --- | --- |
| No contents, uniform space | No growth, although every cell may add neighbours each tick. The amplitudes cancel. |
| Even contents, uniform space | Growth within 1% of Einstein’s rate for hops of 2 cells. The rate’s coefficient was put in, so this tests the machinery only. |
| Empty space with pockets | Pockets no longer take over. Their share falls from 7.8% at 128 cells to 0.05% at 524,288. Under the reward reading they run away. |
| Real webs, cell by cell | One pocket bends +6.4 loops on its 10 cells and −2.4 around its seam. |
| Adding a whole layer of cells | Stays exactly flat, from 128 to 160 cells |

The pocket result covers size changes and pockets only, with no swap motion, and treats all placements of the pockets as one state. It does not carry over once swaps are strong (see the exact rule below).

### Search for a flat patch

The search cut a hole in perfect flat space and tried every refill with extra cells, up to a limit on total bend. On the same scale one pocket scores 48 and flat space scores 0.

| Hole | Cells added | Result |
| --- | --- | --- |
| One connection | 10 | The pocket is the only legal refill up to 48 |
| 3 cells | 2, 4 or 6 | None up to 40 to 44 |
| 6 cells | 2, 4 or 6 | None up to 28 to 44 |
| 8 to 12 cells | 2, 4 or 6 | None up to 16 to 32 |
| 14 to 24 cells | 2, 4 or 6 | None up to 12 to 20 |
| Part of a layer, as a long strip | 4 or 8 per repeat | None up to 16, some shapes to 28 |

**Why.** A bent edge turns whatever is carried around it by a third of a turn. The turns at a point of space must cancel, and one or two cannot. In 1,382 points of 13 webs, no point has exactly one bent edge. Points with two always also touch a loop of 12 or more cells, which is a severe bend. This is an argument with a check, not a full proof.

### Irregular space and growth tests

The working assumption is that empty space is irregular and flat on average. Cells can then join in two legal steps with no net bend: a 10-cell pocket goes in (+4 loops), and swaps take the bend back out (−4). A 432-cell flat box took in 200 cells this way. Its bend stayed near zero, and its cell counts still grew with distance much like flat space.

Repeating this many times does not yet give good space. All tests below pick webs by ordinary odds, with one seed each.

| Growth test | Outcome |
| --- | --- |
| Bend not held | Collapses. Bend falls to −1,508 at 2,008 cells. |
| Total bend held at zero, 128 to 2,008 cells | Slower collapse. Positive bend gathers in pockets and negative bend in one hub. Fails. |
| Total held, plus a local pull toward flat at three strengths | Thin branches. Mean distance at 1,008 cells is 19 to 22 steps, against 8.3 for flat. Fails. |
| Cells added only where the balance calls for growth, from a crumpled start | Partial opening. The hub shrinks from 2.8% to between 1.4% and 2.0%. No better than adding at random places. Not passed. |

**Reading.** Ordinary odds give a hub or branches. The one version where pockets faded away used amplitudes, with opposite signs for changes of size and of shape. The next section computes that rule exactly on small webs.

### Exact amplitude rule on small webs

At a fixed number of cells, empty flat space beats a pocket once swaps are strong enough. The threshold is 0.072 per tick, and nothing was added to get it. A pocket gains from its bend but pays for the motion of the 18 legal swaps beside it. The form of that cost is the paper’s own for independent switches (Q.11a).

| Flat box the pocket sits on | Webs used | Threshold strength |
| --- | --- | --- |
| 16 cells | 10, complete | 0.115 |
| 24 cells | 331, complete | 0.080 |
| 36 cells | 9,750, cut short | 0.074 |
| 54 cells | 4,481, cut short | 0.0719 |
| 128 cells | 86, cut short | 0.0718 |

The swap strength worked out from the paper’s weight is 0.514, about seven times the threshold. Two pockets together are no harder to beat than one.

**Two problems remain.**

1. **No ripples.** Above the threshold the lowest state is the perfect crystal, which has no legal swap. So at a fixed number of cells it cannot carry gravitational waves. By the rule written before the test, this form fails there.
2. **Empty space can boil.** Once cells can join, growth can pay for a pocket’s energy while the total still balances. The earlier result that pockets fade used no swap motion, and it does not hold above the threshold.

**Reading.** Holding only the total is not enough. In Einstein’s theory flat space is protected because the balance holds at every place. The next section moves the balance from cells to points, where discrete gravity normally puts it.

### The balance belongs to points, not cells

A point is a place where cells meet. GPT showed that giving every cell its own balance equation fails: one joining event disturbs old cells up to 17 steps away, and none of the 19,956 neighbouring pairs of joinings he checked is compatible. Moving the equation to points removes that failure.

At a point where t cell corners meet, the bend is 2 − t/2. It is always a whole number, and it is zero in flat space.

| Check | Balance at cells | Balance at points |
| --- | --- | --- |
| What one joining changes in old space | 20 cells in flat space, up to 212 in a rough web | Exactly the 6 points of the opened face, by −1 each (688 of 688) |
| Neighbouring pairs of joinings compatible | 0 of 184 sampled | 884 of 884 |
| What a swap changes | Not tested | Only points on the two swapped faces (138 of 138) |

**When does new space get its own balance?** The proposed answer is the moment a new point exists. A new point has no past, so its equation is not an extra demand on what came before. The joining step has to make it true. Standard discrete gravity has a precedent: the move that adds a point also creates that point’s conditions ([Höhn 2014](https://arxiv.org/abs/1411.5672)).

**Still open.** GPT’s 19-web example, cut off after one swap, has no solution at points either. It is not shown that the network’s joining weight satisfies the new points’ equations, that empty space stops boiling, or how ripples arise.

### How much a cell can change shape

**One pocket fixes the shape of every cell.** The paper gives every face the same area, and asks neighbours to agree on the shape of the face they share (Appendix H.9a). A cell with four equal flat faces has four identical faces, so agreement carries one shape through the whole connected web. The plain crystal could still take unequal edges, the same everywhere. A web with a pocket cannot: its joinings turn the ports, and only the regular cell fits. Volume per cell is then fixed, so more space means more cells, one for one.

**No resting empty pocket on this reading.** With regular cells, empty space at rest needs exactly four cell corners at every point. In all 14,659 saved webs with one pocket, some point has six or more. Two of the five lists are complete. By GPT’s argument, on those two lists a web that has taken in a pocket cannot rest even with ripples. It has to be changing size.

**Who could pay for a pocket.** Each new point needs 0.134 Planck masses of contents or ripples. Matter today is about 10⁻¹²³ Planck masses per cell, so matter cannot pay at the size of one cell. Only the web’s own ripples could.

**The argument holds for the web’s six-cornered faces.** The paper’s cell is four equal face arrows, which leaves two shape numbers. A cage drawn from those arrows has 12 equal edges and four identical faces, and its inside angles always add to two full turns. The total bend of a web is then its loops minus two per cell, whatever shapes the cells take. A fresh pocket has a total bend of 4, and no change of shape can remove it. This assumes a cell has no shape beyond its four face arrows.

**A first growth rule, not yet decisive.** On the smallest list, ripples and growth can balance every point exactly, at every growth strength tried. The rule leaves too much open: 75 equations for 167 unknowns, and the version with the wrong sign for growth also has solutions. Balance allows growth but does not choose it. The proposed missing piece is the starting state, averaged over all durations as in Appendix H.10.

**The smallest possible space is one web of ten cells.** A complete search finds no legal closed web of 8 cells, and exactly one of 10. It has the symmetry of the simplest four-dimensional solid. It is also the pocket with its open face closed, so growth by pockets means joining the smallest closed space through one face.

**Many local clocks do not yet fit together.** GPT proved that a balance at every point forces the empty start to vanish once webs of 30 cells must balance too. A separate calculation agrees. Putting the clocks on faces, where the paper has labels renew each tick, gives the same result. The paper names the missing piece in Appendix N.15: moving two local clocks in either order may differ only by a sideways shift of space, and anything left over is an obstruction. Balancing only the whole web does favour bigger webs, but the same happens with the bend switched off.

**Matter sits on cells.** In the paper, matter is a cell whose four face labels fail to close and keep failing through each refresh. Space is the relations between cells. When a connection next to a matter cell is swapped, the commitment stays with its cell. GPT showed by example that the ordinary neighbours can update their labels while the matter cell keeps all four of its own.

**Order between updates.** GPT found neighbouring swaps that are legal in one order only. All 12 of his cases come from an extra condition in the swap rule used here, not from the theory. Without it they are legal both ways. Joining cells and swapping connections never interfere (2,020 of 2,020 tests). No swap rule tried so far passes every test: 70 pairs of distant swaps on the smallest closed webs still interfere, for a reason not yet known. One clock per connection also still leaves a mismatch.

**A possible way out.** Appendix C.8 defines a clock as a causal chain of renewals. Then the order of two updates that touch is real time, and only unrelated updates need to agree in either order. That would remove the need for an adjustable clock at every point. This is a proposal.

### One switch for everything

**Joining and swapping are the same move.** GPT found that both take two connections and exchange partners. Within one web the move rearranges space. Between two webs it joins them. Its effect on bend follows one law: loops change by 2e − 6, where e counts the rim edges the two faces already share. The law held for all 461 swaps in a separate check, including flat, irregular and grown webs.

**Pairs may be the starting material.** One A cell and one B cell joined on all four faces relate only to each other. Such a pair is not yet space, because space needs four different neighbours. It already holds four connections, so the switch can re-share them without making anything new. A chain of 14 switches links five pairs to the smallest web, and the total bend never rises above the starting amount. That chain passes through webs with temporary holes. A chain without holes has not been found.

**Growth by complete events.** Next to flat space, a joining always has 18 ways to finish with zero total bend. Growing space only by such events kept total bend at exactly zero and looked three-dimensional up to about 1,000 cells. At 2,000 cells it no longer did, and joinings finished by any single swap did about as well. Space grown this way is flat on average and rough up close.

**The smallest fair competition.** Two separate ten-cell webs can stay apart, join, rearrange or come apart again, all by the same switch at the same strength. Whether they end up joined depends mainly on one thing: whether history records each change of connection. With a record every tick, joined wins in every version tested, given enough time, because 19 of the 20 kinds of web are joined. Without records the outcome depends on a choice the theory has not fixed. Rewarding or penalising bend hardly matters. The paper contains both options (Appendix Q.11a), so this is the next thing to settle.

**How equivalent placements count.** The paper fixes this in Q.11b: each relabelled history counts once, divided by its symmetry number. If m placements lead to a new web and n lead back, the step has strength √(m·n). A direct check on 1,386 pairs of webs agrees.

**What history records.** Appendix P.2 points to a middle answer. Rearranging connections at a fixed number of cells can leave no record. Changing the number of cells does leave one, because every connected cell writes to history each tick. The step from the paper’s wording to this rule is an interpretation.

**Growth with that counting.** Starting from 20 cells, with no reward for growing. The list of webs stops at 30 cells.

| Does history record each change? | Average size |
| --- | --- |
| No | 20.8 to 25.5, depending on an open choice |
| Yes, every tick | 28.8 in all six versions |
| Only changes in the number of cells | 28.6 to 28.8 in all six versions |

**No brake yet.** With records, webs grow by several cells within ten ticks. The real universe grows by about one part in 10⁶⁰ per tick. Counting gives growth a direction. The balance with contents would have to set the rate, and it is not in this calculation.

**Still missing.** What pairs the first cells, what lets two separate pairs interact, and how strong the switch is.

**Joining is hard to undo.** A 20-cell web has 120 ways to take in ten more cells. Averaged over all 20-cell webs, there are 0.08 ways to lose ten. After one swap the joined piece is no longer separate. This gives growth a direction by counting alone. It does not yet give the right shape: growth by plain odds made hubs and branches.

**A closed space without holes can rest empty without being flat.** One 20-cell web has four corners at every point and still has loops of 4 and 8. Smooth theory agrees: a sphere can balance to zero everywhere while curved, and a torus only when flat.

**The quantum spread.** A single cell’s shape is not sharp. At the same face area it has seven shape states, with volumes from 0 to 2.17 L\*³. A locked pair has the range below (Appendix C.8).

| Locked pair | Volume, L\*³ | Per cell, in ordinary cells |
| --- | --- | --- |
| Least | 1.632 | 0.43 |
| Ordinary | 3.805 | 1.00 |
| Most | 4.319 | 1.135 |

**A pocket in empty flat space.** GPT found an exact birth of ten cells that leaves space perfectly flat. The geometry was recomputed independently and is correct. The new cells share 0.35 of one ordinary cell, and their faces have 9% to 36% of the full area. Five locked pairs need at least 4.29 ordinary cells of volume, and flat space has room for about 1.1 behind one opened face. So it is a finer drawing of the same space, not a birth of the paper’s cells. A real pocket has to bend space.

**If cells could flex one by one, balance at every point would not keep empty space quiet.** In smooth space, Einstein’s theory forbids a local birth from adding volume to empty flat space. A web of flexible cells does not inherit that protection. A direct search found a resting, empty pocket that balances at every point while everything beyond its neighbourhood stays exactly flat. It needs neighbouring cells of different shapes.

| Case | What happened |
| --- | --- |
| Bending allowed inside cells, surroundings frozen flat | Balances exactly, with about 6 cells of extra volume |
| Cells solid inside, faces may crease | Undecided, close to balancing: the best run removed 99% of the imbalance, then stuck |
| Cells solid, faces smooth, bends only on the web’s own edges | All 14 starts failed, with 65% to 81% of the imbalance left. Fewer than the 20 planned, so not a verdict |
| Plain crystal, no pocket | Slides back to flat |

The reason is that opposite bends around one point cancel for free. The paper’s angle weight does not change this: Q.11 makes it exactly linear in the bend, so opposite bends carry no cost.

**The stiffness of the cell is the likely protection.** The softer the cell, the easier a free pocket becomes. With solid cells and smooth full faces, no small change of shape can remove about 64% of the pocket’s imbalance. That leftover sits mostly on the pocket’s new points, as extra bend. In the balance, extra bend has to be paid for by contents or ripples, and empty space at rest has neither. Shapes far from the ordinary cell are not excluded.

**The free pockets cannot stay still.** The plain crystal can rest forever. None of the four free pockets can, whatever clock rates are allowed.

**Limits.** The volume argument assumes that newly joined cells are locked in pairs. The area argument assumes the faces are not crumpled. The point balance also has no solution on the two complete one-pocket lists, so the full rule is still missing.

### What remains to show

- **The joining move.** Perfect flat space has no known cheap way to take in cells. A search of holes up to 24 cells, adding 2 to 10 cells, found nothing below the limits it could reach. The reason is geometric: bent edges meet at least three at a time, so a patch cannot have a thin rim. Thick-rimmed patches are not excluded. With irregular space that is flat on average, joining works as a pocket followed by swaps.
- **The strength of shape changes.** Ripples must travel at the speed of light. That may fix it without a choice.
- **Balance at every cell at once.** The paper has the balance for uniform space and in the linear response (H.10, N.13, N.14). Whether neighbouring cells can all balance together is open in the paper and for this network.
- **Scale.** Amplitudes interfere, so the counting method used so far does not apply. Exact work reaches small webs only.
- **Test 1, empty space.** With the balance kept, empty flat space holds its number of cells.
- **Test 2, contents on a pocket.** The first version, with bend at the committed cell and nowhere else, was withdrawn before being run. A pocket always has negative bend at its seam, so no web can meet it. A new version compares totals.
- **Test 3, even contents.** Space grows smoothly at the rate the balance gives, on the real network.

### Direct checks so far

| Check | Result |
| --- | --- |
| The loop weight against Einstein’s constraint | The same number. One pocket is 1.076 Planck masses. |
| The paper’s constraint construction | Sums over every duration, so only balanced states count. No outside clock for uniform geometries (H.10, N.13). |
| The size direction with its sign made positive | Gives 5/3 of the right gravity. Treated as a constraint it gives exactly 1. Dropped, it gives 4/3 (N.14). This is not a test of the network simulations, which used a different weight. |
| Empty flat space | No legal change of one or two connections, in 286,848 and 424,832 cases |
| Pinned-defect experiment on the CDT host | The sign agrees: fewer neighbours around matter. The size cannot be tested there (J.7). |
| Growth side measured on the CDT host | 1.06 ± 0.09 of the predicted size at 32k cells, 1.06 at 16k and 0.89 at 64k (J.14). That host uses the setting now set aside. |
| Crumpled space | Without contents it balances only if it grows at about 2.3 new cells per cell per tick. That is not excluded unless growth has a cap. |

## Other open items

- **How long a connection must last.** The speed limit gives 2 ticks as a floor. Three ticks holds only if swaps use the paper’s tetrahedral gate. The paper gives no rate for changes of connection.
- **Whether a cell must keep ten distinct points.** All runs with time assume it must. The paper does not decide it.
- **Two pictures of events.** C.8 scatters events at random and calls the four-connection network a coarse structure. Elsewhere the network is the basic thing. The two are not yet joined.
- **Renewals per cell per tick.** The G result uses half an event per cell per tick. Whether that count is forced, without using G, is open.
- **The face-wise lock.** Counting space in shared faces depends on it, and the paper lists it as a premise.
- **Phases.** The simulations use positive weights. The real-time (quantum) version is not tested.
- **Size and seeds.** Results come from boxes of 138 to 442 cells with one or two seeds each.
- **The readout of the timing runs.** The reading named in the pass marks is noisy. A steadier one needs the simulation to record which copies survive.

## Where the files are

All paths are on Jake’s PC under `OneDrive\Documents\Sol and Fable`, except the last.

| What | Where |
| --- | --- |
| Full paper (unchanged) | `01 Current Papers\Full\Entropic Scalar EFT.tex` |
| All notes and code from this work | `02 Research\Native network toy 2026-12-23` |
| Legal-move simulation, space only | `...\legal moves` |
| First runs with time | `...\legal moves\time` |
| Timing runs, with data and `STATUS.txt` | `...\swap timing` |
| Births, and what counts as space | `...\birth of cells` |
| Move searches and the pocket | `...\moves` |
| GPT’s independent review | `02 Research\Native network independent review 2026-12-24` |
| Paused CDT runs | `C:\cdt_phase_test\large_volume_2026-12-08` |
