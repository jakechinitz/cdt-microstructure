# Two birth positions, two physical histories

26 December 2026 · [Initial test](PLAN.md) · [Growth and the band edge](GROWTH.md) · [Reproduction and files](RUN.md)

**Claude's two-class result survives.** Preserving an old strand's identity through a new insertion leads to two different causal webs, even when every event number and every direction label is erased. I also found candidate four-dimensional fillings for both choices with identical outer wall sets, edge lengths and clock values. This supports adding two amplitudes when their final records coincide. The paper leaves the choice of allowed histories and their real-time weights open. It does not establish exactly twice the single-route amplitude.

![The two local directed graphs and growth controls](comparison.png)

## What the paper establishes

References are to the current full source, Entropic Scalar EFT.tex. File locations are relative to the workspace.

- Section 3.3, lines 397–424, uses class operators and the decoherence functional. Distinct unresolved alternatives contribute at amplitude level. A record that distinguishes the alternatives can remove interference.
- Q.11b, lines 20248–20277, sums causal histories up to relabelling, with symmetry factors and a specified rule for sewing boundaries. J.12, lines 13816–13824, explicitly excludes Monte Carlo move orders as extra histories. This is a count of the physical complexes in the chosen domain.
- Q.11a, lines 20026–20048 and 20066–20113, separates a normalized shift from a collective sum and shows how exporting a graph-dependent bond state can destroy coherence. Frame transport can avoid exporting that distinction. Its extension to marked paths requires physical input.
- H.10, lines 9131–9141, leaves a geometric premise for the allowed configurations. Q.11b, lines 20244–20246 and 20266–20277, keeps the Euclidean realization and the signed generator separate. Applying that quotient to our directed histories and using a selected real-time phase are further choices.

The default rank rule in the earlier multi.py links slot i to slot i across a growing line. Only the insertion at the far end preserves every old rank. Claude's gap.py follows the same old unit across the join, including when a new unit has moved it up one rank. I tested that extension explicitly. The new near-side variant has a lateral arrow spanning two longest-path ticks in the short example. The far-side variant spans one. The implementation allows these link durations. An extra equal-tick condition would change the domain.

## Proof independent of graph matching

Mark the two consecutive anchors of a thread. Their directed near-to-far chains contain k and k+1 intermediate events. The old near and far background tracks continue, as do the k inherited strands, in order. Let j be the position of the new event, from 1 to k+1. Follow directed paths from the first near endpoint to the second far endpoint.

A path must cross from one chain to the other exactly once. Crossing along the far background edge takes k+2 steps. Crossing along the near background takes k+3. An inherited unit i crosses to i+1 if i≥j and stays at i otherwise. So the path counts are

    length k+2     k+2−j paths
    length k+3     j paths.

Every position has a different invariant, for every k. In the full one-family directed background a path cannot detour into a different direction and return because the background coordinates only increase. The formula requires no port names, coordinates on the new vertices or stored birth labels once the endpoints are identified. Symmetry factors cannot turn one path histogram into another.

[Independent path checks](paths.csv) cover k=1…32. I also tested explicit directed isomorphism through k=6 fixing the background. Even freeing the background labels in the isolated three-column test gave no equivalent pair through k=4. On the full port graphs with k=1 the two histograms were (2 short, 1 long) and (1 short, 2 long). Dropping the inherited crossing leaves identical unmarked forward graphs. Simultaneous starts collapse to one history if only the order of placing their names changes. Adding a single lateral marker on the continuing unit makes the two futures distinguishable.

## The geometry test

I used the original fewest-step metric and its tie convention, embedding fit and longest-path clock. For thread 12 the two successive anchors contain one and then two extra events. Thread 122 includes a further anchor with both units continuing. The direct triangulations in [short.csv](short.csv) and [wider.csv](wider.csv) failed signature checks. I solved a local integer feasibility problem for replacement pieces. Each replacement has positive Euclidean Gram matrix, one negative Lorentzian direction, oriented internal walls paired once per side, the same oriented outer boundary as the initial triangulation and the required central arrows. I separately rechecked all saved fillings, including coverage of arrows touching the added events and connectivity of each triangle's incident pieces. I checked the total absolute embedding volume against the original, then computed the metric volume independently.

[Audit table](actions.csv) · [Conditional phase comparison](phases.csv)

| Successive populations | Choice | Pieces | Interior ΣAδ | Boundary term | Metric four-volume |
|---|---|---:|---:|---:|---:|
| 12 | Before | 2,916 | 3.67962 | 413.18367 | 145.84577 |
| 12 | After | 2,916 | 3.10457 | 413.18367 | 145.68163 |
| 122 | Before | 4,956 | 4.65726 | 550.64427 | 243.86216 |
| 122 | After | 4,972 | 3.62166 | 550.64427 | 244.50238 |

The first pair has exactly the same 1,530 outer walls, the second pair the same 2,320. Maximum boundary squared-length difference and number of changed vertex clock readings were zero in both comparisons. Each pair shares a fixed boundary. The induced metric four-volumes differ, so a fixed-four-volume condition may distinguish these terms or require compensation elsewhere. The two no-cost embedding volume checks do not imply equal physical volume.

I used a search objective favouring the original pieces, then changed the objective for an independent sensitivity check. The alternative short pair gives interior sums 10.26320 and 3.62888. The solver objective is a way to find examples, with no status as a physical measure. These counts are candidate fillings, not a classification of all allowed fillings. Signature and local sewing tests alone do not prove global Lorentzian causality, a common quantum state of all records, or membership of the selected CDT host.

## How the amplitudes combine

For equal individual magnitudes g and a common final record, the magnitude is 2g |cos(Δφ/2)|. With normalized record states R₁,R₂, the squared magnitude after ignoring records is 2g²[1 + Re(exp(iΔφ) ⟨R₁|R₂⟩)] with a consistent phase ordering. If the environment can tell which insertion occurred, the cross term can vanish. The topology of the future links tests only one part of that condition.

As a diagnostic only, take Δφ=κ Δ(ΣAδ) with no volume contribution. At κ=0.0459 the first short pair gives 0.02639 rad and 99.9913% of the fully aligned magnitude. Extending one more anchor gives 99.9718%. Changing the fillings gives 98.8431% for the short pair. At κ=0.0768 the alternative gives 96.7724%. A nonzero volume term, a Lorentzian angle prescription, other fillings or exported records can change these numbers. Q.11b itself gives a Euclidean weight here only by analogy. For the first pair the curvature-only Euclidean weight ratio would be 1.02675. Neither a curvature-only phase nor equal magnitude is fixed by the graph proof.

The new graph calculation establishes k+1 different ways to transport the old strands if these routes are admitted. It does not license an extra factorial from building the same four-dimensional web in a different search order. It also cannot guarantee that all k+1 higher stacks admit geometry. I found paired fillings for the first birth with and without a further common step.

## Decision

Keep the different routed histories in a test that admits both. Count each completed physical history with its appropriate symmetry factor. The next measurement that best distinguishes the growth rules is the complex sum on a common boundary, including alternative fillings and the overlap of the actual exported states. Record the total transition strength to each neighbouring volume sector and how that strength varies with the local shape. This will test the coherent sum and its variation together. The separate [many-line calculation](GROWTH.md) shows why the mean number of opportunities alone cannot decide the result.
