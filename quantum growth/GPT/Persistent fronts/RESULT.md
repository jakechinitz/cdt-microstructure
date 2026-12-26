# Can relationships stay open and support further growth?

26 December 2026 · [Plan](PLAN.md) · [Proof and implementation notes](NOTES.md) · [Reproduction](RUN.md)

**Yes for continuing growth. No for sustained exponential growth in this implementation.** An event can leave live links that give rise to further events. With one shared event wherever the directions meet, the number of live links increases at a decreasing fractional rate. A bound rules out a sustained positive exponential rate for this observable at any cutoff. A separate control grows exponentially by making a tree even when the curvature term is zero.

![Persistent link calculations](results.png)

## A second route from Claude

Claude's Continuing layers proposal appeared during the run. I reproduced its exponential formula directly from a set of independently growing lines if every insertion position contributes its full amplitude, even when several positions lead to the same final line. Counting each distinct resulting configuration once gives slower growth. With zero volume price the two runs reach 110.68 and 52.99 units respectively from 20 at time 30. The exponential case grows fastest at zero price. This separate conditional result does not settle the web's history count or its spatial dimension. [Derivation, simulation and the next two-position test](BULK.md)

## What changed

The earlier test inserted a patch with an end. This time the state records the part already built. Unused outgoing links remain live across its future boundary. Each step adds a single event to that boundary or removes one that has no later dependants. Inside the sheet the event splits one original arrow and has three other outgoing directions. At a common address, paths join. The stacked version can split the continuing original arrow again.

I added a specific rule for deciding when a place is available. Starting with one possible seed, an event requires all earlier neighbours in the growing orthant. This is a new restriction on the state graph. It ensures that a future addition cannot retroactively change the inputs of an existing event. The original four-link rules alone do not establish this restriction. I used a single seed, no independent births throughout the external background, no compulsory growth and no multiple copies of a given address. Persistence means that the forward construction retains a relationship until another event uses it. Quantum reversal can undo its creation.

The generator remains H = −A + diag(κ C + λ n). A connects pasts one event apart and has unit entries both ways. The event count is n. The action C uses the finite-patch prescription as a provisional boundary phase. The main run uses κ = 0.0459 and λ = 0. The evolution parameter τ is the parameter of exp(−iHτ). Its calibration to the web's physical clock is open. All orders reaching an identical past contribute coherently.

## What grew

Mean extra live links B measure capacity on a cut. The reference arrow that was split is subtracted. In the main model B is the sum of the sizes of three projections of the layer. It is different from the total event count and from a direct measurement of spatial volume on every irregular cut.

| τ | Mean events | Mean B | SD of B | Fractional rate of mean B | Change from cutoff 17 to 21 |
|---:|---:|---:|---:|---:|---:|
| 1.00 | 1.136 | 2.861 | 2.849 | 1.950 | <0.001% |
| 1.50 | 2.823 | 6.314 | 4.277 | 1.305 | <0.001% |
| 2.00 | 5.525 | 11.106 | 5.771 | 0.984 | 0.031% |
| 2.25 | 7.317 | 14.004 | 6.533 | 0.874 | 0.267% |

[Main trajectory](data/d3_N21_k0.0459_l0_s0_K90.csv) · [Smaller cutoff](data/d3_N17_k0.0459_l0_s0_K90.csv) · [Zero cost](data/d3_N21_k0_l0_s0_K90.csv)

The main graph contains 317,627 pasts and 1,549,670 reversible edges. Doubling τ from 1 to 2 gives 3.88 times the mean extra capacity. The rate is roughly what quadratic growth would give in this window. A fit over a few steps cannot establish an asymptotic exponent. At 2.5 the mean differs by over 1% between cutoffs and by 3 it differs by over 8%. I do not use those later times to infer growth. In particular the trajectories do not establish behaviour through the old return time π.

**The cost barely changes the early result.** At τ = 2 the mean B is 11.10651 with curvature off, 11.10591 at κ = 0.0459 and 11.10484 at κ = 0.0768. Adding a trial λ = 0.01 gives 11.10506 at the smaller κ. A stress value λ = 1 gives 8.58523. None of these diagonal choices can evade the bound. No numerical value of physical dark energy or desired expansion rate was supplied.

**New relationships can support another layer.** In the separate stacked graph, at τ = 1.5 the mean is 3.381 events including 0.727 events above the first layer. Mean extra capacity is 7.960 ± 6.329 (SD). The 12 and 15 event cutoffs differ by 0.28% there and by 5.36% at τ = 2. The larger graph has 216,598 pasts and 1,006,627 edges. I used an additive layer cost and also added a large correction based on Claude's doubled event. The latter gives 7.946 at 1.5. This is a connectivity test. I have not certified a four-dimensional filling or found the true cost for every stacked shape. [Trajectory](data/d4_N15_k0.0459_l0_s0_K90.csv) · [Stack cost control](data/d4_N15_k0.0459_l0_s5.07333_K90.csv)

## A reusable local calculation

I extracted the change in area times deficit from just four minimal moves. The position has j earlier neighbours in the sheet, in addition to the original split arrow.

| j | Increment in C | Increment in B |
|---:|---:|---:|
| 0 | +0.53833350 | 3 |
| 1 | +0.04194235 | 2 |
| 2 | −0.16376079 | 1 |
| 3 | approximately 0 | 0 |

These numbers predict all 20 ordered subsets in the old cube. The same subtraction gives four functions of slice time for spatial volume. Shifting each function to the event's time and adding them predicted the geometry of [ten larger finite patches](validation.csv). All signature checks passed. Maximum absolute cost error was 3.55 × 10⁻¹³ and maximum sampled volume error was 9.60 × 10⁻¹⁴. One example had 35 events and 105,888 simplex instances. This is numerical evidence for the local rule within that family. It does not uniquely determine the phase on a cut with an unfinished future.

For a fully continuing regular cone, extending this volume rule predicts one quarter of a flat event's slice volume per open lateral link at late web times. I derived the ratio from the interior response and the size of each successive section. [Cone calculation](data/cone.csv). The extension predicts quadratic growth in web time for a single such cone. Its use for arbitrary quantum superpositions of irregular cuts remains unproved.

## Why the growth law fails here

A newly completed interior event uses three continuing links and leaves three. It adds no net lateral capacity. The places that can increase B lie along the outside of the growing structure. Their total number grows too slowly. The [bound](NOTES.md) gives mean B at most quadratic in τ for the single layer and at most cubic for the stacked construction, uniformly in the cutoff. It also bounds the quadratic response to a volume phase gradient. Counting every possible move as an equal increment of volume would miss this distinction.

The tree control grants each live direction its own three descendants and never rejoins them. It grows approximately exponentially at zero cost. The estimated late rate of its mean tip count falls from 1.826 to 1.789 to 1.771 as the step is reduced from 0.04 to 0.02 to 0.01. These are rates in the chosen evolution parameter. The relative spread remains large, about 0.895 at the finest step and τ = 12. This geometry lacks the loops of the intended space. It is a demonstration of how an apparently successful rate can arise from branching alone.

**Decision.** Stop enlarging these same graphs for a de Sitter search. The key restriction to revisit is that all future places belong to a fixed coordinate system with a single seed. A useful next test would let an interior event create a new independently identifiable local region that can still reconnect to its neighbours. Check that capacity-changing moves are extensive and that paths rejoin into a three-dimensional mesh before fitting any expansion rate. This experiment does not decide the behaviour of a full sum over such geometries.
