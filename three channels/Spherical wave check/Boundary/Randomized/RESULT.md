# Random interiors, volume control and collective moves

31 December 2026. Small pinned torus only. The two spherical 64k jobs stayed on their original queue, code and settings. This study used a separate idle-priority process and shared CPU time.

**The new kernel keeps finding useful moves. The webs still retain too much of their starting geometry for the wave test.**

![Matched comparisons and turnover](mobility.png)

## What changed

The two trial geometries independently randomize the four x strips at each free (z,t), keeping two signs of each kind. The imposed mean xy shear of every free leaf is exactly zero. This randomizes one structural freedom within the original torus construction. A common regular scaffold remains. The boundary signs are opposite. This design compares sampler performance within each geometry. It cannot isolate a causal effect of the source between geometries.

The physical target remains N₄₁ = 5,184 with spatial and mixed squared lengths 1 and 7. The bulk values κ₀ = 2.20205311516, Δ = 0.326138328034 and κ₄ = 0.927144725 were held fixed. Two independent discarded calibration chains supplied only volume. The auxiliary penalty is ε(N₄₁ − C)² with ε = 0.001. After eight 50-sweep blocks the common center was frozen at C = 4,408. The last calibration block used 4,464. Every comparison used 4,408. All trial and follow-up last-100 means were within 0.42% of 5,184.

This is a large offset. At the target, the slope of the auxiliary penalty is +1.552 per unit N₄₁. It cancels exactly between geometries of equal N₄₁, including a collective flip and its inverse. It changes the marginal distribution over N₄₁ and can hinder ordinary volume-changing moves. The ordinary control now mixes particularly slowly. A volume pass does not establish equilibration. An unconditional observable across volumes would require appropriate reweighting and support checks. No choice was optimized on wave data.

## Why the extra moves preserve the conditional probabilities

Search the current web instead of a fixed list of original squares. Pick a random simplex, then an ordered triple of vertices. For a spatial attempt require the free four-vertex spatial facet and pick within it. For the second branch draw the triple from the simplex and require the first two vertices to lie in different layers. Idle draws stay in the sample. Require a quadrilateral joined to a common cycle around the old edge, the opposite edge absent, and identical endpoint time multisets for the two diagonals. Retriangulate the entire star. Both types keep the exterior, pinned spatial tetrahedra, time-type counts, N₀ and action exactly fixed. Timelike flips alter connections between slices without changing their intrinsic spatial triangulations.

For each incident simplex there are two orders of the active edge and one polar vertex for the specified replacement. The reverse has the same ring size, eligible simplex multiplicity and number of triples. The selected pole determines its partner uniquely. No state-dependent draw until success occurs. The proposal is symmetric with acceptance one when legal. Interleaving it at fixed attempt frequencies with the ordinary sampler preserves the same stationary measure, subject to the ordinary sampler's own assumptions. This argument concerns the physical mesh, independent of internal storage order. It does not prove ergodicity.

The separate DLL reproduced 50,123 ordinary proposals exactly with the added kernel off. On fresh and archived webs, 416 accepted flips were reversed, restoring the complete sets of simplices identified by vertex keys. The independent multiplicity checks covered 47 moves. Full original geometry audits, fixed boundary comparisons and count checks passed. See [move rules](MOVES.md), [source](flip.cpp) and [validation](verified.json).

## Matched tests

Each sweep used 10,368 ordinary proposals. The standard added rate is 250 spatial and 100 timelike attempts, interleaved in four groups. At 500 sweeps, relative to each identical randomized start, the ordinary arms lost 5 and 3 original spatial edges. The mixed arms lost 133 and 143. That large difference is dominated by an initial burst and tiny control counts.

For the more demanding test, branch each mixed 500-sweep checkpoint three ways. Use equal numbers of ordinary proposals from the same starting state and common ordinary random streams within each comparison. The counts are edges present at the branch and absent 250 sweeps later. An edge flipped back contributes zero.

| Frequency of extra attempts | Web A | Web B | A edges per CPU second | B edges per CPU second |
|---|---:|---:|---:|---:|
| Off | 6 | 6 | 2.17 | 2.01 |
| Standard | 42 | 37 | 14.69 | 11.50 |
| Eight times standard | 81 | 96 | 22.54 | 29.40 |

At the higher frequency, 56 and 67 of the missing branch-point edges had never been touched by an earlier collective spatial flip. The 10.4× and 14.6× gains relative to the controls refer only to this rate of edge replacement. They are sensitive to the low baseline. They do not estimate independent samples per second, elapsed-time savings on the 64k jobs or wave propagation.

## Does availability last?

| Check | A | B |
|---|---:|---:|
| Legal spatial replacements at the start | 699 | 711 |
| After 100 sweeps | 43 | 45 |
| After 500 sweeps | 30 | 21 |
| After 1,500 sweeps | 20 | 22 |
| Successful spatial flips during final 250 | 469 | 491 |
| Different edges touched in that window | 291 | 288 |
| Of those, previously untouched by spatial collective flips | 159 | 145 |
| Edges from sweep 1,250 absent at 1,500 | 85 | 89 |
| Original free spatial edges absent at 1,500, of 2,520 | 312 | 303 |
| Original free spatial tetrahedra gone, mean | 49.17% | 48.06% |
| Range across the five free slices | 44.9–54.2% | 42.8–51.6% |
| Original vertices removed | 0 | 0 |
| Final 100-sweep mean N₄₁ | 5,185.20 | 5,194.82 |

Only a small pool stays legal at once. Its membership keeps changing. Both long trajectories used the standard rate to 500, then eight times standard to 1,500. No matched control was extended to 1,500. The pre-existing threshold requires over 90% tetrahedron turnover in every free layer. No layer passed. A readout of a gravitational wave would be premature. The previous global spherical chart passed 0/24 slices and the 99.2% localized result applied only to ideal directional data.

## Decision

Keep the collective kernel as an optional sampler component for this boundary test. Stop the short trials. The next obstacle is the persistent vertex scaffold and strong volume restraint. An informative comparison would initialize legal, different vertex skeletons at the same measured volume, then check whether the same conditional distribution can be reached from both. Verify that volume control allows enough local vertex turnover before using a shear readout. No production switch or longer run was queued.

## Evidence

[Calibration protocol](PLAN.md) · [Calibration records](calibration.json) · [Initial comparisons](first_results.csv) · [Later comparison](LATE.md) · [Later results](late_results.csv) · [Duration protocol](DURATION.md) · [Duration results](progress.json) · [Eligibility census](availability.json)

The local directory includes input hashes, the separate compiled library, Python and C++ sources, event logs, endpoint meshes and analysis scripts. The initial, later and duration comparisons were specified sequentially, each after viewing the preceding results. The original production binaries and research papers were left unchanged.
