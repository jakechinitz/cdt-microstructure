# Native four-family web sum | 26 December 2026

## Decision

The one-event Monte Carlo engine passes a finite test. The proposed universal cost table fails. The same directed graph admits different angular sums under the geometric tests used here. The large run remains on hold under the criteria in PLAN.md. This test does not measure cosmological expansion or spatial smoothness.

**The practical question is whether the physical history contains the four-dimensional pieces in addition to the arrows.** For arrow-only histories a rule must assign a single action, or a specified normalized sum over fillings, to each web. Counting fillings as physical histories instead changes the measure. A solver's first feasible answer has no established physical privilege.

## Geometry

One marked anchor in a finite regular four-direction background. Each extra event has a nonzero rank mask with bits 1, 2, 4, 8. For example 1.2.4 denotes three extra events without any pair corners. 1.2.3 denotes two arms and their common corner. Every subset of an occupied rank must exist. A missing target gives a missing link. All dates are obtained from the arrow paths with the regular background as input. No growth curve, preferred layer or transfer rate enters.

There are 167 downward-closed assignments including the bare anchor, or 29 classes under permutations of the four families. I scanned the 29 representatives at two radii, used local replacements, and did bounded searches for small failed cases. Nine classes have verified representatives used here, giving 52 marked assignments. The remaining 20 are unclassified. No proof excludes them. A triple of separate arms has three extra events. A full three-family product has seven and remains unresolved.

| Extra events | Representative | Interior sum C at radius 4 | Multiplicity |
|---:|---|---:|---:|
|0|bare|0|1|
|1|1|0.53833350|4|
|2|1.2|1.13334154|6|
|3|1.2.4|1.95210039|4|
|3|1.2.3|2.32242405|6|
|4|1.2.4.8|2.82596946|1|
|4|1.2.3.4|3.12594829|12|
|5|1.2.3.4.5|2.73288533|12|
|5|1.2.3.4.8|2.35240508|6|

Each class uses a particular filling. For separate arms the successive increments are 0.53833350, 0.59500804, 0.81875885, 0.87386907. All 15 nonempty directional choices passed at radii 3.4 and 4. The three-arm repair exchanges 19 simplices for 11, the four-arm repair 4 for 2. Both replacements preserve the oriented outer walls. The completed pair uses the later feasibility search in feasible.py and pair.json, superseding the failed bounded attempts in ideal.csv. Its value differs from the earlier illustrative 1.98.

### The same web can get two weights

* In the two-arm graph, replace two four-simplices sharing a wall by four around a new diagonal. No directed relationship changes. Both fillings pass, and the oriented exterior and boundary lengths agree. At radius 3.4 the interior values are 1.13334 and 2.10856. Some affected hinges meet that window's boundary. At radii 4 and 4.5 the values are **1.13334 and 1.46277**. The difference 0.329426 also survives including the boundary term. The metric four-volumes differ. See choices.jsonl and interior.csv.
* The 1.2.3.4 graph needs repair in the reference construction. Two successful repairs transplanted to the very same web give **2.652448 or 3.125948** at both larger radii. They have identical exterior wall sets, orientations and edge lengths. This ambiguity survives a preference for keeping the initial filling whenever it works.
* In the pilot at four added events there are two family classes. The competing four-arm reference costs 2.825969. At κ = 0.0768 the conditional probability of four separate arms is 50.333% with the lower corner cost or 49.424% with the higher one. At κ = 0.0459 it is 50.199% or 49.656%. These numbers follow from the two exact normalized weights in sign.csv. The preference is weak and changes sign. Conditioning on event count does not fix metric four-volume. The comparison between different webs uses only the interior action and permits their boundary metrics to differ.

## Locality

Using the prior 256 single-family cube calculations, the proposed four numbers reproduce all 20 downward-closed subsets. On the full cube the resulting total is wrong on 185 of 256 webs. Applying the increment alone is wrong for 871 of 1,024 insertions, including 120 of 128 at the last corner. With masks 6 to 14 the addition costs −0.454449. With masks 7 to 15 the identical addition with the same two immediate predecessors costs −0.163761. The shared diagonal predecessor matters. Here site numbers are lexicographic binary triples, and mask bits record sites.

Boolean inversion recovers a sum over preceding cubes with 60 translated nonzero interactions. It reproduces the training set to rounding error. Four of eight larger single-family samples fail the 1e−7 threshold, with errors up to 0.040323. Both graph implementations and both radii agree. They share the angular calculation. The early single.csv columns table and error refer to exploratory calibration. Only true is used in stencil.py. The corrected comparison is in incoming.csv.

For an arm in family 0 at the origin plus a family 1 arm three steps away, translating the second arm along axis 0 gives C = 1.230793. Along axis 1 or 2 it gives 1.074254. The local neighbours at the second site are bare in all three cases. The difference persists across the two windows. Longest-path times can carry delays beyond a local cube. This rules out the proposed short lookup, without ruling out every larger or clock-aware stencil. A failed direct placement at one transverse step is left unresolved. See holdout.csv.

## Sampler and counting

The state is the event assignment. Each step proposes the symmetric flip of one rank, with a 20% idle probability. A proposal outside the declared pilot stays put. An allowed flip has acceptance min(1, exp(κ ΔC) m_old/m_new) for an unmarked family frame, with m the orbit size. A fixed frame omits the ratio. The former gives every family class one weight. The latter counts each assignment once. Neither counts insertion orders. This quotient applies to a marked anchor under the global family permutations. It is not a general isomorphism test on arbitrary histories.

The extended graph has 52 states and 104 undirected transitions, connected in the retained set. Each of 24 settings used two starts, 20,000 burn-in proposals and 3.5 million further proposals per start. Maximum total variation from exact probabilities was 0.00534 across the 48 chains, below 0.02. Maximum detailed balance residual was below 3e−19. The fixed trial strengths are inherited alternatives. No fitted volume subtraction was used.

| Ensemble | Mean extra events at 0 | At 0.0459 | At 0.0768 |
|---|---:|---:|---:|
| Mixed, one per family class | 3.0000 | 3.0697 | 3.1151 |
| Mixed, marked frame | 3.6154 | 3.6588 | 3.6868 |
| Single-family cube, marked | 4.0000 | 3.9881 | 3.9800 |

The standard deviation for the unmarked mixed run at 0.0768 is 1.5894. Counting choices and truncation matter. Monte Carlo steps are sampling operations. They do not measure the physical age of a universe.

## Conventions and reproduction

The inherited Valley test modules supply four tetrahedral directions, a tick contribution of ±T²/9, a bounded forward-path search followed by a bidirectional fallback, averaging tied displacement vectors, and a fitted Delaunay starting filling. These are inputs. The repairs use local oriented positive four-chains. Checks cover Euclidean positivity, one negative Lorentzian direction, directed edges in the tested interior, at most four inputs and outputs, orientation, wall incidence, cyclic closed hinge links and preserved embedded boundary and coordinate volume for replacements. The determinant check on the auxiliary embedding does not imply equal physical four-volume. Open windows use the sum of area times deficit over closed hinges. The outer background arrows are prescribed, while its metric and clock readings can respond. No full causal wall proof, unique filling theorem or fixed metric boundary ensemble is claimed.

* In this directory run python -B check.py to replay nine geometry witnesses and the probability checks without a solver. Requires the adjoining Valley test and Partial layers sources and Python with NumPy, SciPy and Numba. Replay passed.
* moves.csv supplies 104 additions. Reverse a row by changing the sign and swapping the orbit counts. The last column substitutes the second filling of 1.2.3.4. Restrict this file to the stated single-anchor domain.
* sampler.py, weights.csv and sampler.csv give code, exact probabilities and empirical errors. The other scripts write exclusively to new output files. For a fresh sampling run copy the directory to a new sibling without weights.csv or sampler.csv and run python -B sampler.py there. Keep the original files.
* junctions.csv, pair.json, witnesses.jsonl, transfers.jsonl, interior.csv and sign.csv document the geometry. Tests use floating-point predicates and bounded feasibility searches.

For a scalable build the four-number rule can be discarded now. A cheap local estimate could screen proposals followed by an exact Metropolis correction using the full action difference minus the estimate. That requires a well-defined action first. The shortest useful test of a proposed filling rule is whether it gives the same result for 1.2.3.4 after permuting families and changing insertion order, window and solver seed.
