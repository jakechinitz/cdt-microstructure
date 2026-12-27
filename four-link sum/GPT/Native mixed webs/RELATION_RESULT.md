# Do the arrows fix one history weight?

26 December 2026. Native mixed webs. The data support a finite geometry test and a counting test. They leave the cosmological question open.

## Reading the full paper

Line references are to 01 Current Papers/Full/Entropic Scalar EFT.tex as read for this test.

* The record-retentive account at 424 and the coarse-graining identities at 2287–2292 distinguish the present record from a resolution of its past. A common surviving record can represent several earlier alternatives. Removing the record does not prescribe a uniform average over computer reconstructions. In real time one must still specify quantum alternatives and the relevant decoherence or amplitude rule.
* O.1 at 16249–16263 describes configurations, transmitted geometric information and a complementary mark. The four arrows are a projection of that account. Equality of the arrow lists has not been shown to imply equality of all geometric observables.
* Q.11 at 19891–19918 protects subdivisions preserving flat geometry. The calculation below tests that premise directly.
* Q.11b at 20216–20267 assigns a Euclidean weight to a filled history with internal deficits, exterior angles and volume. It sums over compatible triangulations, with the symmetry divisor C(T). It explicitly leaves the domain, volume prescription and symmetry factors to the selected host. J.12 at 13816–13824 separates histories from sequences of sampling moves. These statements do not define the set of native four-arrow histories.

If F sends an admissible filled history T to the visible web G, the conditional Euclidean construction is

    Z(G) = sum over [T] with F(T) = [G] of W(T)/C(T).

Regrouping a finite sum proves this identity once the physical domain, quotient and boundary data are supplied. It allows one stored number per web while retaining internal alternatives. A second solver witness of the very same physical T contributes nothing extra. If pieces are auxiliary and represent one physical geometry, reconstruction must preserve its observables or supply a separate selection rule. The present ontology does not identify the solver's admissibility test with either physical domain.

## What differs in the fillings

For the two-arm example, the six vertices of the old pair have one common tetrahedral wall. Place the apices on opposite sides using the old lengths. The flat Euclidean continuation requires squared separation (23 + 2√94)/9 = 4.710080. The arrows give 34/9 = 3.777778. The flat segment meets the wall at a triangle, making one proposed replacement simplex degenerate. The actual replacement yields four nonzero deficits. The old and new local four-volumes are 0.0945965 and 0.2133747. The local angular difference including the outer angles is 0.32942565. A regular flat control reproduces the original weight and volume.

An independent rational check gives nonzero five-dimensional Gram determinants of 680/729 and −1280/729 for the assigned six-point distances in Euclidean and Lorentzian signatures. Rank five prevents a common flat four-dimensional realization. The Lorentzian wall is null, with Gram rank two. Its ordinary inverse cannot be used. Use wall_exact.json and unfold_checked.json. The earlier raw unfold.json contains an unstable Lorentzian inversion and a degenerate Euclidean calculation and is superseded. The flat-subdivision identity has no obligation to eliminate this difference.

All four family symmetries preserving the two-arm input can be respected simultaneously by performing four corresponding replacements. The resulting action difference including boundary is 1.31770261 at both radii 4 and 4.5. The directed relations, outer metric and exterior triangulation are identical. Thus family covariance alone does not remove the ambiguity.

## A failed attempt to select one filling

For a unique equivariant selection, input symmetries must preserve the selected set of pieces. In the previous pilot the completed pair and one four-event repair each broke a family symmetry. This test constrains pieces in whole symmetry orbits. Among feasible invariant fillings it minimizes the number removed plus the number added relative to the initial Delaunay triangulation. A second binary optimization excludes the first solution at the same integer objective. All optima here concern bounded candidate lists and numerical geometry tests.

| Event ranks | Removed, added | C at radius 4, first | C at radius 4, second | Difference in metric volume |
|---|---:|---:|---:|---:|
| 1.2.3 | 88, 64 | 1.675671 | 1.619709 | 0.444397 |
| 1.2.3.4 | 114, 80 | 2.470547 | 2.442567 | 0.222198 |

Both differences survive at radius 4.5. Each pair has the same boundary geometry and the same number of pieces. For each web the two fillings had equal exterior angle contributions. Event count, simplex count and physical four-volume are distinct.

A secondary preference for fewer edges without a forward path broke both ties in the initial search. It failed on widening the 1.2.3.4 repair radius from 0.75 to 0.85 and edge cutoff from 1.95 to 2.04. Two best solutions cost 2.470547 and 2.738315. This preference was dropped. See symmetric.jsonl, replay.jsonl and prefer.jsonl.

## A completed three-family crossing

The full three-family Boolean corner has seven extra events including all three pair ranks and their common triple. The symmetric solver found three minimum-change fillings within the candidate list, each replacing 324 simplices with 222. The sums are 4.208547, 4.210982 and 4.210982. All three replay at radii 4 and 4.5 with identical outer geometry within each window and all six input symmetries. Two triangulations agree in edge set, weight and volume despite different simplices. Their physical equivalence is open. The top event has three inputs and zero outputs with these mirror ends. This is a finite patch under an at-most-four rule. It does not establish persistence or exact four-in/four-out dynamics.

The four-family case with only arms and pair ranks had a feasible symmetric repair. The full fifteen-event product had no solution within one restricted symmetric candidate set. Its general existence is open. Neither was included in the sampler.

## Comparing counting rules on the same 60 assignments

The pilot extends the earlier 52 assignments with four copies each of the six-event and seven-event three-family corners. It has 11 family classes and 120 undirected single-event transitions. Geometry is computed before sampling. At fixed rank assignment the trial domain consists only of symmetric minimum-change repairs in bounded searches. The scaffold and solution cutoffs are assumptions. A minimum repair does not follow from Q.11b.

The trial weight is exp(κ times the sum of interior and exterior angular terms), with the volume price explicitly set to zero. The two nonzero κ values are inherited trial normalizations. The exterior is free to respond across webs. Fixed event count is not fixed metric volume or fixed boundary data. This is a counting diagnostic.

At four events the alternatives in the pilot are four arms and three arms with a completed pair. The four-arm representative has one retained filling. The other's number of minimum repairs grows from two to four when the search widens at fixed radius 4. Only this repair list changes in the second table. The solver excluded every listed optimum and returned infeasibility before the cap. This does not enumerate unbounded repairs.

**Conditional probability of four separate arms at κ = 0.0768**

| Treatment of fillings | Family convention | Narrow | Wider |
|---|---|---:|---:|
| Average | One weight per family class | 50.38% | 50.12% |
| Sum | One weight per family class | 33.67% | 20.08% |
| Average | Inverse stabilizer | 7.80% | 7.73% |
| Sum | Inverse stabilizer | 4.06% | 2.05% |

The mean is a sensitivity control removing filling multiplicity. The sum implements the proposed projection for the restricted list. Inverse stabilizer uses only the four-family permutation group, with the anchor marked. Its orbit sizes for the two classes are 1 and 12. Every retained filling preserves its input stabilizer. Hence summing equally over marked assignments implements inverse stabilizer up to the common factor 24. This corrects a possible misreading of the earlier pilot. One weight per family class and the Q.11b symmetry prescription are different. A full web with other automorphisms or fixed boundary labels requires a separate group calculation.

With κ = 0, the sum with inverse stabilizer gives 1/25 and 1/49 directly. The large shift is already present without curvature. Neither cutoff is established as physical. It would be premature to call this a prediction of suppressed growth.

The sampler uses symmetric lazy rank flips with a Metropolis ratio of the projected weights. In 24 settings with two starts, 20,000 burn-in moves and 3.5 million measured moves per chain, the largest total variation distance was 0.010842 and the largest detailed balance residual was 2.17e−19. The table uses exact finite probabilities. Sampling time is unrelated to cosmological time.

## Handoff

* Files for Claude are count_ties.jsonl (third record, full triple), triple_replay.jsonl, symmetric.py, domain.py and full_corner.py. Rank bits 1, 2, 4, 8 refer to the four families. Use the original Patch ordering at radius 4 and apply old/new differences to its initial pieces. VERIFY ordered walls and physical metrics after transfer.
* arrows.py and replay.py test symmetry and alternatives. exactwall.py and unfold.py give the local metric check. The original raw JSON supplies vertex IDs only to exactwall.py. prefer.py implements the failed secondary preference.
* sum_web.py, sum_inputs.jsonl and sum_web.csv give the projected calculation. Files use exclusive creation. Run in a fresh sibling copy with the required inputs and new output names to repeat. Keep the adjoining Valley test sources. The Python environment used NumPy, SciPy, SymPy and Numba.
* The relevant next discriminator is independent of the solver. Specify which hinge incidences, transports or volume observables the primitive state actually carries. If only arrows are present, a proposed reconstruction must reproduce the same observables under harmless changes of numerical resolution. If hinge incidence is physically carried, enumerate legal changes of that incidence. A search radius cannot serve as its physical measure.
