# Which connection can change now?

24 December 2026 · Independent native-web test

**A present-state proposal generator works. The paper constrains matching, records and reciprocity. It leaves the eligibility of unconnected capacity, the treatment of incomplete cells and the relative rate of first attachment open.** I ran a finite local competition with every connected assembly order in its working region. This version produces no robust expansion signal.

[Interactive results](live_view.html) · [Prospective plan](live_plan.md) · [Expanded run](live_all_scores.csv) · [Initial run](live_scores.csv) · [Geometry audit](live_geometry_results.txt) · [Exceptions](live_holdout_results.txt)

## 1. The single-bond rule

In the full paper, B.4.3 around lines 4666–4683 gives distinct interfaces to distinct neighbours and single-copy channel capacity. H.9a around 7609–7639 supplies the inversion geometry. Section 22 at 2283–2295 identifies equivalent surviving presents and excludes conditioning the generator on a future observation. G.1 around 6333–6351 supplies the probability rule for unresolved alternatives. P.8 at 18690 and Q.11a at 20026–20112 separate persistent geometry from the refreshed closure register. Q.11a's binary operation exchanges two bonds at four occupied ports. It does not require an open intermediate slice. A strict rule imposing four partners on every intermediate cell would forbid a single opening. The simulations below permit internal partial configurations.

Represent the current web by a partial matching S of ports, including the frame maps G. Include a physical mark or record if one exists. Keep all fixed reference data the same in the terms being combined.

* **Open** an occupied link by removing it at both ends. Free its ports. Return an isolated unmarked site to the pool. This test keeps one connected region, so a split into two active components is excluded.
* **Connect existing sites** at two vacant ports on opposite sides. They must be distinct and cannot already be neighbours. For a chosen port pair p,q, three even tetrahedral permutations obey G(p) = q. Test the resulting identification. In the strict geometric branch reject a self-identification of a cell's corners. Such an identification persists under further gluing. At full closure check the links and topology. The standalone implementation rejects an unproved sphere certificate too. This last conservative convention can miss valid shapes.
* **Activate a new site** at a free port if the pool and the interaction rule permit it. With no frame, defect or history mark on the new site, its first attached port and three rotations are one frame orbit. Later contacts can distinguish relative orientations. Availability of spare capacity and its ability to interact are hypotheses. There is no creation from two disconnected systems governed only by separate Hamiltonians.

These are tests of the present and the proposed single edit. Some require examining the connected component. A test of topology is not a bounded-range local measurement. [Uncoloured generator](live_ports.py) uses no list of destination geometries. A valid partial configuration can have no successful continuation. It still participates. There is no count of successful future completions in a matrix element.

## 2. Relative amplitudes and the missing coefficient

For each distinct elementary edit e between S and T use a matrix element h_e with its conjugate in the reverse direction. Under the symmetry convention of Q.11b, lines 20248–20270, projecting a scalar edit onto normalized web orbits gives

$$
H_{TS}=\sum_{[e]:S\to T}\sqrt{a_e b_e}\,h_e,\qquad
H_{ST}=H_{TS}^* .
$$

Here a and b count elementary incidences at representatives of the two ends. For one edit orbit these are the two boundary symmetry orders divided by the edit symmetry order. Relabelling an edit contributes no new term. Genuine unresolved alternatives add amplitudes and their record overlaps determine interference. This calculation assigns no lasting route label. It does retain the working region and the original host as reference information. Normalizing a collective count shift, as Q.11a illustrates, would be a different kinetic assumption.

There is a direct nonuniqueness test. Set h = g for an edit between already active sites and h = r g for attaching or releasing a site's only link. Both r = 1 and r = 1/2 give Hermitian, relabelling-invariant generators with the same support and the same rule for coherent histories. The two kinds of incidence can be distinguished by current degrees. No symmetry in these premises maps a vacant site to a multiply linked one. Even r = 0 decouples the pool if no interaction with it has been postulated. The reference r = 1 assumes one scalar rate for all eligible elementary links. The absolute g, possible phases and diagonal energies have not been derived.

## 3. A useful restriction and a falsification

A local frame has four port positions plus a fifth slot for its own site. For a link from port p with map G, define a five-slot transport by sending p to the fifth slot, the fifth slot to G(p), and every other port i to G(i). Propagating a reference ordering around the current graph either yields consistent labels or a disagreement on a cycle. These five labels are a choice of frame. They are unrelated to the seven physical spin letters.

When all cycles agree, an A cell of colour i has one port to each B colour j different from i. The partner must present the reciprocal free port. Two already framed cells then have at most one compatible G. A connected closed web in this sector has a simple counting theorem. If there are a_i and b_j sites of the two roles, counting the links between roles i,j from each end gives a_i = b_j for every i different from j. All ten occupancies coincide. **Closed sizes in this sector are multiples of ten.** This does not select a preferred size, require a pocket, or forbid other sizes in other sectors.

I generated exchanges by pairing like oriented colour pairs and testing the actual closed geometry.

| Test | Outcome |
|---|---|
| Original 10, 19 × 20 and 154 × 30 input shapes | All 174 admit the five-slot frame |
| Three periodic flat controls, 16, 54 and 128 cells | All three fail global frame consistency |
| Original 20-cell start, all candidate turns at two cuts | 3,564 candidates, 12 sphere swaps, 3,404 pinches, 147 homology failures and one split |
| Alternate turns of a single existing bond | All 80 pinch cells, all 40 original reclosures pass |
| All 19 starting geometries at 20 | 295 accepted proposals including the 213 saved and 82 additional sphere-preserving swaps |
| All 154 starting geometries at 30 | 4,456 of 4,473 saved swaps recovered, plus 756 additional sphere-preserving swaps |

The additional moves go beyond the narrower saved switch criterion. Passing the geometry certificate does not establish a nonzero microscopic amplitude. The 17 misses are decisive. All lead outside the original 154, pass the sphere checks and violate five-slot consistency. [Example from class 23](live_counterexample.json) exchanges roles (1,3) and (4,0). The uncoloured generator navigated it in four shortest orders each way. Thus the five-slot rule is a tractable restriction with a known failure outside its sector. It cannot serve as a law of the whole theory.

## 4. What was actually rerun

The full uncoloured generator and the quantitative local simulation have different scope. A free search over all partial configurations of a large web grows rapidly. I simulated a **marked finite neighbourhood** around the joined 20-cell state. No previously enumerated family of final webs is read by the dynamics. The occupation cutoff still restricts which geometries are possible.

1. Open any of the 40 bonds. The full generator gives 40 ways to return, 80 first attachments and 1,558 ordered second openings. The last count is 779 connected pairs of cuts. Opening both sides of the unique two-edge seam separates the web, which is excluded here.
2. A local insertion keeps the exterior fixed except for its opened bond. Allow one additional occurrence of each of the ten orientation-colour roles. New roles engage through a live free port. Either side can initiate. Within this region every connected partial matching and every permitted one-bond addition or removal is retained. The direct interior link between the two contact roles would occupy both ports needed to reach the host. It cannot occur while connected. The 19 remaining internal links and two contacts follow from the role rule. The fully filled region has a unique internal pattern for this cutoff. The growth outcomes are therefore restricted by the working region even though no formation order or list of completed endpoints is supplied.
3. Find the two removable sides from the initial geometry by cutting pairs and testing connectivity. Dissolve either using the same one-link operator in reverse. The full start and their common one-seam-cut states occur once. Opening the same bond for a swap, recruitment or dissolution yields the same ket. Within this finite comparison the reference host sites remain identifiable. Different exterior choices in the marked problem are physical boundary data. The previous unrestricted unmarked quotient need not give the same numbers.
4. At a compatible two-cut opening allow the replacement ports to pair, one bond at a time. Retain the first new link even if the second would fail the sphere test. At this start, only the replacement pairs satisfying i ≠ 1 and j ≠ 0 after setting the original seam to (0,1) close to a sphere. This shortcut is a property of this particular start, confirmed by the independent exhaustive geometry test. The relaxed comparison also admits seven homology failures. It is a diagnostic.
5. The planned smaller run omitted 342 pairs of cuts in opposite halves with mismatched roles. After comparing the uncoloured proposal generator I added all 342. Either old link can be restored at these openings. The expanded simulation contains every first and second step of the connected bare start, with the single-bond generator's first two powers checked by counts. Deeper changes remain restricted to one working region. Independent simultaneous changes elsewhere, subsequent rounds of growth and a general uncoloured continuation are absent.

Every size change from one completed web to another in this test takes at least 22 elementary hops. There is no future-count factor, imposed growth rate, stopping pulse or reshuffling of amplitudes at the time samples. Time x = gt is dimensionless. The closed 10, 20 and 30 outcomes are properties of this finite test. No 40-cell claim is made here.

The generator found 1,126,463 connected local matchings. Exact permutation symmetry reduced these to 95,999 classes. The combined expanded calculation had 576,009 states. In the full working region no limit on vacant ports is active. The other tests cap vacant ports on active cells. Eight blocks passage. Ten permits a shortest connected path. This is a property of the selected local region.

## 5. Results

| Expanded model | Early N if complete | Late N if complete |
|---|---:|---:|
| Equal rates, no vacancy ceiling | 19.65959 | 17.67230 |
| First attachment and reverse at half strength | 19.99551 | 19.95912 |
| First attachment and reverse at twice strength | 19.87392 | 18.99989 |
| Equal rates, 12 free ports maximum | 19.99999 | 20.00000 |
| Equal rates, 10 free ports maximum | 20.00001 | 20.00025 |
| Equal rates, 8 free ports maximum | 20.00000 | 20.00000 |

Early and late are uniform samples integrated over 0 to 2π and 2π to 4π. The mean divides integrated completed cell count by integrated completed probability. In the expanded equal-rate run the raw weights are

| Outcome | Early | Late |
|---|---:|---:|
| Same 20, including returns | 12.9430% | 2.4484% |
| Rearranged 20 | 0.2040% | 0.1100% |
| Completed 30 | 0.00768% | 0.000457% |
| Completed 10 | 0.4715% | 0.7769% |
| Unfinished | 86.3738% | 96.6643% |

The initial narrower equal-rate run gave 19.63 cells among late completions with 99.64% unfinished. The extra second openings matter. The expanded run at the single final instant 4π has 20.084 active cells and 32.655 bonds on average, including unfinished configurations. The starting values were 20 and 40. The data do not show reliable expansion or contraction of physical space.

## 6. What gets recorded can change the leading power

Claude's local note proposes testing x = 0.044 and a suppression with power 44. The value was motivated by a desired rate. It is not a calibration. In this connected model there are exactly 26,491,602,272,256,000 shortest ways to build the 21 links after a selected cut. That is 0.05185% of 21 factorial. I computed it both on individual masks and by an integer recurrence on symmetry classes. Call this number L.

For equal aligned amplitudes in this marked experiment, the leading probability of a **finished larger web** is

$$
P_{30}(x)=40\,r^{20}(L/22!)^2 x^{44}+O(x^{46}).
$$

Forty marked exterior choices yield distinct outputs. The analogous downward coefficient has 2 in place of 40. This early ratio does not persist through the time windows. The single-destination amplitude coefficient L/22! is about 0.00002357. The count changes dramatically with the allowed intermediate states.

For **more active sites**, opening one bond and attaching one new site takes only two hops. There are 80 marked possibilities. The corresponding probability starts at 20 r² x⁴. This is an occupation probability, not a cumulative count of irreversible creations. For x = 0.044, the expanded r = 1 calculation gives

| Possible readout | Probability |
|---|---:|
| More than 20 active sites | 7.20765 × 10⁻⁵ |
| Fewer than 20 active sites | 2.78093 × 10⁻¹⁰ |
| Finished 30-cell web | 4.51234 × 10⁻⁶⁸ |
| Finished 10-cell web | 2.25709 × 10⁻⁶⁹ |

A count of exported information will distinguish these situations only if the renewal map writes distinguishable records of partly connected sites. H.8 and P.9 alone do not supply that graph-dependent export. Repeatedly recording a size changes the evolution. A one-time readout cannot be reused as an independent probability per tick without a reset or another specified history channel. Neither the tiny completed probability nor the much larger activation probability establishes a cosmological rate.

## 7. Checks and next decision

The main propagator uses a sparse real symmetric matrix and a Chebyshev expansion. Norm errors at the checked instants were below 2 × 10⁻¹⁴. In the 10-vacancy control, independent exponential action agreed to 6.7 × 10⁻¹⁶ in probability and reversed within 9.1 × 10⁻¹⁴ in vector norm. The short-pulse calculation was repeated in a different basis with integer incident counts and a 64th-order Taylor expansion. A maximum row sum of 42 bounds the exact-series norm remainder at 0.044 by 2.63 × 10⁻⁷⁴ in that calculation. This truncation bound excludes floating-point error. Direct 50-term propagation in the symmetric basis agreed on larger completed and active probabilities within relative 10⁻¹².

The immediate open issue is the physical status of a partly connected unit. Compute the record overlap for the complete vertex with one free port versus one first attachment while including its inactive supply, fresh state and exported registers. Then test whether the operator suppresses long-lived openings without a fitted penalty. The uncoloured generator is also necessary before using flat-space data to calibrate this sector.

## Reproduce

Open [live_view.html](live_view.html) offline. The primary data are [scores](live_all_scores.csv), [time series](live_all_series.csv) and [all-state snapshots](live_all_snapshots.csv). The initial comparison uses [its own scores](live_scores.csv). The numerical bundle requires Python, NumPy, SciPy and Numba. In the included directory use fresh output prefixes. The mask builder verifies an existing file or creates it if absent. The optional holdout and geometry re-analysis require the original project. The standalone port example uses the included geometry routines and the two JSON examples.

~~~text
python -B live_ports.py
python -B live_masks.py
python -B live_sim.py --prefix replay --all-second
python -B live_sim.py --prefix replay_initial
python -B live_checks.py
python -B live_verify.py --all-second
~~~

[Single-edit generator](live_ports.py) · [Role graph](live_masks.py) · [Simulation](live_sim.py) · [Integer and reversal tests](live_checks.py) · [Rare-event check](live_verify.py) · [Expanded short-pulse output](live_confirm_all.txt) · [Port tests](live_ports_results.txt) · [Holdout audit](live_holdout.py) · [Geometry audit code](live_geometry.py)
