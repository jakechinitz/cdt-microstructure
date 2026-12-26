# Repeated births and the six-tick length

**Result.** I found an exact distinction between a repeated birth and two simultaneous renewals. The current construction can implement the repeated case as four one-direction continuations at four later vertices. A one-renewal limit alone does not remove it. I also found a specific incompatibility between assigning length by time alone and independently making every long edge stationary under the angular and volume action. Neither finding fixes a unique simulation rule from the paper.

## What the paper actually fixes

Line references use the [full manuscript](<../../../../../../../../01 Current Papers/Full/Entropic Scalar EFT.tex>) read on 26 December.

* Section 3, line 371 and section 24.4, lines 2658–2660 distinguish the capacity ontology and conditional history probabilities from the selection of a geometry.
* C.8, lines 5214–5222, counts renewals of complete four-label records. H, lines 7008–7016, describes the native gate and prepared register. Lines 2312–2316 explain how information can pass into history. The once-per-pass restriction at 7252 concerns a charged return motif. Q.12, lines 20287–20290, assigns hard-core occupancy to the single-copy capacity multiplet. I found no identification of a sheet insertion with a second use of the same face label.
* The maximum entropy argument at 631–635 concerns the closure distribution. It supplies no Gaussian distribution for geometric steps. Lines 13664–13679 leave the event calibration open. Lines 13811–13814 separate the host and native clocks. Lines 19891–19923 and 20228–20257 determine an angular weight and specify the history sum given its domain. Local stationarity of all the edges of an individual history is a stronger requirement than this sum.
* The canonical count kernel and covariant sum are explicitly kept separate at 20275–20278. A switch constraint from one cannot silently be imposed in the other.

## 1. What a repeated entry means

In the 64-event starting web I compared one, two and three identical four-family birth entries at the original event (0,0,0,8). The event labels, times, primitive arrows, completed simplices and prefix faces ending through tick 9 agree. At tick 9 each of the four successors has one input. Follow any one successor in the direction of that input.

| Entries assigned to the parent | Inputs at tick 9 | Tick 10 | Tick 11 | Tick 12 |
|---|---:|---:|---:|---:|
| One | 1 | 4 | 4 | 4 |
| Two | 1 | 1 | 4 | 4 |
| Three | 1 | 1 | 1 | 4 |

The distinction first appears at tick 10. This is a statement about the completed combinatorial past. A continuous slice through an unfinished simplex can depend on future vertices. An extra microscopic record at the parent could distinguish the alternatives earlier.

**Exact decomposition.** After one birth, applying another copy in direction j at the same anchor first walks to the top of the j pile. That is the actual first successor of the parent. From there it propagates over the other three directions. A separate program initiated each continuation directly at its corresponding successor. Every one of the 24 orders generated exactly the repeated-entry graph, including 4,528 vertices and 17,248 directed arrows. In this pile construction the graph with slot labels fixes the same filling. Adding both descriptions to Q.11b would double count in the absence of distinguishing records. This equivalence does not supply the amplitude of making the four later decisions together, or imply that an individual one-direction continuation is an independently legal full birth.

[Order and prefix test](births.py) · [Results](births_20261226_094523.json)

### A local veto fails, but an exact counting test exists

One might ban two successive one-input vertices on a wire. Three different births at (3,0,0,8), (0,3,0,8) and (0,0,3,8) defeat that proposal. At old site (0,0,0,9) the four successive positions in family 3 have input counts 4,4,1,1. The graph and incidence tests passed for this 321,174-piece case. Banning the pattern also removes a collision of three distinct births.

Let B be the count of original birth entries at a labeled event. Hᵢ is the maximum i slot reconstructed from the finished graph. Dⱼ walks back one old step in family j. Z goes back n ticks at the same torus labels, so Dⱼⁿ=Z. Then

    ∏_{j≠i}(1−Dⱼ) Hᵢ = (1−Z)² B.

Indeed, reachability sums over residues 0 through n−1 in each of the three transverse directions and over any extra whole periods. Multiplying the three finite geometric series by their differences gives (1−Z)³. The sum over extra periods cancels one factor. Thus the observed heights and two past periods recover B uniquely, starting with zero past. All four reconstructions agreed in five tests including overlapping, delayed and repeated births. This requires the underlying labeled chart and an initial condition. It is not a proof that the labels themselves are physical.

A model can now test B≤1 without the false rejection above. The paper would need a separate premise to require that inequality. The check is only for births attached to old sites.

[Recovery code](recover.py) · [Counterexample and tests](recover_20261226_094859.json)

## 2. What fixes q(6)?

Let x=q(6) be a **squared** length, keeping q(j)=2j(6−j)/9 through j=5. Within the previous stationary step-covariance ansatz, project the two outer steps on the middle four. The outer residuals have equal squared norm 2/3. Their correlation r gives x=4(1+r)/3. Positive definiteness permits −1<r<1. Choosing no residual correlation maximizes the determinant and gives x=4/3. This is a conditional derivation. Applying that completion principle to geometry is an extra premise.

### Can stationary action select x instead?

Consider the existing unfinished-edge history with anchors (0,0,0,8) and (2,1,3,11). I extracted two kinds of six-tick edges. Each has 24 incident simplices all lying within those six ticks. No link of greater span enters this test.

| Edge | Ranks in each incident simplex | Numbers of vertices at the three intermediate ranks |
|---|---|---|
| A | 0,1,4,5,6 | 4,6,4 |
| B | 0,3,4,5,6 | 4,6,4 |

Write R=Σ Aδ and V for Euclidean four-volume. Local stationarity of bR−λV under independent variations would require R′ₑ=(λ/b)V′ₑ. One multiplier must work for both edges, including at fixed total four-volume. At x=4/3, A already has R′=−1.7941394 and V′=0. Varying λ cannot help.

For general x the Gram determinants are Kx(D−x), with (K,D)=(4/9,8/3) and (8/27,4). Thus 0<x<8/3 covers the entire possible intersection. Using the Euclidean simplex differential identity, the angular derivative is a sum over the triangles containing the edge. For each third vertex at rank j the area derivative is

    (2q(j)−x) / [4√(x(4q(j)−x))].

The volume derivative follows by differentiating the determinant square root divided by 24. An independent finite difference of all ten wedge contributions per simplex agrees to 3.85 × 10⁻¹⁰ in the eight checks.

I bounded x√(D_A−x)√(D_B−x)(R′_A V′_B−R′_B V′_A) by interval arithmetic. Its upper bound is strictly negative on all ten subintervals covering the domain. The endpoints use continuous scaled expressions. The same calculation bounds √x R′_A strictly below zero.

**Consequence.** No one x and no common volume multiplier satisfy these two independent edge equations under the fixed shorter lengths. This rules out one proposed way of deriving the missing length. A theory with fixed lengths need not extremize each history. A global variation of a single common parameter, independently variable short lengths, and a full sum over histories are different questions.

[Extract neighborhoods](extract.py) · [Derivatives](edge.py) · [Interval code](certificate.py) · [Bounds](bounds_20261226_094414.csv) · [Independent check](finite.py)

## 3. Changing only q(6)

![Responses to changing only the six-tick squared length](sensitivity_20261226_094959.png)

I returned every other distance, including q(7) and longer, to the previous default. This isolates the effect of q(6). The diagnostic x=3/4 was chosen during exploration to test the sensitivity. It is not a prediction. Both x=3/4 and 4/3 gave the required Euclidean and Lorentzian signatures for all 495 possible patterns of five distinct ranks through span 12. This does not prove a consistent infinite covariance extension for the modified distance. An earlier x=4/9 test failed 45 of the 495 patterns and is excluded as a general control.

| Angular sum for a closed excursion relative to flat | x=4/3 | x=3/4 |
|---|---:|---:|
| One birth each way | 1.86 × 10⁻⁶ | 2.11 × 10⁻⁹ |
| Two each way, distinct sites only | 7.37 × 10⁻⁶ | 5.63 × 10⁻⁹ |
| Two each way, repeats included | 5.91 × 10⁷ | 1.54 × 10⁻⁴ |
| Repeated site share of the two-birth half sum | 99.999965% | 99.396% |

For the same-site-only round trip the angular ratio crosses one near x=0.85899 and 2.20260 in the scan. These are diagnostic crossing points. The complete two-birth sum uses the eight unordered placement classes from the previous work with the boundary symmetry factor. It differs from the same-site-only curve in the figure. The duration is held fixed. **Physical four-volume differs.** The volume fugacity is one. These ratios cannot determine spontaneous growth.

The earlier control that changed q(6) and the entire longer-distance tail is a separate test. The results here show that q(6) alone can change the conclusion under this angular comparison. The relative concentration on repeated sites and the total weight of growing are different observables.

[All eight classes](compare_20261226_094822.json) · [Broad scan](six_20261226_094648.csv) · [Counting](compare.py) · [Sweep](isolate.py)

## Decision

Retain the maximal-determinant distance as a documented baseline, and keep single-anchor and unrestricted multiplicities as separate model choices. The paper gives no reason to tune either to make growth attractive. The next discriminating test would fix physical four-volume and duration, counting actual histories at a common resolution. A decisive comparison needs equal volume or a justified volume prescription. No production cosmology run was started.

### Reproduction

Use the directory layout in the archive, Python, NumPy, SciPy, mpmath and Matplotlib. From Choices run python -B followed by each script name in this order: births.py, recover.py, extract.py, certificate.py, finite.py, isolate.py, compare.py, figure.py. The archive preserves an earlier scan and the rejected 4/9 control. The extraction script writes a timestamped data folder in the parent Sewing directory. No paper or earlier simulation file was modified.
