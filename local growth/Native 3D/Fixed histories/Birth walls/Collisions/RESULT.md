# Colliding births in a closed four-direction history

**What works.** The assigned births can overlap while one edge is still unfinished. The new construction fills that case without a local repair, and keeps the four directed primitive outputs of the pile rule. In the three-birth example, 461,744 four-dimensional pieces passed the checks. The completed web has 343 events per tick, up from 64. I measured the intrinsic three-volume separately.

**What this establishes.** These are actual finite histories on a spatial torus with imposed births. No history was drawn from the gravitational sum. The larger final size follows from copying all four directions and allowing the sheets to finish. The nontrivial tests concerned the region between the regular ends. I added a prescription for the lengths of long links. Its effect on the score is large.

![Volume and event count at the two collisions](slices_20261225_225610_394702.png)

[Main tests](suite_20261225_225401_389761.jsonl) · [Extended window](extension_20261225_225513_648883.jsonl) · [Spatial volumes](slices_20261225_225610_394702.jsonl) · [Independent graph checks](pile_20261225_225449_918734.txt)

## 1. Correcting the first collision argument

The three-tick obstruction from the previous note held for the earliest clock. For n aligned births at tangential origin on successive old levels h=0,…,n−1, a different clock works for arbitrary n. For old event (x,h) use

    T = sum(x) + h + min(max(h,0), max(n+min(x),0), n).

For a copy use its parent's time plus one. On the active side this includes all earlier births. The extra delay is nondecreasing in every coordinate. Along an old cube diagonal it increases by at most one because both arguments of the minimum increase by at most one. Every subdivided prism flag therefore spans at most five ticks. When a flag begins or ends on an inserted layer it is contained between the two opposite old corners. All arrows are positive and the original five gap patterns suffice.

The finite solver also computed the least allowed clock by propagating T(v)≥T(u)+1 on each arrow and T(first)≥T(last)−5 on each piece, starting from the old times. It agreed pointwise with the formula for 0, 1, 2, 3, 4 and 6 births. For six, the peak duration of a link falls from seven ticks to two. All 100,644 pieces and 30,018 null interior walls pass. The earliest change to the previous clock is at −14. A fixed online buffer cannot handle this family for unbounded n. [Code](parallel.py)

This trick does not extend to all four directions. In Claude's 4-wide closed UP example a pair of vertices in a single piece has a six-arrow directed path between it. The six positive integer intervals contradict a total span of at most five. This follows even with unlimited retiming. Run [clocks.py](clocks.py) for the cycle certificate. The same obstruction exists in the direct construction where a primitive arrow alone lasts seven ticks under the chosen clock, with the stronger clock-independent contradiction requiring an actual long path. I have not excluded alternative triangulations or clock conventions.

## 2. Construction of the closed history

The starting history is the integer four-axis lattice with clock equal to coordinate sum and spatial periods n(eᵢ−eⱼ). The test sites are old labels, not arbitrary newborn vertices. A birth is the prescribed copying of one sheet in each of the four families at the same anchor. The old anchors and their original and actual times are recorded in the data. A future event can acquire a different tick after earlier births.

For each old label x, let hᵢ(x) count the births that reach x using only the other three axes. In the torus chart the i residue must agree. The sum of the other three forward residues must be at most the old time difference. The difference left over is a multiple of n. At x make the product of slots 0 through hᵢ in each family. Each arrow advances its own slot, or advances the old coordinate and resets that slot when the top is reached. All other slots keep their numbers. There are exactly four outgoing arrows. The construction identifies indistinguishable copies at the same position in a pile.

**The collision step.** Build from the full list of births in one pass. For each old unit cube, take in each direction the largest height on its starting face. Make the rectangular product of those slot ranges with a final position for the next old label. At a grid point advance precisely the axes in their final position. Clamp each remaining slot to the height available at that old label. Split each little cube in its 24 coordinate orders and drop chains with a repeated vertex. This is the lower collapse of missing slots. It avoids asking which side of an already changed simplex to copy next. Use the longest directed path from the initial sheet for the clock. [Builder](direct.py)

A separate [sequential implementation](pile_check.py) inserted the sheets one by one, walking along the old graph and placing each copy on top. With birth and family order shuffled, all arrows agreed in 30 comparisons, including a repeated birth at one site and a three-birth test. The tests concern anchors on the original lattice. This does not establish a unique microscopic history measure.

Claude's upper collapse supplies a useful cross-check. In the interior of the 4-wide single-birth case, I also found 110 events with more than four outgoing consecutive simplex edges. Removing edges already represented by longer directed paths left four arrows in each of the 2,105 events tested, one in each family. This worked in five UP histories. Counting only primitive order relations as information transfers is an interpretation. It does not by itself give a unitary evolution. [Audit](cover.py)

## 3. One extra assumption for the lengths

In units of the ordinary link use the Euclidean squared distance q(m)=2m(6−m)/9 for 1 through 5 ticks. Extending that polynomial gives q(6)=0. For longer spans I used a **maximum determinant extension of the step Gram matrix**, a new modeling assumption.

Five consecutive formal step vectors have diagonal 10/9 and off-diagonal −2/9. Retain each such block exactly. Given the last four, the projection of the next step on them is minus half their sum. This follows by solving the four equal inner products, since each Gram row sums to 4/9. Its orthogonal residual has squared norm 2/3. Choose this residual orthogonal to all earlier steps. This maximizes the determinant at each extension by maximizing the new independent squared length in Gram-Schmidt. The optimum remains attainable at all later extensions. These formal vectors encode a distance kernel. Each actual piece is still four-dimensional.

Writing c for the lagged inner product gives

    c₀=10/9, c₁=…=c₄=−2/9
    cₖ=−(cₖ₋₁+cₖ₋₂+cₖ₋₃+cₖ₋₄)/2   for k≥5
    q(m)=m c₀ + 2 Σ_{j=1}^{m−1} (m−j)cⱼ.

For example q(6)=4/3. There are no free lengths or fitted numbers. There are multiple shapes. A control kept only the original four-step block and used the analogous three-step projection with coefficient −1/3. It first differs at q(5). The prior five-step extension itself was a choice about the allowed Euclidean shape.

Positive residuals make the Euclidean Gram matrix positive definite for distinct ranks. The additional continuation used throughout is q_L(m)=q(m)−2(m/3)². It subtracts a rank-one form. For m≥4 the end-to-end interval is timelike. Check 4 through 7 directly and then apply the Euclidean triangle inequality in blocks of four. Hence every piece has exactly one time direction and a timelike clock gradient. Every span-three tetrahedron is null, and wider walls are timelike. This proves signatures, not the orientation of the gluing. The latter was tested on each interior null wall. [Geometry and action](shape.py)

## 4. Results

| Prescribed case | Pieces | Interior null walls | Final events per tick | Peak intrinsic volume | Angular ln W | Control ln W |
|---|---:|---:|---:|---:|---:|---:|
| Empty | 35,328 | 33,792 | 64 | 64.0 | 0 | 0 |
| Single | 99,528 | 90,744 | 125 | 130.3 | −11.09 | −2.86 |
| Second inside unfinished edge | 238,416 | 216,588 | 216 | 233.0 | −29.48 | −12.37 |
| Adjacent | 218,328 | 201,948 | 216 | 226.2 | −13.46 | −2.63 |
| Same site twice | 223,680 | 211,272 | 216 | 226.7 | +4.18 | +4.84 |
| Same tick apart | 243,816 | 225,128 | 216 | 232.2 | −19.33 | −7.04 |
| Second after healing, extended | 358,512 | 336,750 | 216 | 224.6 | −33.05 | −9.46 |
| Three overlapping | 461,744 | 420,688 | 343 | 371.2 | −62.01 | −23.71 |
| Unfinished, starting at 125 | 446,832 | 409,236 | 343 | 371.5 | −58.63 | −24.12 |

Durations vary to include the healed region. The first window for the later birth clipped curved hinges at tick 49. I extended it by nine old ticks and retained both records. The table uses the second window. Every case had zero interior folds, wrong-order steps, unpaired interior walls, overfull walls, wrong primitive relations and missing interior arrows. In the auxiliary drawing xᵢ+rᵢ/(1+hᵢ) all oriented determinants were positive and the summed volume agreed with the original box. These are finite incidence and embedding checks. A proof of validity for arbitrary pile multiplicities and a general link-sphere verification remain open.

[Slices](slices.py) uses coarea on each Lorentzian piece. For tick knots R the density at z is 4 Σᵢ (z−i)₊³ / product over j≠i of (j−i). Multiply by the absolute four-volume and clock-gradient magnitude and sum. Normalize to one regular spatial site. At half-ticks the profile differs from event counting. The endpoints agree once the web is regular. Peaks in this table are sampled half-tick maxima. The first geometric change can precede the parent because a single piece can span many ticks.

The scores use only 0.04593 times the Euclidean sum of triangle area times angular deficit over complete interior stars. The two prescriptions change a single birth's log score by about 8.23. The same-site case illustrates why treating these as probability ratios would be premature. Volumes and durations differ, and no volume term, symmetry factors, multiplicities or normalization have been applied. The result gives no preferred birth rate.

## 5. Distance to the goal

[The CDT comparison](https://arxiv.org/abs/0807.4481) concerns a macroscopic profile and fluctuations obtained from a gravitational path integral. This test supplies geometry for proposed histories. I cannot justify a claim of equal or fewer assumptions yet. Besides the starting web and the paper's weight, the test uses the four-family copying rule, a slot construction, a clock, a length extension and a continuation. The largest span seen was 12, the largest primitive delay seven. The 3-birth interior included 930 events with fewer than four inputs. Reversal swaps input and output deficits. Neither a reversible microscopic transfer nor a common matter light cone has been established.

The next useful test is whether the same class admits a well-defined reverse removal and a count of distinct histories when copies merge. Compare histories at matched boundary conditions, duration and physical four-volume. Use both length prescriptions as controls. If they select incompatible behavior, the paper must select or replace the length prescription before a costly run can decide anything about this theory. Count fluctuations as well as the mean. A growing torus alone is insufficient.

## Reproduce

Run python -B suite.py, extend.py, pile_check.py, slices.py and plot.py in this directory with Python, NumPy and Matplotlib. Each writes new timestamped data or a chart named after the latest slice data. For the UP comparison, clocks.py and cover.py read Claude's source files from the workspace or the inputs subfolder in the archive. Those files and the published papers were left unchanged.
