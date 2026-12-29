# What happens when the two sides of space can turn relative to one another?

26 December 2026 · Native simplex sum, target 512

**The new move redistributes the load on points. It failed the overall sampling test.** I would keep it available for diagnosis and leave it off by default. The main new result is a way to distinguish a narrow spatial cross-section in the web from one that can actually be a moment on a clock.

![Paired agreement and minimum cross-sections](rotation.png)

## Comparison at fixed weight

Six new chains, three preparations and two seed sets, 16,000 sweeps apiece. The control is the same six starts, seeds and budgets from Local mixing. Initial arrows, simplices and winding offsets match byte for byte. Production used the previous angular weight and volume control with no concentration penalty. Time still has a fixed ten-edge circumference. The volume target is soft. Mean four-volume was 641.3 pieces before and 642.0 with rotation.

Each entry is the larger of rank-normalized split and folded R-hat over the six chains. All six observables were required to be at most 1.10 on the final half.

| Observable | Previous | Rotation |
|---|---:|---:|
| Four-volume | 1.087 | 1.060 |
| Vertex count | 1.121 | 1.134 |
| Vertex density | 1.069 | 1.162 |
| Distance in the full web | 1.115 | 1.188 |
| Busiest vertex share | 1.105 | 1.090 |
| Unit timing mismatch | 1.101 | 1.097 |

Both groups of three new chains individually missed the distance criterion, reaching 1.191 and 1.187. This is evidence against treating the new proposal as an overall improvement at this budget. A comparison of two sets of seeds cannot establish a systematic speed difference.

**Agreement on a large peak does not make the peak smaller.** The average busiest share was 15.2% before and 15.5% with the new move. In the comparison windows 5,580 rotations succeeded. Of these, 5,576 changed the allocation and a mean of 22 incidences moved per accepted rotation. The estimated peak autocorrelation time averaged 33.8 recorded samples before and 27.3 with rotation. These estimates are noisy. Samples at or above 19% rose from 8.5% to 10.6%. There were 50 and 74 such episodes respectively. Mean observed duration fell from 4.10 to 3.45 samples, with observations every 20 sweeps and censoring at the window edges.

In the 610–680 volume band, removing the busiest point and renormalizing the remaining incidences left almost the same concentration in both groups. With rotation this index averaged 0.01029 for samples with peak at most 15% and 0.01014 for samples at or above 19%. The other points do not appear to concentrate together when one becomes unusually busy.

## A geometric finding independent of the clock choice

I searched for closed spatial surfaces made of whole tetrahedral walls. Five is the smallest possible count in this simplicial complex. One tetrahedron has four triangular sides, and a different tetrahedron is needed across each. A five-tetrahedron surface of this kind is the boundary of a missing four-simplex. All its edges are spacelike.

For each candidate I verified that deleting its vertices leaves a connected complement with a single-valued integer winding potential. Every walk winding once around time must therefore touch the candidate. A winding-one walk of length ten gives a strict upper bound of ten pairwise vertex-disjoint candidates. An exhaustive search over the competing vertex sets gave the following counts.

| Snapshots | Number of candidates per web | Maximum disjoint per web |
|---|---:|---:|
| Previous, 12 midpoints and endpoints | 39–62 | 8–10 |
| Rotation, 12 midpoints and endpoints | 31–54 | 7–10 |
| Spread start, both seeds | 0 | 0 |

The spread preparation obeyed the same ten-edge rule with no such cuts. Its two new endpoints contained nine and ten disjoint cuts. The bottlenecks can arise in the simulation without being present at the start. Both samplers exhibit them. This count is a diagnostic added after the primary screen. The snapshots are correlated, small and insufficiently mixed.

## Which cuts can be moments?

The maximum disjoint count measures spatial structure. Assigning all those cuts distinct times on the same piecewise linear clock is a stronger demand. A direct constrained solve did not certify the complete selected pack on any snapshot. That outcome is not a proof of impossibility.

I divided each selected pack into intervals and searched for compatible subgroups. The resulting clocks were checked with integer arithmetic, including the entire preimage of each selected phase. A phase had to contain exactly the five tetrahedra, with no other component anywhere in the web.

- All 12 rotation snapshots admit at least two distinct minimum-size moments on a single clock. Nine admit at least three.
- Seven previous snapshots admit at least two by this method, including two with at least three. Five searches were inconclusive.
- These are lower bounds from specially chosen clocks. The original unconstrained clocks on the 12 new snapshots placed none of the selected five-vertex sets at exactly equal phase. Those clocks can still pass close to narrow sections.

The clock is a measurement applied after sampling. No change of measure or new clock cost was used. The number of cuts is not a count of physical contractions. It does not prove that the universe repeatedly shrinks to five cells. The certified clocks give examples of allowed slicings, and the inventory of embedded spatial surfaces is independent of slicing.

## Decision

The sampler still lacks reproducible agreement across initial conditions. No expansion curve or de Sitter test is warranted. The most informative next test is to measure how much four-volume lies between narrow sections as the sampler moves, using the web itself before choosing a clock. A rotation changes which points line up while preserving both sides of the chosen surface. A move that changes the amount of geometry on either side targets a different obstruction. First check whether those volumes actually retain memory of the start.

The experiment used no old CDT data. No manuscripts or prior research files were modified. See PLAN.md for the original criteria, METHODS.md for the transition rule and the archive for the evidence and verification scripts.
