# A reversible geometric move at fixed capacity

24 December 2026 · [Enumeration](slide_minimum.py) · [Symmetry and dynamics](reversible_moves.py) · [Results](geometry_move_checks.txt) · [Full theory source](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex)

**A pocket can open out into a wider bend with no new cells.** I found two kinds of two-bond exchange that do this on the actual cage network. The same search gives no such exit from the 128-cell flat torus. This corrects the earlier impression that swaps fail everywhere. The environment of the two faces matters.

The ontology and Many-Pasts constrain how to lift a reversible geometric operator to the substrate. They leave its couplings free. An extra assumption about how many bonds may change in a finite tick makes a large, testable difference. Under a strict one-exchange limit, unitarity can forbid an entire symmetry family of otherwise legal moves.

## 1. Exact search at constant capacity

I held fixed all cells, mirror classes, port slots and the four-distinct-neighbor rule. I used the H.9a cages with curved edge orders permitted. I required a connected three-torus with spherical point links and all ten points distinct inside each cell. This last condition is a strict test, beyond distinct neighbors. I imposed neither a limit on the length of an edge star nor a requirement that two cells meet along only one connected set. The test concerns allowed spatial endpoints. The existence of a causal four-dimensional interpolation is a further question.

One change replaces the partner or transport at one A port. For $M=2N$ bonds there are $2M$ single turns. For each pair, there are four double turns on the original partners and nine ways to cross the partners, including the three possible frame choices on each new bond. This exhausts distance one and two in a fixed marking, including arbitrary separations. The count is $2M+13\binom M2$ before exclusions. Labels in these counts serve as coordinates.

| Initial web | Cases covered | Genuine two-bond changes | Other passing cases |
|---|---:|---:|---:|
| Flat, 128 cells | 424,832 | 0 | 0 |
| One pocket, 138 cells | 493,902 | 18 | 2 equivalent seam turns |

The 138-cell result uses the pocket cut at flat cell 0, port 0, with the compatible maps from the [earlier construction](../pocket/FROM_FLAT_TO_TWO.md). Each of the 18 changes increases the number of bonds crossing from the original ten cells to the exterior from two to four. The minimum number of bonds whose removal disconnects the whole network likewise rises from two to four. Thus the narrow two-bond neck disappears everywhere.

| Geometry | Site count | Points | Loops by length 4, 6, 10 | All loops | Marked ways from the pocket |
|---|---:|---:|---|---:|---:|
| P, original pocket | 138 | 142 | 24, 250, 6 | 280 | |
| A, first opening | 138 | 140 | 22, 248, 8 | 278 | 6 |
| B, second opening | 138 | 138 | 20, 246, 10 | 276 | 12 |

B has exactly the flat count of two loops per cell and both short and long loops. The opposite signed deficits cancel in an equal-wedge sum. A flat-space score is insufficient to identify flat space. Neither opening is evidence for a smooth continuum.

### Two explicit witnesses

The notation $a.r$ denotes cell and port. The four digits specify the even port permutation before the cage mirror. Only the two listed bonds change.

| Type | Before | After |
|---|---|---|
| A | 0.1 → 65.1 with 0123 | 0.1 → 134.1 with 3102 |
| A | 128.1 → 134.1 with 3102 | 128.1 → 65.1 with 0123 |
| B | 48.1 → 113.1 with 0123 | 48.1 → 134.2 with 1203 |
| B | 129.2 → 134.2 with 3021 | 129.2 → 113.1 with 3210 |

A is especially simple. The two A ports exchange the entire outgoing connection, including its map. Each reverse restores the original list exactly. The two changed faces meet in one boundary arc, two edges long before A and four after. For B it is one edge before and five after. This supplies a local test in both directions. Checking the actual gluing maps and links still matters.

I propagated all possible images of cell 0 and all twelve even initial frames through the port transports. For an arc with transport $T$, the next frame must satisfy $T'h_u=h_vT$, which fixes it once the preceding frame is known. With mirror exchange allowed the pocket has six symmetries. Its 18 changes form three orbits of six. The last two orbits lead to isomorphic final webs. Thus there are **two unmarked destinations** in this convention. Histories and final shapes have different equivalence relations. No probability ratio follows from 6 versus 12.

### Why topology survives

* A single cut leaves the point-identification graph connected at every rim vertex, as checked on each initial web. Turning the face then pinches vertices. For two faces without common points this argument also excludes two independent turns.
* Two disjoint closed face discs have disjoint small ball neighborhoods. Cross-gluing joins these balls through their interiors while leaving both outer spheres unchanged. If the output is a manifold, the new connected piece meets the connected exterior on two disjoint spheres. The exterior still carries the three original first-homology generators, and the two attachments add at least one further cycle. This follows by joining the two spheres once through each piece, or from the degree-zero term of Mayer–Vietoris. The result cannot be the same torus. This exclusion covers distant pairs without brute-force matrix reductions.
* For incident cuts I recomputed the vertex equivalences after removing both joins and inserting each candidate. Then I checked connectivity, distinct neighbors, cyclic edge stars, point links and homology on the survivors. Each one of the 18 genuine changes passes an additional local topology proof.

For the last proof take the union of the two changed closed faces. In all 18 cases it is two embedded hexagonal discs glued along a single proper boundary arc with no other intersection, both before and after. It is a collapsible disc. Removing the union on either side gives the same open complement. In the disjoint collection of cages, the saturated set of points removed is generated by the four cut face copies and all unchanged identifications. The changed maps relate points already in that set. All identifications outside it agree.

Take a common fine barycentric subdivision of the cage pieces and truncate a small neighborhood of that set. The cut between the neighborhood and the untouched exterior can be chosen identically on both sides by giving the removed subcomplex value zero and the other subdivision vertices value one, then cutting at a small positive level. The regular neighborhood of a collapsible disc in a PL three-manifold is a three-ball by [Bryant, *Piecewise Linear Topology*, Corollary 3.17](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/pltop.pdf#page=13). The shared boundary identification extends across the balls by coning. This establishes the same topology relative to the exterior. The ball boundary may cut through cages. The test is more general than a refill whose entire boundary consists of intact cage faces.

The two 148-cell examples in the log also have fixed-size changes. A separate three-bond move shifts the second pocket between adjacent host faces. Its two ends have different loop spectra. The two-bond test already suffices for the minimum at the one-pocket state.

## 2. What follows from coherence?

Work in the physical graph basis with the correct inner product, orthonormalized where needed. Assume a finite retained sector with reversible linear evolution and no lost which-geometry record. Preservation of every superposition's norm implies $U^\dagger U=I$ by polarization. At fixed finite dimension the map is unitary. A differentiable time-homogeneous group with $U(0)=I$ gives $H=i\dot U(0)=H^\dagger$ and $U(t)=e^{-itH}$ in units with $\hbar=1$.

A generator coupling $g$ to $h$ must therefore include $H_{gh}=H_{hg}^*$. Equal forward and reverse probabilities in a particular finite tick do not follow in general. The inverse tick is $U^\dagger$. Neither reversibility nor coherence demands a nonzero coupling. Even a graph-diagonal phase evolution satisfies them. If all alternatives are required to communicate, that is a connectivity condition on the dynamics. It does not identify the elementary edges or their rates.

Q.11a gives the coherent lift $\mathcal D(U\otimes I)\mathcal D^\dagger$ in the common frame. H.10 and P.2 allow the replaceable old information to be exported independently. For fixed cell count the residuals can be prepared identically and a common marking used. This is a finite compatibility construction. The locality and physical implementation of the frame transport remain input data.

For any allowed move graph one example of a compatible generator is

$$
H=\sum_g V_g |g\rangle\langle g|
+\sum_{\{g,h\}} w_{gh}
(|g\rangle-e^{i\phi_{gh}}|h\rangle)
(\langle g|-e^{-i\phi_{gh}}\langle h|).
$$

Real diagonal $V$, real positive weights and a consistent orientation suffice. Equal weights on symmetry-related edges respect the symmetries when the phases also transform appropriately. The two exchange families can have different couplings. With zero phases and constant $V$ even fixing a uniform stationary amplitude leaves arbitrary positive weights.

Take a three-shape truncation in an orthonormal basis P, A, B with real off-diagonal couplings $a$ between P and A and $b$ between P and B. All other entries vanish. From P the first maximum of transfer gives destination probabilities proportional to $a^2,b^2$. The checks give 50/50 and 20/80 for two choices. Both directions are present, and both choices preserve coherence and all stated spatial symmetries of the unmarked shapes. These are examples of freedom under the stated principles. They do not claim to implement the additional CDT history sum or Einstein/ADM generators. Q.11a–b and Q.13 (source lines 20026–20115, 20248–77 and 20321–28) distinguish those selected dynamics from the underlying premises.

## 3. An exact clock restriction on a marked web

Now add three conditions. Each marked web carries a single complex amplitude. Distinct placements can be resolved relative to retained reference data. In one **finite** tick the unitary connects only states differing at most at two A ports, with every endpoint connected, embedded and of the prescribed topology. This support bound is stronger than a two-bond Hamiltonian. It is also stronger than a rule that allows many local gates in a layer.

If two allowed outputs share exactly one possible predecessor they cannot both receive a nonzero amplitude from it. Orthogonality of the corresponding rows of $U$ would require a sum with just one nonzero product to vanish. The same argument holds for columns.

Apply two exchanges $i,j$ acting on disjoint pairs of bonds at P. The states P$_i$, P$_j$ differ in four slots. A common predecessor within distance two of both must agree with each in precisely two of those slots. B-port uniqueness forces each exchanged pair to remain together. Hence only P and P$_{ij}$ are possible. If the combined web pinches a cage, at least one outgoing amplitude must vanish.

The code finds such a conflicting pair within **each** six-member B orbit. For example, changes 3 and 6 are separately legal and jointly pinch. A scalar tick symmetric under all six pocket symmetries must therefore give zero amplitude to both B orbits.

A has a further obstruction. Three disjoint exchanges (0, 1, 2) form a rotational triplet. If all three amplitudes leave P, row orthogonality forces both return links from every double configuration to its two single configurations. Two such doubles share a single as an output. Column orthogonality now forces a triple as their other common output. But the triple disconnects the web into components of 128 and 10 cells. The other rotational triplet (5, 8, 13) has the same problem. This excludes A even under the three rotations preserving the mirror classes.

**Together the restrictions freeze every shape change from P in this specific scalar, fully symmetric, one-exchange clock.** This conclusion does not transfer directly to an unmarked quotient, extra internal states, a clock distinguishing one side, or a finite exponential with multiple exchange paths. The support argument uses distinguishable marked states. It would be incorrect to count gauge copies as orthogonal outcomes for this proof.

## 4. An explicit reversible operator on eight real webs

Keep a chosen orientation and one threefold orbit of B moves, numbered 3, 9 and 14 in the code. This is an extra choice. Their bond pairs are disjoint. All eight subsets give embedded connected tori. For all twelve edges the changed faces meet along one edge before and five after, so the ball proof applies throughout. Each switch reduces the loop count by four in its forward direction. The eight states have 280, 276, 272 or 268 loops.

Use bits $x_0,x_1,x_2$ to indicate the three exchanges. On these eight marked states define

$$
S_i|x\rangle=(-1)^{x_{i-1}}|x\oplus e_i\rangle,\qquad
K=\frac{S_0+S_1+S_2}{\sqrt3},
\qquad U(\theta)=\cos\theta\,I-i\sin\theta\,K
$$

with indices modulo three. Each $S_i$ is its own Hermitian inverse. Each pair anticommutes. Thus $K^2=I$, $U(-\theta)=U(\theta)^\dagger$, and the gate respects cyclic permutation of the three axes. Each tick changes at most one pair of bonds. The sign reads the configuration of another switch. This is a constraint on changed bonds, with no proof of a single-cell circuit implementation.

Two paths round any square cancel. With equal magnitudes and this involution requirement the opposite path signs, or an equivalent relative phase of $\pi$, are forced by the vanishing off-diagonal of $K^2$. Replacing the signed generator by its entrywise magnitude still gives unitary time evolution upon exponentiation. It allows two-switch amplitudes within a finite tick. At parameter 0.46, the probability from 000 to 011 changes from numerical zero to 0.00441896. No assumption here selects a physical time scale.

### Many-Pasts test

Start at 000 and apply two full switches, $\theta=\pi/2$ each. With no intermediate record the result is $-I$ and return is certain. Attach a normalized record to each intermediate alternative with common pairwise overlap $1-d$, for $0\le d\le1$. Such records can be made as $\sqrt{1-d}|*\rangle+\sqrt d|i\rangle$ with orthogonal flags. After ignoring those records the intermediate density matrix is $(1-d)\rho+d\,\mathrm{diag}(\rho)$. The final return probability is $1-2d/3$. Each of the three double changes has probability $2d/9$.

A record that a tick happened can be the same on each alternative. A record distinguishing the intermediate geometry has different consequences. The latter interaction changes the reduced dynamics, even if nobody reads the record. This supplies a test of the history coupling independently of any gravitational target.

## 5. What the move rules buy us

The smallest proven change from the pocket uses two bonds. The flat state remains isolated under these rules. Moving beyond flat space still needs a larger legal fixed-count move, a different configuration space, or a change in active capacity. For a reversible simulation I would use the verified exchanges as candidate **generator** terms, preserve the common frame and test phase and history choices separately. Treating every allowed exchange as a mutually exclusive one-tick draw would impose an additional clock and a record.

Run `python -B slide_minimum.py` and `python -B reversible_moves.py` from this directory. They read the earlier pocket description and independent geometry routines. The log's 64-subset diagnostic intentionally includes rejected graphs. A status of “possible” in the conflict search means the obstruction tested there did not fire. The certified eight-state family uses the separate disc and link checks. No paper, earlier run or VM bundle was changed.
