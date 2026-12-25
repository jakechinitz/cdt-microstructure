# One switch, two meanings of growth

24 December 2026. Independent calculation for Jake. [Earlier clock calculation](JOINING_CLOCK.md) · [Port and spin operator](TWO_CONNECTIONS.md) · [Capacity and records](CAPACITY_AND_THE_CLOCK.md) · [Claude's order checks](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/order%20of%20updates/ORDER_RULE.txt)

**There is a common operation if the ten-cell partner is already prepared.** The same four-port exchange either rearranges one component or brings two together. The second interpretation consumes an entire ready connected component. If the input consists of unconnected capacity, preparing its correlations and making ten cells active is an additional part of the transition. The same exchange alone conserves total cell count.

The strongest equality is conditional. A scalar exchange that inspects only four unmarked ports and their old and new transports has one reduced matrix element on the compatible frame orbit. That equality does not carry over automatically to the coefficients in the connected-web model. I find different counting factors for the first and second joins, and an explicit counterexample to a unique strength once the surrounding relations are available.

## 1. Exactly the same exchange at four ports

Use an oriented presentation of the bipartite network. H and K are the old even tetrahedral frame maps from A to B and C to D. X and Y are the proposed maps from A to D and C to B. The exchange must take the two old B-side port slots into the two new ones. Return the frame on A around the alternating cycle. The test is

$$
W=H^{-1}YK^{-1}X=I .
$$

Under independent even changes of local frame this product changes by conjugation. It is an invariant test of the four maps together. The mirror operation on the six cage points is included separately in constructing the faces. I enumerated all 20,736 choices of the two A-side slots, two old maps and two allowed new turns. The 6,912 that reproduce the six-point bank map are exactly those with $W=I$. Each fixed input has three passing output turns among nine.

When $W=I$, choose a frame $p$ taking A's port to 0. Use $pH^{-1}$ on B, $pX^{-1}$ on D and $pX^{-1}K$ on C. All four maps become identity and all active slots become 0. Thus a frame-invariant scalar coupling restricted to this four-port data cannot distinguish the passing cases. This is a change of coordinates with the other ports transformed consistently. It is not a proof that the rest of their webs are equivalent.

I found identity return for all 213 saved outgoing swaps on 19 size-20 representatives, 4,473 on 154 size-30 representatives and all 82 extra sphere-preserving swaps identified in the 20-cell search. A competing twist cannot account for the extra moves. Identity return alone does not ensure legal topology or distinct neighbours.

For two copies of the ten-cell seed I tested all $20\times20\times9$ labelled proposals. Exactly 1,200 sew. Every one maps to the same joined representative under a relabeling and frame change. Each other proposal pinches at least one cell. [Frame, seed and counting results](same_join_results.txt)

### What the six rim passages do

For the first cut, send each rim edge into the second cut's frame by $K^{-1}X=Y^{-1}H$. Put a 1 in position $i$ if those two edges presently belong to the same ring. There are six bits $m$, computed from the quotient. They are properties of the web. They are not six new physical qubits in the theory.

Across the saved switches I checked edge by edge that the new mask is the complement $\bar m$. With $e$ ones before the switch the two faces initially touch $12-e$ distinct rings. Afterwards they touch $12-(6-e)$. The remaining rings are unaffected, hence

$$
\Delta R=2e-6.
$$

| Common rim passages before | After | Change in rings | Saved 20-cell swaps | Saved 30-cell swaps |
|---:|---:|---:|---:|---:|
| 0 | 6 | −6 | Join of separate components | Join of separate components |
| 1 | 5 | −4 | 57 | 2,004 |
| 2 | 4 | −2 | 38 | 1,457 |
| 3 | 3 | 0 | 48 | 380 |
| 4 | 2 | +2 | 30 | 349 |
| 5 | 1 | +4 | 40 | 283 |
| 6 | 0 | +6 | Undo the join | Undo the join |

I also checked all compatible turns on every host face at a representative donor cut for the seed and first joined host. The donor's 20 cuts form one orbit. The complement identity is a finite result on these moves. It is not an admission test for unexamined webs. A handle operation can also affect six rings. [Rim check](switch_rims_results.txt)

This resolves a sign confusion. Two separate seeds have 60 rings. Joining gives 54. The original connected seed had 30. The connected-region change is $+24$ because the second component supplied 30 and the switch merged six. The corresponding excess $R-2N$ changes by $-6$ over both components and by $+4$ relative to the original region alone. With all twenty cells already active, a negative kinetic sign for a change in **total** volume cannot be inferred from the growth of one connected component. A volume reconstruction or explicit coarse graining is needed.

## 2. What the capacity and history operators contribute

[Full theory](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex), particularly H.8–11, I.3, G.1–2, P.8–9, Q.11 and Q.11a.

* A partner exchange on existing ports is an involution. In the full primitive spin model a common exchange or full recoupling can transport all 256 four-slot states. Restricting to the transmitted subspace can discard components. The [earlier exact calculation](TWO_CONNECTIONS.md) demonstrates this distinction. A temporary mismatch need not be a permanent particle. A pure rewiring preserves a committed cell.
* In the Q.11 vacuum, one can exchange the two right virtual modes with the fermionic sign. The [two-bond calculation](../pocket/transition.py) gives zero bare overlap and unit transported overlap for the specified states. Using the frame prescription $\mathcal D(U_{\rm geom}\otimes I)\mathcal D^\dagger$ keeps the inner products. This prescription works for many choices of $U_{\rm geom}$. It does not select one. A controlled transport could need a nonlocal circuit.
* A number-preserving switch commutes with total active cell count. Its matrix element between active-number eigenstates differing by ten is zero. An actual activation must also map an available input to the donor state or directly encode the joined output. In a sequential realization one can write a marked channel as $J_e=S_e P_{\rm ready}V$, with preparation $V$, ready subspace $P_{\rm ready}$ and switch $S_e$. Its reverse uses the physical adjoint on the matched domain. A failed preparation or an unready input needs an output too. For example $V|r\rangle=\cos\alpha|{\rm ready}\rangle+\sin\alpha|{\rm other}\rangle$ can be completed by an orthogonal second column. The conditional switch is unchanged and its ready-branch matrix element varies continuously. This is one countermodel. A direct birth vertex need not factor this way. The extra input cannot be obtained by erasing a recoverable past.
* Many pasts weights complete maps. Given physical alternatives $a_r$ and final non-geometric states $h_r$, the observable weight is $\sum_{rs}a_r^*a_s\langle h_r|h_s\rangle$. An enumeration of the same physical history in different frames is counted once with its measure. Orthogonal records give a sum of probabilities. A coherent preparation with a common record keeps interference. A history that distinguishes the recruited component or the cut changes the reduction. A causal sequence of renewals is a possible clock, with no identity between that clock's tick and a specified recruitment duration derived here.

### A precise obstruction to fixing the magnitude by symmetry alone

Let $C|m\rangle=|\bar m\rangle$ on the six-bit diagnostic and let $P$ select $000000$ and $111111$. Then

$$
H_r=\kappa(I-C)[I+(r-1)P]
$$

is Hermitian for real $r$, positive for $\kappa,r\ge0$, invariant under all rim permutations and symmetric under exchanging the two ends of a transition in time. Its interior hopping entries are $-\kappa$, and its extreme entries are $-r\kappa$. On the actual graph one can put exactly these coefficients on each permitted pair of configurations together with its reverse. This is a sum of Hermitian two-state terms. The graph admission test is still required. I verified the reduced reversals for $r=0.2,1,2$. All these choices permit the same unitary capacity transport.

Even a smooth dependence on the six passages can vary the extreme relative to the interior. For instance $P$ on these masks is the polynomial $x(x-1)(x-4)/360$ at $x=(e-3)^2$. Measuring common ring incidence uses information beyond the isolated four port maps. A demand that the elementary scalar vertex have access only to those maps removes this freedom and gives equal per-switch magnitudes. Alternatively identical multiplicative factors for the six independent reversals with the same absolute strength give equality. The actual six passages share a tetrahedral web, so independence would need to be established. The counterexample proves underdetermination by the available kinematics, symmetry and reversibility. It makes no claim that all these generators have the required continuum limit.

Q.11 at lines 19864–19880 fixes the absolute transfer through a specified angle. It requires knowing which hinges sweep which angles in a joining history. It does not specify a real-time generator on this list of proposals. I.3 at line 11198 gives the ambiguity even for a completed gate. Q.11a at lines 20026–20113 and the summary at 20326 construct graph amplitudes from a chosen metric action, count normalization, area map and ordering. They supply a route to an amplitude after identifying the physical count displacement of these moves. No assignment of this ten-cell transition to those count operators was found.

## 3. From one microscopic matrix element to a connected-web coefficient

There are three different quantities to compare. One is the exchange matrix element for a fixed pair of bonds and turns. Another is the matrix element between normalized unlabelled sectors. A third is the coefficient $h$ in the earlier signed difference rule. Equating these three would give a spurious prediction.

**Explicit control with a prepared reserve.** Include the disconnected component in the physical graph. Assume common bipartition and frame parity conventions, an unmarked state uniform on each labelled orbit, one equal coherent real matrix element $k$ per admitted switch and no which-cut record. If each labelled source has $m$ neighbours in a target orbit and each target has $n$ reverse neighbours, counting labelled edges gives

$$
d_{\rm in}m=d_{\rm out}n,\qquad
|\langle {\rm out}|H|{\rm in}\rangle|=|k|\sqrt{mn}.
$$

Here $d$ counts labelled configurations in an orbit. The normalized orbit vectors divide the sum over the labelled edges by $\sqrt{d_{\rm in}d_{\rm out}}$. These are specifically the matrix elements of a permutation-invariant labelled Hamiltonian restricted to its symmetric sector. They are not an instruction to add a separate weight to an already quotiented history.

* **Two prepared tens.** With a common global orientation convention the disjoint automorphism order is $4\cdot60^2\cdot2=28,800$. The joined order is 24. This agrees with $m=1,200$, $n=1$. There is one physical split back to an unordered pair. The normalized coupling is $\sqrt{1200}|k|$. The old connected-only seed equation counts one host with 20 effective forward placements and two inverse sides, giving $\sqrt{40}|h|$. Matching just the magnitude gives $|h|=\sqrt{30}|k|$.
* **A twenty plus a ten.** For a child with $m_0$ saved host placements and turns there are $20m_0$ physical switches onto donor faces in the enlarged graph. Let $n$ be the number of splits to this parent. The connected rule counts $m_0/3$ forward and $n$ backward. The magnitude match is $|h|=\sqrt{60}|k|$. I checked the reverse multiplicities for all 154 child classes of the 19 parents. For class 1 the five forward counts are 120, 720, 720, 720 and 120, with reverse counts 3, 2, 2, 2 and 2. The 45,600 total across the 19 parents are inferred by donor symmetry and the saved host tables.
* **Three prepared identical tens at the beginning.** Any of three pairs can join. The first step gives $\sqrt{3600}|k|$ and hence a magnitude match $|h|=\sqrt{90}|k|$. The second gives the factor $\sqrt{60}$ above. It changes when the number of available components changes. Distinguishing a parent or introducing a historical mark can change these factors.

The 20-cell internal swaps out of class 1 illustrate the same reduction. Six land in class 2 with four inverses, six in class 3 with two inverses. Their normalized couplings are $\sqrt{24}|k|$ and $\sqrt{12}|k|$. If the microscopic vertex is uniform, $|k|$ is the old single-swap magnitude $|\tau|$ for this convention. **No one constant $h/\tau$ reproduces all these matrix elements in the prepared-reserve model.** These factors describe an explicit extra spatial component. They cannot be used as a prediction for a vacuum with unconnected input capacity.

### The diagonal is experimentally important in the toy

On the closed two-component input plus 19 connected twenty-cell classes I built the symmetric adjacency $A$ above in units of $k$ and the diagonal matrix $D$ of raw outgoing degrees. All switches, including the reverse, keep twenty total cells. With bend off, $k=0.514$ and model time $t=0.05$:

| Hamiltonian | Probability in the connected sector |
|---|---:|
| $k(D-A)$ | 0.06023% |
| $-kA$ | 60.3173% |

The off-diagonal entries coincide. Both are Hermitian and pass numerical reversal. Only the first annihilates the constant raw wavefunction. The first has a very large diagonal energy on the separated configuration. Its degree is 1,200 versus 13 at the first joined web. This example tests two different physical hypotheses about diagonal energy. No probabilities here are predictions for the original universe.

In fact the difference model with zero bend has a time-uniform upper bound. In units of $k$ the block excluding the separated state has spectrum bounded above by 40 using the raw absolute row sums. A highest eigenvalue is at least 1,200 by the seed expectation. The norm ratio of its exterior to seed component is at most $\sqrt{1200}/(1200-40)$. Thus the largest spectral weight on the seed is at least $1/(1+u)$ for $u=1200/1160^2$. The survival amplitude has magnitude at least $(1-u)/(1+u)$ by the triangle inequality. The chance to join never exceeds $4u/(1+u)^2<0.357\%$ in that model. [Rate checks](switch_rates_results.txt)

The phase convention matters too. In the connected model each join changes size by ten. Multiplying every size sector by $(-1)^{N/10}$ for the tested sizes reverses all join hopping signs and preserves swap signs. It leaves all diagonals unchanged. Changing a signed difference coefficient changes its diagonal too, so this rephasing does not generally remove the physical distinction. The earlier crossover $h=0.255915\ldots$ belongs to the previous diagonal and swap choices. Plugging a prepared-reserve factor into it would mix two models.

## 4. Independent answer to Claude's 70 failures

**The single swaps are sound in the sphere checks. Their two cut surfaces can be linked even with no common point.** This is relevant to amplitudes because a vertex claiming that remote histories factorize needs a test of independence.

I enumerated distinct-neighbour partner exchanges and turns on all 19 saved 20-cell representatives. There were 62,316 candidates after the neighbour filter. I found 61,738 pinches, 282 cases obstructed by binary first homology, one split and 295 passing sphere cases. The latter include all 213 saved moves and 82 additional ones. Every passing case has spherical link checks and a dual fundamental group presentation reduced to no generators by explicit eliminations. Thus hidden nontrivial fundamental groups of the individual extra switches do not explain the failures.

For one switch its support consists of the two closed cut hexagons, including the boundary. If their common subset is a forest with $v$ points and $e$ edges it has $v-e$ components. Gluing the two disks across $r$ such components creates $r-1$ independent cycles on the support, as seen by collapsing the two contractible disks to two nodes joined through those components. The original single-arc moves have no such cycle. The extra ones have one or two. A loop can thread a loop in the support of a second switch.

**Before either move**, on a three-sphere, take cycles on each support and compute their linking matrix over the field of two elements.

1. Build a spanning forest on the six-edge rims of the first pair. Use the chords to make cycles. The individual face boundaries are harmless redundant cycles.
2. Fill a cycle by a binary sum of faces of the original web, solving the edge-boundary equations. This is possible because first homology vanishes.
3. Push a cycle on the other support infinitesimally into the incident cells. Count its crossings of the filling modulo two. In code a binary potential in each vertex star changes value when a chosen face is crossed. Its arbitrary offset cancels on a closed cycle. Different fillings give the same result on the sphere. Exchange the two supports and verify the matrix transpose.
4. Predict the mismatch by the binary rank of that matrix. Separately construct the combined endpoint and calculate its first homology.

| Input set | Disjoint-support pairs | Rank zero and final $b_1=0$ | Rank one and final $b_1=1$ | Mismatches |
|---|---:|---:|---:|---:|
| 19 twenty-cell webs | 828 | 758 | 70 | 0 |
| 154 thirty-cell webs, follow-up test | 30,200 | 29,553 | 647 | 0 |

The 20-cell comparison checks all 758 successful pairs by the stronger sphere test. The 70 exceptions have nonzero binary homology. In the separate 30-cell check I took the 4,473 saved swaps and 756 further identity-return switches with $v-e\ge2$ and passing individual sphere checks. For a single-arc support the linking rank is zero by construction. The larger joint endpoint test checks binary first homology. Vanishing binary homology alone does not prove the endpoint is a sphere. The 30-cell library extends the earlier geometries and is a follow-up computational check, not an independent sample of nature. All tested ranks were zero or one. Higher ranks, tori and larger collections still require work. In particular, passing every pair need not certify triples.

This result predicts the 70 cases from the incoming geometry. It suggests keeping the two operations in a common admissibility test whenever their supports link. A local microscopic law must still explain how that information is available. A linking test cannot fix a matrix element. [Search results](same_switch_results.txt) · [20-cell linking](switch_link_results.txt) · [30-cell follow-up](switch_holdout_results.txt)

## 5. What would fix the remaining amplitude?

First determine the input state of the ten cells. A prepared closed web already has twenty bonds and geometry. A ready state in a nonspatial code needs a specified encoding into those bonds. A new output sector needs a vertex matrix element and its reverse. Next supply the labelled action or generator, including the no-change term and the unit of time. Finally specify the permitted turns, physical equivalences, measure, retained records and which boundary alternatives count coherently. The amplitude is then a matrix element between normalized physical states. Without that information, the strongest equal-rate statement is about the bare four-port exchange.

A useful next discriminant is the allowed operation on a single isolated seed with no ready donor. A generator made exclusively of existing-port exchanges gives exactly zero amplitude to enter the twenty-active-cell sector. Any proposal that passes this test has to identify the extra input or the active-number-changing part explicitly. The distinction is visible before a growth simulation or a fit to G.

### Reproduction

Use Python with assertions enabled in this folder. All source tables and manuscript files were read in place. I added independent checks only.

| Code | Test |
|---|---|
| [same_switch.py](same_switch.py) | Four-map invariant, exhaustive 20-cell exchange and pair endpoints |
| [same_join.py](same_join.py) | Frame orbit, donor turns, quotient multiplicities |
| [switch_rims.py](switch_rims.py) | Matched rim complement and unequal reversible couplings |
| [switch_rates.py](switch_rates.py) | Finite prepared-reserve evolution and degree bound |
| [switch_link.py](switch_link.py) | Mod-two linking before either rewire |
| [switch_holdout.py](switch_holdout.py) | Follow-up test on 154 larger representatives |
