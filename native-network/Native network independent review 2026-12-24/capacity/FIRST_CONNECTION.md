# The first connection and the origin of a swap

Independent calculation for Jake · 24 December 2026

[Prior switch test](ONE_SWITCH.md) · [Fresh bond test](WHERE_THE_BOND_COMES_FROM.md) · [Paper guide](TWO_LINK_SOURCES.md) · [Claude’s synthesis](../../Space%20from%20connected%20cells%20what%20we%20have%20arrived%20at.md)

**A reversible operator that forms and dissolves one bond can generate partner exchange.** I found a simple example, then a second construction that can build a closed ten-cell seed without naming its partners beforehand. The second also gives a clean swap when the unbound branch picks up a relative phase of $\pi$. A controlled fermionic permutation realizes that phase in the chosen vacuum. I find no argument that this permutation must occur.

The inputs do not fix the first nonzero interaction, its candidate partners, its duration, or the amplitude of the unbound branch. The distinction matters because a strict geometry of complete tetrahedra admits no intermediate slice containing just one bond between two new cells.

## 1. Begin with two units and as little else as possible

Two **whole cells** would require four distinct neighbours each. Two **capacity inputs** can be a pair of candidate primitive slots. They need not already be spatial cells. Naming them A and B is a way to specify a conditional calculation. Admitting them to one interaction is already a causal condition. Neither a distance between them nor a time before the first record has been assumed.

The [full paper](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex) states its inputs at lines 118–146 and 234–246. B.1 at 3836–3852 compares the two sides of a shared face after transport into a common orientation. B.4.3 at 4668–4683 requires different neighbours and one copy of each routed letter. G.1–2 determines when alternatives interfere. P.4 and P.9 distinguish the record root from a prior history. Q.9 at 19351–19384 separates matching from the choice of action. Q.11 and Q.11a at 19762–19860 and 20026–20113 supply the slot encoding, bond vacuum and frame-covariant lift. The unlimited pool comes from the research proposal. Its input state and dynamics are additional data.

Three separate questions can be answered.

**Can two completely isolated systems correlate themselves?** Start from a product state and a generator $H_A\otimes I+I\otimes H_B$. Its exponential factorizes. A product remains a product. Producing the pure entangled bond requires a joint interaction, a shared resource or a different boundary state. A conditional collection of pasts alone supplies none of these. Two units can have no prior spatial bond and still be eligible for a joint law. If the eligibility rule requires a pre-existing spatial path, an empty network is absorbing. A first contact would have to be allowed without that requirement, or the theory would have to start at a connected boundary.

**Does the primitive matching term make the first bond?** For the selected spin-$3/2$ slots the mismatch is $Q=6P_0+5P_1+3P_2$ and the transmitted projector is $P_3$ of rank seven inside 16 dimensions. The weight for two independently unpolarized inputs is $7/16$. Any real-time generator $f(Q)$ commutes with $P_3$. It cannot increase that weight. Averaging the matching *effect* over an independently unknown relative spin frame gives $(7/16)I_{16}$, since $\mathrm{Tr}_B P_3=(7/4)I_4$. This is a statement about inputs and measurements. It is not a rate of geometric creation. The seven-dimensional fusion map also cannot reversibly swallow sixteen independent states. H.11 retains the complementary nine in its selected vertex. With four fixed primitive slots the bright-to-bright re-pairing has rank 28 out of 49 in aligned frames. A complete vertex must keep an appropriate complement or allow other outcomes. I rechecked this exactly.

**Does the Q.11 bond Hamiltonian prepare its ground state?** The virtual mode Hamiltonian simplifies to $I-(c_A^\dagger c_B+c_B^\dagger c_A)$. Its ground state is $\omega=(|10\rangle+|01\rangle)/\sqrt2$. The squared overlap with that state stays exactly $1/2$ during unitary evolution starting at $|10\rangle$. Even maximal entanglement at another relative phase would not be the specified vacuum. Starting with two empty modes also fails, because the Hamiltonian preserves occupation. These modes are virtual observables in the 1680-state encoding. They are distinct from the primitive spin inputs above.

The missing datum can be written directly. Let $P_{\rm free}$ and $P_{\rm bound}$ distinguish available and paired sectors. Formation by continuous dynamics requires a path of nonzero off-diagonal couplings between them. When the two sectors exhaust the space it requires $P_{\rm bound} H P_{\rm free}\ne0$. Diagonal energetic preferences can influence a transition once that coupling exists.

## 2. A single common operation

I introduced a **partial matching** $S$ as a quantum state of the relations. An unbound port has no incident edge. During this internal calculation it can be free. An allowed addition $e=(A,B)$ needs two free ports, a permitted turn and no repeated neighbour. The physical boundary must still pass all the geometry tests. Write

$$
H=\sum_{S,e} g_{S,e}|S+e\rangle\langle S|\otimes V_e
+\mathrm{adjoint}+H_{\rm diag}.
$$

Here the adjoint undoes the connection. In one oriented reference convention each free A mode is occupied and each free B mode is empty. Both are independent inputs. The even, number-preserving rotation

$$
V_e=\exp\!\left[\frac{\pi}{4}(c_B^\dagger c_A-c_A^\dagger c_B)\right]
$$

takes $|10\rangle$ to $\omega$. The assumed A/B resources, candidate interaction and a phase convention are real inputs. This does not create a fermion from the vacuum. With one candidate at zero detuning, a real positive $g$ gives the amplitudes $\cos(gt)$ to stay and $-i\sin(gt)$ to bind with the rotated state. A complete reversal returns both factors. Physical matter creation is not assigned to this virtual occupation.

There is a useful consistency check. Even rotations on disjoint modes commute. Let $D_S$ be their product for a partial matching. Then $D_{S+e}=V_eD_S$. The geometry-only calculation lifts by the common frame as in Q.11a. Along any such path the rotations telescope to $D_{\rm out}D_{\rm in}^\dagger$. The final vacuum does not retain the order of preparation. The operation is a full unitary on the virtual register. It does not reproduce the ordinary endpoint exchange on every possible excited state. Residual labels, persistent matter and fresh purifications must be supplied consistently in any full model.

**A stringent limit.** If every intermediate state must itself be a union of fully occupied tetrahedra and inactive units with degree zero, the projection of this single-link hopping term into that subspace is zero. No single edge can complete four ports. A viable interpretation therefore needs virtual intermediate states inside one vertex, a larger physical space of open boundaries, or a simultaneous many-bond transition. A numerical substep need not be a renewal or carry a separate clock reading.

### Two existing bonds

Take the four ports A, C and B, D. The candidate matchings are the empty matching, four one-link matchings and two perfect matchings $O=(AB,CD)$, $N=(AD,CB)$. At uniform strength $g$, no detuning and with all other ports spectators, I diagonalized this seven-state problem and tested the 112-dimensional lift including all four virtual modes.

$$
\langle N|e^{-itH}|O\rangle
=\frac{2+\cos(\sqrt6\,gt)-3\cos(\sqrt2\,gt)}{6}
=\frac{(gt)^4}{6}+O((gt)^6).
$$

The symmetric combination of complete matchings has a three-level chain with couplings $\sqrt2g,2g$. The antisymmetric one has a two-level chain with coupling $\sqrt2g$. The difference of their return amplitudes divided by two gives the result. Exactly four shortest orders contribute. Remove both old bonds in either order, then make both new ones in either order. The coefficient is $4/4!$. The amplitudes add with the same fermionic sign in the supplied transport. At $gt=2$ the swap probability is about 70.55%, and 28.21% remains in incomplete configurations. This is a genuine transition, with no direct swap term. It is not a clean closed-slice gate. Exact unit swap would require simultaneous extrema of the two cosines, excluded by their irrational frequency ratio.

On the chosen vacuum the four-step transported state agrees with the fermionic right-end exchange to better than $10^{-14}$. On the full register the two maps have Frobenius distance $\sqrt{32}$. Transporting arbitrary committed matter by the same prescription is a separate test.

### What goes into history?

If the two alternatives $|10\rangle,|01\rangle$ leave states $h_A,h_B$, the fidelity of their equal-amplitude superposition to $\omega$ is $(1+\operatorname{Re}\langle h_B|h_A\rangle)/2$. A pure bond requires no surviving information about the occupied end in this frame. The fact of a completed relation can remain observable. An exported renewal can retain old data. Distinguishable intermediate orders or a persistent record of how far formation proceeded can spoil the coherent reversal.

For four *distinct* ordered paths of equal leading amplitude the squared coefficient is $16/(4!)^2$ when the records agree, versus $4/(4!)^2$ for orthogonal records if the path amplitudes themselves are kept fixed. If two orders are redundant descriptions of one history they must not receive extra weights. The Hamiltonian exponential already supplies the ordered integration factor. The paper fixes the interference rule. It supplies no requirement that all virtual paths leave distinguishable records.

## 3. Cost of building a complete cell network link by link

I used the saved smallest ten-cell sphere, holding its labelled endpoint and each turn fixed. The following are powers for a generator that changes exactly one matched pair at a time. No physical time unit is inferred.

| Fixed transition | Minimum single-link operations | Magnitude of leading amplitude at equal strength |
|---|---:|---:|
| Two free slots to a specified bond | 1 | $gt$ |
| Swap or join two prepared components | 4 | $(gt)^4/6$ |
| Empty ten-unit input to specified seed | 20 | $(gt)^{20}$ |
| Recruit ten unbound units through an existing face | 22 | $(gt)^{22}/3$ |

A seed has twenty bonds. Attaching ten inactive units removes one old bond and makes nineteen internal plus two cross bonds. The old one must disappear before both cross bonds. Among the three affected operations this happens one third of the time. The other nineteen can be interleaved freely under this test. This gives $22!/3$ shortest sequences. A connected ten-cell donor changes the count because its bonds already exist.

I also assigned a trial energy $\Delta$ to each partially occupied cell, with zero energy for completely free and complete cells. This is a stress test of a rule that makes partial cells expensive. For one specified endpoint all shortest paths have the same sign. If $S$ is the set of toggles done and $c(S)$ the number of incomplete cells, the dimensionless path sum is found by adding the values at all legal immediate predecessors and dividing by $c(S)$ at each internal step. Use one at the empty input and no division at the target. The denominators are the virtual resolvents at zero input energy. All allowed proper prefixes have positive cost. Integer arithmetic sums the shortest paths without sampling.

| Transition | Leading effective hopping magnitude |
|---|---:|
| Four-port swap | $g^4/(4\Delta^3)$ |
| Specified seed | $7812.273245\,g^{20}/\Delta^{19}$ |
| Specified addition | $6812.831256\,g^{22}/\Delta^{21}$ |

For the swap the three costs are $2,4,2$ in units of $\Delta$. The four orders give $4/16$. The small-coupling half splitting in the exact seven-state system approaches this result. The ratio of the two leading addition and swap terms is $27251.3250(g/\Delta)^{18}$. At $g/\Delta=0.1$ the ratio of leading terms is about $2.73\times10^{-14}$. This is a comparison of asymptotic terms for fixed channels, without a claim about truncation error there. It is not the connected-web $h/\tau$. The penalty, all phases, the handling of open intermediate configurations and the absence of extra records were choices. Other sectors, resonances and collective transitions can change the answer.

## 4. A coherent construction with no partner chosen in advance

The preceding calculation specified an endpoint. I wanted to remove that information. Assume five potential units of each orientation, four ports each, a finite common domain admitting a joint operation, and the earlier embedded ten-cell sphere sector. These are ten capacity inputs, not ten spatial positions. Time in the following construction parametrizes an internal unitary. The first readable event can be its complete boundary.

### Counting the allowed completions

A four-regular simple bipartite graph on five plus five vertices is the complete bipartite graph minus a perfect matching. Use five colours to identify the missing pairs. Each cell carries its own colour and four ports corresponding to the four other colours. The colours are a bookkeeping convention.

A vertex built from A-side tips and B-side midpoints has $3t=2m$. Embedded cells give $m\le5$. Thus it has two A tips and three B midpoints. Two A cells have exactly three common B neighbours. Consequently the tip of A of colour $i$ that omits neighbour $k$ meets the tip of A of colour $k$ that omits neighbour $i$. Across the bond $i\to j$ the three other port colours must match. Extend the port transport to five slots by adjoining a centre symbol. Send the source centre to the target's incident port, the source's incident port to the target centre, and all three other ports by the given even transport. This extended permutation is odd. A frame for each cell is therefore a bijection of centre and ports onto five colours, with opposite parities on the two sides. Every connected fully assembled assignment is a relabeling and frame change of the checked seed.

Fix one A frame to identity. This removes the common colour naming freedom. The other centres on its side admit $4!$ choices, the opposite centres $5!$, with twelve routings at the required parity on each of the nine remaining cells. Thus there are
$$
D=4!5!12^9=14,860,167,413,760
$$
fully labelled completions, all the same unmarked seed. Removing just the B labels and their even local frames recovers Claude's 497,664. The test implements the count by propagating relative five-slot frames along each partial component, rejecting inconsistent products and repeated same-side colours, then counting compatible disjoint colour allocations across components. This uses the current partial input, with no sampled future outcome.

As a control, the number of labelled complete distinct-neighbour assignments before checking the geometry is $5!24^{10}3^{20}$. The valid fraction under this uniform routing convention is $1/1,785,233,613,312$. This is a counting ratio. It is not a physical probability for the first universe. It illustrates how much information a rule that enforces valid closure has to respect.

### An exact reduction to 21 levels

For a partial set $S$ of $k$ bonds let $d(S)$ count the complete labelled seeds extending it. Keep only $d(S)>0$. Give each admitted addition the real matrix element
$$
g_{S,e}=g\sqrt{\frac{d(S+e)}{d(S)}} .
$$
Use the same number on the inverse and the common-frame transport of §2. This is an added law. It can be motivated by equal coherent treatment of complete labelled configurations, order-independent products of positive weights and a fixed squared sum $g^2(20-k)$ for all outgoing additions at depth $k$.

In fact those requirements fix the positive weights. Write $w(S)$ for the product of the squared weights divided by $g^2$ per step along any route to $S$. Order independence makes it single valued. At depth twenty $w$ is constant by the equal-endpoint premise. Summing the child values gives $(20-k)w(S)$. Backward induction gives $w(S)=d(S)/D$. Without the fixed outgoing normalization there remains at least an arbitrary strength per level, and without the phase convention path phases also remain open.

The first link has 1,200 marked descriptions, each with $d(e)/D=1/60$. One common vertex creates a coherent superposition of them, with no preferred spatial location. At depth one the second-link factors squared are $1/48$ for 288 choices and $13/768$ for 768 choices. The counts depend on geometry beyond a bare pair. A pair of completely isolated units cannot compute these weights. The printed factors are squared generator entries in units of $g^2$, not normalized probabilities. The sum at the first step is twenty.

Let $C$ add a bond with those dimensionless weights. Define
$$
|k\rangle=\frac{\sum_{|S|=k}\sqrt{d(S)}\,|S\rangle}
{\sqrt{D\binom{20}{k}}}.
$$
Every completion has twenty edges, so $\sum_e d(S+e)=(20-k)d(S)$. Every child at depth $k+1$ has $k+1$ parents. These two identities give
$$
C|k\rangle=\sqrt{(k+1)(20-k)}\,|k+1\rangle,
\qquad
C^\dagger|k+1\rangle=\sqrt{(k+1)(20-k)}\,|k\rangle .
$$
This is an invariant 21-dimensional subspace of $H=g(C+C^\dagger)$. It has the same matrix as the symmetric sector of twenty independent two-state flips. It follows that
$$
|\langle20|e^{-itH}|0\rangle|^2=\sin^{40}(gt).
$$
At $gt=\pi/2$ all amplitude is on the complete seed. At $gt=\pi/4$ the complete weight is $2^{-20}$ and almost all weight is in partial configurations. Thus this candidate works as a coherent internal formation process with a selected end to the pulse. It does not explain a waiting time, a stable stopping point, or a continuously closed geometry. Continuing the generator unbuilds the seed. An event boundary, stabilizing dynamics or a specified readout is needed.

I checked the count recursion for all children at every level along one complete order and four further generated paths, the inverse on the completed seed, and the 21-level propagator. The reduction is algebraic. I did not enumerate 14.86 trillion final vectors. All results assume a common coherent register lift on the admitted matchings, with no which-route record. Including other component sizes, geometric weights, matter or actual independent renewal events can invalidate the reduction.

## 5. The same formation rule can implement an exact swap

Apply the rule to four free ports with **two** allowed complete matchings, keeping the rest fixed. The completion counts on the seven states are $(2,1,1,1,1,1,1)$. The blank-to-first strengths are $g/\sqrt2$ and the second-link strengths are $g$. Write $U$ for the formation pulse at $gt=\pi/2$. In the common reference frame
$$
U|\emptyset\rangle=-|+\rangle,\qquad
|+\rangle=(|O\rangle+|N\rangle)/\sqrt2 .
$$
A single pulse from the old complete state gives only 9.17% probability to be on the new complete state, with 81.66% on partial configurations. More generally the amplitude is $(\cos^2(gt)-\cos(\sqrt2 gt))/2$. There is no exact autonomous swap at finite time under this zero-diagonal rule.

Now undo formation, allow a phase on the fully open alternative, and form again. The complete map is
$$
U\,[I+(e^{i\phi}-1)|\emptyset\rangle\langle\emptyset|]\,U^\dagger
=I+(e^{i\phi}-1)|+\rangle\langle+|.
$$
It leaves no leakage into partial matchings. On the two closed states the stay and exchange amplitudes are $(1+e^{i\phi})/2$ and $(e^{i\phi}-1)/2$. At $\phi=\pi$ the result is minus the partner exchange. The sign matters relative to other branches. The physical exchange includes the factor $D_ND_O^\dagger$. For $r$ equally weighted complete matchings the same construction instead gives a phase on their uniform superposition, with off-diagonal amplitude $(e^{i\phi}-1)/r$.

**Where can the sign come from?** Exchange the two free A-side modes only in the fully open branch. In the chosen reference both are occupied, so an active fermionic permutation gives $|11\rangle\mapsto-|11\rangle$. I verified exact vacuum exchange to within $10^{-14}$ on the lifted network. The controlled permutation differs from a uniform phase on arbitrary incoming register states. It also requires access to the two modes when unbound. A passive renaming or mere change in ordering of the ordinary even link gates produces no such relative sign. Q.11b at lines 20222–20229 gives a positive Euclidean half-turn normalization, which cannot supply this sign by itself. The gate, the inverse pulse, the choice of the two alternatives and the physical source of their common timing require an explanation beyond the matching rule.

If the two eigenchannels $|+\rangle$ and $|-\rangle$ leave normalized records with overlap $z$, at the sign flip the observed exchange probability becomes $(1+\operatorname{Re}z)/2$. A perfect distinguishing record reduces it to $1/2$. Keeping a physical record after the whole operation is compatible with this result if it does not distinguish the two interfering channels. No step needs to retrieve a past exported by a completed reset.

## 6. What remains to derive

1. **Eligibility.** The minimal ten-unit sector is an assumption about the input boundary. The colour construction does not select which ten units of an unlimited pool participate. If infinitely many orthogonal labelled choices all have the same nonzero amplitude, their squared norm diverges. A relational quotient, a finite sector, or a normalizable input measure would resolve different versions of that question. If the first realized record is already a closed seed, the boundary interpretation requires no physical clock preceding it.
2. **Closure.** The count rule is sufficient, with the displayed extra premises. The paper's faithful replacement condition concerns the capacity ensemble and its history kernel. It has not been shown to impose uniform amplitudes across all partial graph completions. A derivation would need a primitive transport, access to the closure data, and an action that reproduces the weights. A local test is whether two proposed bonds with identical available port data but different completion counts can be distinguished by an actual interaction.
3. **Dynamics.** A common generator can produce a swap through virtual openings. A clean deterministic swap can be synthesized by adding one relative sign and coherent reversal. These are existence results. Neither determines the physical $g$, the phase, a defect energy $\Delta$, nor the relative amplitude of recruitment and swapping in the earlier clock model. The first-connection trigger remains unspecified. There is no demonstrated creation of space from capacity with literally no joint law, no shared resource and no boundary condition.

### Files and checks

| Code | Results |
|---|---|
| [Primitive matching and the one-bond generator](first_operator.py) | [Spin, Q.11, seven states and 112-dimensional lift](first_operator_results.txt) |
| [Exact sums over shortest paths](first_paths.py) | [Integer and rational certificates](first_paths_results.txt) |
| [Five-colour counting and collective formation](first_completion.py) | [Completion counts and transfer](first_completion_results.txt) |
| [Closed exchange and controlled fermion test](first_reflection.py) | [Final phase and reversal checks](first_reflection_final.txt) |

Run from this review folder with Python and assertions enabled. Existing graph tables, helpers and the manuscript were used as read-only inputs. Previous work is preserved.
