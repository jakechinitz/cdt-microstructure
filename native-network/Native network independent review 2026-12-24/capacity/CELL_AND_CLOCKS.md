# Matter stays on the cell. What can the connections do?

24 December 2026 · Independent calculation for Jake

[Full theory claim map](TWO_LINK_SOURCES.md) · [Spin, transport and history calculations](TWO_CONNECTIONS.md) · [Claude's synthesis](../../Space%20from%20connected%20cells%20what%20we%20have%20arrived%20at.md) · [Claude's face-clock rule](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/clocks%20on%20faces/FACE_CLOCK_RULE.txt)

**The clean starting object is a marked tetrahedral cell with four relational ports.** Rewiring two ports changes space. A pure rewiring leaves the commitment on the same cell. Transport of matter to another cell is a separate physical transition. These alternatives can belong to one quantum evolution.

I previously located the commitment on a bond. That made me ask which partner inherited it. Jake's clarification removes that premise. The earlier linear-algebra obstruction was calculated on empty webs, so that part still applies.

Three independent results follow.

1. Keeping a single cell intact does not force the old labels of the two cut faces to match. Freezing both ends of each cut does require equality in the shared-label version.
2. Imposing the proposed balance on every face eliminates **every amplitude on all 174 webs where the equations are imposed**, at both tested positive growth strengths. This is exact for the stored tables and coefficients.
3. The order of two neighbouring updates matters on a real 20-cell web, even with every single cell label held fixed. The difference survives the sum over routes. Treating a sideways shift as a relabeling cannot account for it under the tested clock transport. The full spatial generator remains unspecified.

## 1. What a cell keeps

Sections 3.2 and 24.1–6 describe localized committed capacity and a realization as persistent failure of closure. A vacuum cell already has a fluctuating, strictly positive statistical closure value. A single imperfect configuration is therefore insufficient. The physical distinction is a persistent restriction or response maintained through refresh. In §24.6 a pinned all-zero configuration is imposed, with six label collisions, and a matched control is protected in the same way. That pin is outside the strict injective sector of B.4.3. It is a useful source experiment on a host with collision penalties. It cannot serve unchanged as the native hard-code matter state.

For a strict model, keep a persistent marker on A. Let its support select the permitted local configurations or responses. A canonical example in C.5 and P.3 excludes a specific label from one port. H.11 permits a coherent nine-state internal carrier. Whether that exclusion realizes the full stable particle must still be shown. Keeping a commitment alive is weaker than freezing all four displayed values forever. A position eigenstate can move by a separate matter Hamiltonian, and a free particle may be in a superposition of cell positions.

### Which labels are actually shared?

In the §24 host, use one scalar label for a shared face. In Q.11, local labels are encoded alongside virtual fermionic bond modes. In the selected state two neighbouring cells with only one common bond have a shared Bell pair, with the rest of their two-cell reduced state a product across that cut. Their total mutual information is $2\ln2$. A perfectly duplicated seven-valued classical label would already require mutual information equal to the entropy of the label, close to $\ln7$ here. Local readout cannot increase mutual information. Even the weaker lower bound $-\ln(\max_m p_m)>1.91$ nats exceeds $2\ln2$. The two descriptions cannot be imposed literally on the same two-cell state without further correlations or a different identification of the observable. C.8's event counting and Q.11's coherent capacity state need an explicit dictionary.

I therefore test the shared-label rule on its own terms. The order example below even satisfies the strongest version of that rule.

## 2. A cell-based joint operator

Name the active ports A, B, C, D after their host cells. A permitted geometric switch changes $(AB,CD)$ into $(AD,CB)$. A state includes its web $g$, admissible port data $b$, the marked cell $x$, and internal state $q$. In an unlabelled description, relabel the entire marked configuration together. The cell name is a coordinate for the persistent relation. It is not an absolute spatial address.

Write $P_{g,x}$ for admission of the four distinct neighbours, legal port matching, cell constraints and the specified commitment. Let $L_e$ re-identify or update the active labels across one switch $e:g\to g'$. In the free pure-rewiring block use

$$
R_{e,x}=P_{g',x} L_e P_{g,x},\qquad
R_e=\bigoplus_x R_{e,x}\otimes U_{e,x}.
$$

$U_{e,x}$ transports the internal frame if needed. The marked cell index stays fixed. An operator mixing different $x$ represents physical matter motion. For the two geometry sectors take

$$
H=\begin{pmatrix}
H_0&-\kappa R_e^\dagger\\
-\kappa R_e&H_1
\end{pmatrix},\qquad
H_g=H_{\rm space,g}+H_{\rm matter}[g].
$$

In a weighted basis the reverse block uses the corresponding physical adjoint. On a finite one-clock model this gives unitary evolution. A pure swap commutes with the marked-cell projectors. A separate number-conserving hopping term can change the position while preserving total charge. S.1 gives a possible covariant hopping form. H.15 instead supplies a positive orbital completion on cochains with a mass derivative as the clock response. Neither gives a numerical hop on the toy cages without a placement, a metric and a time convention.

This is a joint operator because changing the partners changes which local data can be transmitted, and the committed cell changes which transitions survive. The same graph controls the matter Hamiltonian. In the selected proper-time completion a rest contribution is $m\,d\tau$ in natural units. The source follows from variation of that coupling. It should not be added again as an independent price for the particle. If all graph dependence can be removed by a change of basis, the apparent interaction has no effect on switch probabilities. The supplement tests that control.

A concrete choice at fixed shared labels is the partial permutation $L_e$ which keeps the two A-side records, sends their labels to their new partners and acts identically elsewhere. It becomes an involution on pairs of legal configurations when the inverse is included. The dimensionless generator on a paired pair of basis states $u,v$ is $(|u\rangle-|v\rangle)(\langle u|-\langle v|)$. Blocked configurations have no such edge. With strength $\kappa$, an isolated pair transfers with probability $\sin^2(\kappa t)$. This implements the independent-switch form of Q.11a for allowed pairs. It fixes neither the physical strength nor the full diagonal action. A mirror-complete model must include or transform the opposite side choice consistently.

### The equal-label test on an actual web

Suppose AB displays $x$ and CD displays $y$. If A and D each keep their old active value after they become partners, then $x=y$. If A alone must keep its commitment, D can change its active value to $x$ whenever its other three slots permit it. The analogous check must also be made on B and C.

[The explicit witness](cell_and_order.txt) uses the directly joined 20-cell web, swap $(1,2,7,2,1,2)$ in the saved notation. A, B, C, D are cells 1, 13, 7, 18 in zero-based numbering. Freeze A's full record, a stronger test than keeping a mark alone.

| Cell | Three unaffected labels | Before | After |
|---|---|---:|---:|
| A | −2, 2, 3 | 0 | 0 |
| B | −3, −2, 3 | 0 | 2 |
| C | −3, −2, 0 | 2 | 2 |
| D | −3, −1, 1 | 2 | 0 |

The new shared faces agree. All 20 tetrahedra retain four different labels. This counterexample allows the two unpinned neighbours to update. It does not apply to an elementary step defined to forbid every label change.

A second issue arises even for this small case. Given the spectators and A's fixed value, CD could initially have either 2 or 3. After the change CB could carry −1, 1 or 2. A forced bijection between the two whole fixed-spectator sectors is impossible. In the simple carry-through example only 2 works unchanged. The full Hamiltonian can reflect forbidden components, leave them on the original graph or access a larger sector. Exporting the difference as a readable path record has a coherence cost. Of 14,000 possible local spectator triples admitting A's fixed value at both partners, 8,080 give unequal dimensions. These are combinatorial counts without a web probability measure.

## 3. What goes into history?

H.8 and P.2 preserve the old replaceable state and its correlations in history. H.11 retains the marked cell, internal state and their relative phases in the system. Q.11a decodes the graph-dependent bond basis before renewal. If the supposedly discarded background reveals the old geometry, the path of the mark, or a different reset schedule, an unmeasured superposition loses interference. G.1 adds the amplitudes of indistinguishable alternatives before taking the squared norm.

The crucial test is whether one can record the **presence** of a commitment without recording **which cell** held it. Using P.3's label-zero exclusion and two independent site records, I obtain a one-step path overlap of 0.85368863 for an addressed export. After ten independent exports it is 0.20559. A reversible ordering controlled by the retained location makes the left-mark and right-mark exports identical while retaining a defect-versus-vacuum distinction. Its inverse requires that retained control. This is an explicit finite example. It does not prove that the entire correlated web implements that ordering locally. See [the quantitative test](TWO_CONNECTIONS.md#4-what-history-can-record).

## 4. Exact check of Claude's clocks

I reconstructed the rows in FACE_CLOCK_RULE from the saved web data, mapped the removal seams back to cage slots, and verified the weighted reverse multiplicities. I used the original rational coefficients, without the SVD row threshold. All face sums were recomputed from the point incidences. Multiplying by 9,000,000 gives integer rows. Eliminating free boundary columns before constrained parents directly tests whether a nonzero start is possible.

| Bend | Growth coefficient in the code | Rank | Pivots among 174 parents | Result |
|---|---:|---:|---:|---|
| 0.26893 | −0.2 | 3648 | 174 | All parent amplitudes zero |
| 0.26893 | −1 | 3648 | 174 | All parent amplitudes zero |
| 0.26893 | +0.2 | 3648 | 174 | All parent amplitudes zero |
| 0 | −0.2 | 3647 | 173 | Constant solution survives |

There are 10,020 original rows on 6,377 classes. The first three systems still have boundary-only solutions. A pivot for each parent after eliminating exterior columns forces the entire parent vector to vanish. This statement is exact for the supplied move tables and tested coefficients. The empty-start obstruction alone does not prove a broken deformation algebra. An inadmissible starting state, an incomplete constraint, or further degrees of freedom can also produce a zero.

## 5. Order of neighbouring updates

I tested the discrete geometry first, then the infinitesimal face rows. These are different tests.

**Discrete check.** For each pair of the twelve swaps leaving the directly joined web, I compared the two possible orders using the same active ports and turns. I checked the common-arc condition before and after, the manifold and embedding tests and the inverse turns.

| Shared cells | Both orders legal | One order legal |
|---|---:|---:|
| 0 | 42 | 0 |
| 2 | 12 | 12 |

For $f=(1,0,7,3,2,0)$ and $g=(1,2,7,2,1,2)$, the affected cells include 1 and 7. The two cut labels are equal for each swap, first 0 and then 1. **All four port values of every cell are unchanged**, so a commitment on cell 1 can stay there.

* Apply $f$ first and the rings go from 54 to 52. Now $g$ is legal and gives 48.
* Apply $g$ first and the rings go from 54 to 50. Now $f$ is illegal. Its cuts share four points and two edges. The common-arc test needs three points for two edges. If a blocked update waits, the web stays at 50.

The bare port permutations commute. The admissibility tests remove one intermediate route. The two outcomes have different ring counts, so a mere renaming of cells cannot relate them. In this witness the ring difference is present with the strict label test already satisfied. An additional example in [the output](adjacent_results.txt) has both individual changes blocked by injectivity although their combined endpoint labels are legal. This motivates testing correlated moves, without assuming they are permitted by the physical action.

**Infinitesimal check.** Claude's table gives rectangular constraint rows. To compose them, I transported a clock by the identity of its A-side port across a move. I repeated the test following the B-side end instead. Both choices are extra assumptions. I tested the row action on functions of the web, with the original scalar swap coefficient $\tau=0.514$.

At a web $W$ let $w_i(W,f)$ be the sum of the numbers of points shared by clock face $i$ with the two cut faces of $f$, counting multiplicity. The term of $C_i$ for this move is $(\tau/12)w_i(W,f)[\psi(W)-\psi(W_f)]$. This is exactly the swap part of the proposed face sum. For the two clocks on ports $(1,0)$ and $(1,2)$, the weights for the first and second edges of the legal route above are $(9,5)$ and $(5,8)$. Their determinant is $9\cdot8-5\cdot5=47$. That path contributes a nonzero commutator. Other paths could still cancel it.

I therefore propagated the full port frames through the saved representatives and summed **all 192 two-swap histories**. Take a test function equal to one on class 4, which has 48 rings, and zero elsewhere. From the joined web this class is unavailable in one jump. All diagonal terms drop out of this matrix element. A size increase followed by removal or its reverse preserves total bend under the specified joining rule, so it cannot get from 54 to 48 rings at this size. The 72 two-swap paths to class 4 give

$$
[C_i,C_j]\mathbf1_{4}(W)=170\,\tau^2/144
$$

up to the sign convention for the commutator. Transport by either side gives the same value for these clocks. The raw local weights are also asymmetric under reversal. For one edge the active weight is 9 going out and 11 coming back. The complete forward and reverse vectors are nonproportional, so a single diagonal weight per labelled web cannot make every one of those clock rows Hermitian at once. I repeated the path sum with the two directional weights averaged on every edge. The result is still nonzero, $865\,\tau^2/576$.

This is an obstruction to closing these face generators on **pure relabelings** for the declared clock transports. A relabeling annihilates the class indicator. The 72-path sum uses the original empty-web scalar rows. The fixed-label example tests a single pair separately. Filtering the full sum with a physical marked vertex could change it. A spatial deformation in a different representation could act on triangulations more generally. The full N.15 test needs that independently derived generator and its structure functions. A new state-dependent clock prescription or additional interaction terms must be checked as their own models. The calculation does not prove that all possible local clocks fail.

## 6. Where balance belongs

The current result supports three distinct locations for three different operations.

* At a **cell**, enforce the allowed four-port code and retain a commitment through a pure rewiring.
* Across **connections**, check compatible partner data, current and reverse amplitudes. A clock marking a renewal does not automatically give an independently variable lapse.
* On **independent variations of a complete spacetime history**, impose gravitational balance. If the clock variations satisfy $\delta N=B\,\delta n$, stationarity tests $B^\dagger C=0$ for $C=\delta S/\delta N$ with the appropriate measure. Identifying $B$ with face incidence was a proposal. C.8's count of renewal events does not determine $B$.

For one clock the paper supplies a consistent conditional construction $C=p_\chi+H$. This is a constraint on clock and system together. N.15 requires many local normal changes to close on a spatial change. The measured residual shows exactly what a proposed spatial generator or correction has to reproduce in this example. Adding a diagonal cell mass alone cannot change that two-jump matrix element. A matter-dependent change of the moves can.

**Recommended next test.** Use the displayed two switches as a small acceptance test. Derive the clock transport and the spatial action on marked configurations before choosing extra moves. Ask whether the spatial action has the measured matrix element on class 4. If spatial changes are only relabelings, the answer must be zero, and the present independent face update fails. Test a correlated two-switch term only if it follows from the full vertex. Keep the no-address renewal and exact inverse checks alongside it. No large growth simulation is justified by this finite calculation.

## Reproduction

The checks use the saved 10, 20 and 30 cell representatives and the additional boundary classes in Claude's layer3.pkl. They do not edit that data. From this directory run the scripts with Python's -B flag and assertions enabled.

| Check | Code | Output |
|---|---|---|
| Fixed cell and label alternatives | [fixed_cell.py](fixed_cell.py) | [Labels](cell_and_order.txt) |
| Neighbouring moves and legal intermediate webs | [adjacent_swaps.py](adjacent_swaps.py) | [Rings and port data](adjacent_results.txt) |
| Sum over routes to unlabelled targets | [face_order.py](face_order.py) | [All targets](face_order_results.txt) |
| Three-layer face constraints | [face_clock_check.py](face_clock_check.py) | [Exact ranks](face_clock_exact_results.txt) |
| Primitive operators and history controls | [Technical calculation](TWO_CONNECTIONS.md) | [Numerical and exact checks](two_link_verified.txt) |

The smaller order probe in [order_probe.py](order_probe.py) also checks the spin identity $[K_{AB},K_{AD}]=i\,\mathbf J_A\cdot(\mathbf J_B\times\mathbf J_D)$ in aligned frames. This is a local algebra check only. The web-order conclusions above use the actual port and face tables.
