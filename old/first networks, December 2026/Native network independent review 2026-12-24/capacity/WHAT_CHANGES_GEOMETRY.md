# What changes the geometry during a renewal?

24 December 2026 · [Full theory source](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex) · [Checks](vertex_geometry_checks.txt) · [Code](vertex_geometry.py) · [Bond preparation](WHERE_THE_BOND_COMES_FROM.md)

**The paper's selected vertex gives a precise separation.** Renewal replaces the unpinned capacity state and preserves the retained relations. The complete step can change those relations, including in vacuum. In the paper's finite real-time example the part that connects different geometries is a matrix element of the geometric Hamiltonian. Many-Pasts constrains which information survives that step. The ontology alone leaves the choice of geometric Hamiltonian open.

## 1. What is preserved?

A bond has an address, meaning the two ports joined and the transport between their frames. It also has a quantum state. Replacing a disturbed state on the same two ports can change their entanglement while preserving the address. Conversely, a different matching can give exactly the same marginal at every cell. Local renewal statistics alone cannot distinguish these operations.

In Q.4–5 (full source lines 19105–87) one substrate has separate geometric and capacity operators. The lock aligns their relational frames. It leaves the label free to change without forcing the geometric data to follow it label by label. The existence of this realization is selected. Q.13 (20310–28) explicitly identifies the choice of host as underdetermined by the capacity premises.

Let $S$ contain the retained geometry and persistent matter, $R$ the replaceable closure state and $H$ the exported history. Work in the common frame of Q.11a. The crucial identity is in **H.10, lines 8988–9008**. For any initial correlations,

$$
(\mathrm{id}_S\otimes\mathcal E_*)(\rho_{SR})
=\rho_S\otimes\rho_*,\qquad \rho_S=\operatorname{Tr}_R\rho_{SR}.
$$

Every joint observable of geometry and persistent matter has exactly the same statistics immediately after this operation. Correlations between $S$ and the old $R$ pass into history. Persistent matter and physical records are exceptions to the phrase “replaces the information space carries.” The scope is the unpinned, replaceable register.

H.10 then allows $U_S\rho_SU_S^\dagger$ for the retained dynamics. These are distinct operator roles. They can occur inside one physical step. No time delay between them follows. Q.11a (20066–88) removes the old bond frame, renews in a common reference state, evolves the graph and attaches the outgoing frame. Directly discarding the old matched state can leak the graph address. In my two-matching test the raw overlap is zero and the decoded overlap is one.

## 2. Can the discarded label secretly decide the move?

**There is a stronger exclusion if P.2 is imposed on the entire proposed step.** Fix an initial geometry and matter state. Suppose the complete old quantum input can be recovered from exported history alone for every input, including superpositions. Include any purifying registers in the description. Apply a reversible dilation of the recovery to history. For two orthogonal old labels the result must have the form

$$
|0\rangle\longmapsto |0\rangle_{\rm recovered}|a\rangle,\qquad
|1\rangle\longmapsto |1\rangle_{\rm recovered}|b\rangle.
$$

All other outputs, including geometry and recovery auxiliaries, are in the second factor. To recover $(|0\rangle+|1\rangle)/\sqrt2$ exactly, its off-diagonal entry must be $1/2$. Hence $\langle b|a\rangle=1$ and $a=b$. Repeat for every pair. Recovery acts on history only, so it cannot change the marginal of geometry. **No choice of the old replaceable input can affect the outgoing geometry with retained inputs fixed.**

This is stronger than preserving classical labels. I tried a gate that leaves label 0 on a flat graph and sends label 1 to $\cos\theta\,|\mathrm{flat}\rangle+\sin\theta\,|\mathrm{changed}\rangle$. Both old labels remain readable in history. The ability of history alone to distinguish old plus and minus superpositions falls to $|\cos\theta|$.

| Probability of changing geometry for label 1 | History trace distance for plus versus minus |
|---:|---:|
| 0 | 1 |
| 1/4 | 0.866025 |
| 1 | 0 |

If only the register **after** a preceding matter interaction has to be exported, the theorem applies to that later input. A real interaction before export could already have moved information into a retained source. Also, past labels can predict geometry through correlations with the initial retained state. Prediction alone is insufficient to establish a trigger.

**Can the fresh draw choose?** A genuinely random draw choosing different retained unitaries gives a mixture when the choice is ignored. To equal a single unitary on all retained inputs as in H.10, every positive-weight branch must give the same output ray for every pure input. Linearity then makes the unitaries equal up to phase. A new stochastic geometry coupling could evade this condition by changing the reduced dynamics or retaining an extra controller. It would need a specified interaction and record rule. Neither conditioning on the final record (§22) nor full-support renewal supplies that coupling.

## 3. Test against the complete decorated vertex

H.9 (7123–7207) and Q.9 (19486–19520) give

$$
\mathcal A_v=\mathcal G_v W_*\Pi_Q
 e^{-g_{\rm share,eff}n_d-\Lambda_dn_d(n_d-1)}
 \prod_{m<m'}\widetilde U_{mm'} .
$$

| Factor | What the displayed operation does |
|---|---|
| Controlled pair gates | Act on the 21 internal pairs of seven channel labels. These pairs are distinct from the spatial bonds of a four-port cell. |
| Mark projection and weight | Retain the empty and nine single-mark states and weight occupied responses. |
| $W_*$ | Prepare fresh capacity and export the old replaceable state while protecting a free mark's path. |
| $\mathcal G_v$ | Supply the host gluing between geometric boundaries. The host specifies which histories exist. |

I rebuilt the three-dimensional unitary for a directed pair and evaluated the specified return contraction for all $128\times10$ occupation and mark choices. The disjoint strands let the scalar contraction factor exactly. It gives $\alpha=0.9975589107953374$ and $\zeta_*=0.0051235844849474$. In the unmarked sector each controlled gate is the identity and the local mark weight is one. Nothing here enumerates a new spatial neighbor. A scalar multiplying a whole transfer block cannot turn a zero transition into a nonzero one. H.10 (8316–27) allows geometry-dependent finite weights, and H.14 permits different source durations, so global cancellation should only be used where the factor really is common.

A separate matrix-unit test checked the exact retained-state and history identities on 64 operators, with a coupled geometry–mark unitary and a purified mixed reset. The same two Q.11a frame maps support geometry-change probabilities 0, 1/4 and 1 when the retained operator is varied. These are counterexamples to uniqueness from the renewal identities. They are not three proposed gravitational theories. The code tests the specified finite factors and a supplied host. It makes no substitution of a scalar contraction for a full Lorentzian native vertex.

## 4. What actually drives change in the paper's worked model?

For orthogonal geometric alternatives $g,h$ with projectors $P_g,P_h$, a normalized initial state in $g$, and a finite, time-independent real-time Hamiltonian $H$ in the paper's units,

$$
p_{g\to h}(t)=\|P_h e^{-itH}P_g\psi\|^2
=t^2\|P_h H P_g\psi\|^2+O(t^3).
$$

This is the probability for a final geometry readout. A nonzero connecting block permits an immediate amplitude. If it vanishes, intermediate states can still connect the alternatives. All changes out of a sector are forbidden for every starting state and time exactly when $[H,P_g]=0$. A diagonal score changes relative phases and can affect transport once there is mixing. Alone it leaves a definite geometry in its sector. A stationary eigenstate can have time-independent statistics even when the Hamiltonian connects graph basis states.

I used the [saved H.15 matrices](../../Matter%20sector/chain_clock_2026-10-13/orbital_transfer_2026-10-16/joint_orbital_clock_matrices.npz) and [reference parameters](../../Matter%20sector/chain_clock_2026-10-13/orbital_transfer_2026-10-16/joint_orbital_clock_results.json). I checked the vacuum exponential against the printed slab transfer $A^\dagger A$ and reconstructed the 74-dimensional matter operator from the two Dirac matrices and transport. Here $g_0$ and $g_1$ have five and eight tetrahedra. This is a different geometry from the native pocket.

For the supplied $H_g$, $(H_g)_{10}=-0.3957874377$. At the paper's control time $t=0.17$, starting in $g_0$,

| Test | Probability of reading $g_1$ |
|---|---:|
| Vacuum | 0.00450894335 |
| Resting harmonic particle at unit lapse | 0.00450894335 |
| Reference localized basis packet, control mass 0.23 | 0.00450760835 |
| Keep matter dynamics and remove geometric hopping | 0 |

**A resting particle is unnecessary for this transition.** The harmonic lift obeys $H_{\rm rest}=H_g\otimes I+mI$ exactly in the transported basis. The mass adds a common phase for every duration. This conclusion is restricted to the unit-lapse harmonic sector. With geometry-dependent proper durations H.14 gives different phases or Euclidean weights. The pinned-failure experiment in §24.6 reports a local coordination response. Neither result makes a defect necessary for all changes.

An additional check identifies precisely where the matter state enters. The forward block is $(H_g)_{10}R$ with $R^\dagger R=I_{30}$. Every normalized initial orbital on the smaller boundary has the same leading coefficient $0.1566476959$ of $t^2$. In reverse, 14 directions on the larger boundary are orthogonal to the image of $R$. The direct amplitude vanishes there. The second-order amplitude has rank 14 on this subspace in the saved matrices, so the probability starts at $t^4$. This is a concrete example of an indirect change.

## 5. What does that permit for a ten-cell pocket?

Q.11a supplies single and paired reconnections on **existing active ports** with amplitudes from a chosen metric action. If $\widehat N$ counts active cells, each such switch commutes with it. So do products, sums and time evolution generated by those switches and count-preserving diagonal terms. This is an all-orders obstruction. No number of those operations alone takes 128 active cells to 138, or 138 to 148.

I checked the [two actual seam insertions](../pocket/FROM_FLAT_TO_TWO.md) using their port maps. In each, one original bond disappears and 21 appear. With a complete disconnected ten-cell sphere **already included** in the initial state, 19 of the 21 bonds are already there. The difference reduces to a two-bond reconnection on the same four ports, preserving the multiset of the two transport maps. That is a kinematic identity. The sphere has its own relations, so it would already be a piece of space on the proposed ontology. A local coupling between disconnected components and any permission to change component topology still require explanation.

For genuine growth the theory needs an allowed interpolation with new active factors or a coupling between different active-count sectors. Q.11b (20248–78) specifies a sum over allowed coarse histories, and H.15 gives one concrete example of unequal boundaries. Neither identifies a causal interpolation for this native cage seam. A candidate must also specify what happens to the new residuals and their purifiers. The [earlier history bound](../pocket/FROM_FLAT_TO_TWO.md) shows why matching the fixed-size frame alone is insufficient.

**Decision for the toy.** Keep ordinary renewal at fixed incidence. For a proposed geometric step, identify the retained variables it acts on, exhibit a legal connecting matrix element or intermediate path, and check the discarded records. A closure fluctuation, a loop advantage, or a tick by itself supplies no birth amplitude. For this pocket the first missing object is the local map that can change the number of active cells, or an explicit physical model for the extra component. The paper gives no native pocket rate.
