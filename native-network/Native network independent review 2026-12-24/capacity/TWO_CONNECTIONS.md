# Two connections, one evolving system

Independent derivation for Jake, 24 December 2026. [Claim map](TWO_LINK_SOURCES.md) · [Exact arithmetic](exact_pair.py) · [Finite operators](two_link.py) · [Web symmetries](route_symmetry.py) · [Checks](two_link_verified.txt)

**Read [the cell-based derivation and clock test](CELL_AND_CLOCKS.md) first.** This technical supplement examines elementary spin and orbital alternatives. Jake places matter on the cell and space in the relations between cells. The orbital example in section 3 tests a further truncation and its limitations. Its two bond positions need not be the positions of the physical mark.

## The physical distinction that decides the calculation

Take four ports on four cells. The same four ports can be paired as $0=(AB,CD)$ or $1=(AD,CB)$. All four cells keep their other three ports. This is a local question about an already legal switch. The four ports alone cannot certify that either complete cage gluing is legal.

**The cell carries the persistent commitment. The partner relations define space.** A pure rewiring preserves the marked cell. The mere existence of an ordinary pairing cannot identify a particle. Q.11 constructs a vacuum with a pairing on every port. F.5 even gives an example in which a capacity partner disappears while the geometric face survives. Every closed four-neighbour web has $2N$ connections. Assigning a fixed mass to each one would price size and miss every rearrangement at fixed size.

A distinction in H.11, lines 9263–9288, changes the dynamics. The nine coordinates of a temporary mismatch describe a response at an event. A retained particle can use those same coordinates at successive events. Its persistence does not require the number of temporary mismatches to be conserved. The retention of a physical charge is a separate condition. This rules out treating every newly mismatched connection as automatically creating matter.

The most conservative answer is a family of joint operators and a sharp test of them. The switch rate, the way a propagating commitment is encoded in the ports, and the independent gravitational clock variables have no unique determination from the stated premises. The paper explicitly gives a nonuniqueness result for the geometric host in Q.13.

## 1. Derive the operator on the primitive slots first

Work in a common aligned spin frame, with four distinguishable spin-$3/2$ slots. In units $\hbar=1$ the positive primitive mismatch from B.4 and Q.2 is

$$
K_{ij}=\tfrac94 I-\mathbf J_i\cdot\mathbf J_j
=6P_0+5P_1+3P_2,\qquad B_{ij}=P_3,\qquad D_{ij}=I-B_{ij}.
$$

The transmitted space has dimension 7 and the complementary response has dimension 9. Let $K_0=K_{AB}+K_{CD}$ and $K_1=K_{AD}+K_{CB}$. For either pairing $(e,f)$ define

$$
P^g_0=B_e B_f,\quad P^g_1=B_eD_f+D_eB_f,\quad P^g_2=D_eD_f.
$$

The lower index counts nonmaximal pairs. These mutually orthogonal projectors sum to $I_{256}$. Keeping the full fusion transformation $F_g$ gives an immediate answer to the simplest possible switch. If the four endpoint states stay fixed and only the pairing changes, the recoupling in the two fusion bases is

$$R_{\rm all}=F_1 F_0^\dagger,\quad R_{\rm all}^\dagger R_{\rm all}=I.$$

This follows by expressing the old state in endpoint coordinates and reading it in the new basis. It is a reversible comparison of two pairings. It does not say when they switch. The endpoint identification, transported relative frames and phase conventions must be specified. Rotations on a curved web can modify this comparison.

### What goes wrong if we insist on preserving the temporary count?

Requiring the same count on both sides gives the unchanged-slot overlap $T=\sum_k P^1_k P^0_k$. A second possibility is to exchange the two right endpoints or the two left endpoints. The slot swaps $W=S_{BD}$ and $Z=S_{AC}$ each carry every count sector exactly onto its partner. I.3 gives the corresponding elementary spin exchange as a polynomial in mismatch. A slot permutation need not be a legal geometric move or a local circuit on a whole web.

Let $D=(AB)(CD)$ interchange the ends of both old pairs. It fixes both pairings and exchanges $W$ with $Z$. In an unmarked aligned frame where this is a symmetry, a side-neutral hopping block must intertwine $D$. On each count sector the incoming and outgoing traces of this involution give the dimensions of its two eigenspaces, $(d\pm\mathrm{tr}\,D)/2$. Summing the two smaller compatible dimensions bounds the possible rank by $d-|\mathrm{tr}_0D-\mathrm{tr}_1D|/2$.

| Nonmaximal pairs | Input dimension | Old and new traces | Maximum rank | Rank of $T$ | Rank of $(W+Z)/2$ |
|---|---:|---:|---:|---:|---:|
| 0 | 49 | 49, 7 | 28 | 28 | 28 |
| 1 | 126 | −42, 0 | 105 | 105 | 63 |
| 2 | 81 | 9, 9 | 81 | 81 | 45 |

The trace in the incoming bright pair is 7. In its complement the exchange trace is $-1+3-5=-3$. In the outgoing basis the symmetry exchanges the two bonds. This gives the table. I checked all ranks over the rationals, by splitting the four slots into the 13 possible total magnetic weights. The code uses the maximal-spin binomial coefficients and the induced metric. An independent calculation builds the spin matrices and their spectral projectors.

**At least 42 independent input directions cannot be transmitted by a side-neutral switch that preserves the transient count.** The overlap reaches the bound. This does not imply loss of 42 states during time evolution. They can remain in the initial geometry. Nor is the count restriction imposed by H.11. Keeping all outputs lets the count change and preserves the entire spin information. If a maximally mixed double-bright input is simply re-paired, its squared weight still in the double-bright sector is exactly $3743/14000$, about 26.74%. This is a projection weight in a specified experiment. It is neither a particle-production rate nor a probability for the web to grow.

### Does the environment of a real switch choose a side?

I propagated every possible root cell and root port permutation across each saved 20-cell web, checked the automorphism orders against the data, and retained the automorphisms preserving **both** sets of decorated port maps in a proposed move. Of the twelve exits from the directly joined web, six admit the full four-element set of pair-preserving endpoint permutations, including $D$. The other six have no interchange of the two sides preserving the specified move. Over all nineteen representatives, 65 of 213 listed move instances admit a side exchange. This is an unweighted symmetry count.

All these side exchanges also use an odd permutation of the local port labels. With alternating cell handedness under inversion gluing, the two signs cancel. Under that convention a coherent spatial orientation alone does not remove these six symmetries. A model where A and B are separately observable species or odd frame changes are forbidden has a different symmetry group. No carrier-dependent frame phases were assumed. The web check establishes the combinatorial symmetry, not the representation of actual twisted spinors under it. The numerical rank theorem above is for the aligned four-slot representation.

## 2. A joint reversible operator

Write a state as $(\psi_0,\psi_1)$ in the two geometry branches. Each component carries the degrees of freedom retained on its branch. In orthonormal coordinates the general finite generator has the form

$$
H=\begin{pmatrix}
H_0 & -\kappa R^\dagger\\
-\kappa R & H_1
\end{pmatrix},\qquad H_g=H_g^\dagger,\quad \kappa\in\mathbb R .
$$

Hermiticity fixes the reverse amplitude. In weighted coordinates it is the adjoint in the physical norm. A conserved physical charge $C=\mathrm{diag}(C_0,C_1)$ requires $[H_g,C_g]=0$ and $C_1R=RC_0$. This follows directly from $[C,H]=0$. A marked response count can change even while $C$ stays fixed. The two conditions must be tested separately.

A switch block $R$ need not be unitary. The **whole evolution** $e^{-itH}$ must be unitary on this finite clock branch. For example, take equal diagonals $\kappa I$, $\kappa>0$, and $R=T$ or $(W+Z)/2$. A singular value $s$ of $R$ gives transition probability $\sin^2(\kappa s t)$ on that input mode. The unused amplitude stays on the old graph. Both examples preserve the count and symmetry while producing different dynamics. This disproves uniqueness under those conditions alone.

A less restrictive primitive probe, in the common endpoint basis, is

$$
H_{\rm probe}=\kappa(I-X_{\rm graph})\otimes I_{256}
+\lambda\,\mathrm{diag}(K_0,K_1).
$$

Here the first term uses the independent binary switch of Q.11a and the second uses precisely the mismatches selected by the geometry. The positive mismatch is supplied by the paper. **Using it as a real-time energy with coefficient $\lambda$ is my test assumption.** At $\lambda=0$ the graph flips completely at $\kappa t=\pi/2$. At $\lambda=\kappa$ the mean probabilities for initially uniform mixtures in the three sectors are 0.300, 0.497 and 0.415. This is mutual dependence between geometry and the state of the connections. It does not yet identify any of those sectors with an electron. The full 512-dimensional evolution passes unitarity to $1.4\times10^{-15}$.

### Where the persistent matter enters

H.9, H.11 and H.15 put the persistent position and internal state in the retained system. For the vacuum plus one retained mark one can use $\mathbb C|0\rangle\oplus(\mathcal H_{X,g}\otimes Q)$ with $\dim Q=9$ and $C_g$ the occupation projector. This is a representation of a pattern. It does not add a second supply of matter to the network. A microscopic theory must exhibit its encoding and transport.

In the paper's selected orbital completion the marked diagonal contains $N_g^{1/2}\sqrt{D_g^2+m^2 I}N_g^{1/2}$. Here $D_g$ is the metric cochain operator of H.15. At rest the proper-time phase is $e^{-im\tau}$ in the chosen units. Geometry and the matter term depend on the same connection pattern. The derivative of the same generator gives the clock response $iU^\dagger\partial_m U$. An independent mass reward per ordinary connection would double-count or change this prescription. H.15 has an actual joint two-boundary example with a specified geometry transfer and a harmonic-preserving map. Its boundaries and transfer are different from these four ports.

There is a sharp check for a purely apparent coupling. If $H_1=R H_0 R^\dagger$ for a unitary $R$ with otherwise equal graph diagonals, a controlled basis change removes the transport and the matter dynamics separates. A graph-dependent encoding alone then gives no matter-dependent change to switch probability. I verified this control. A real response requires a non-removable difference, such as a state-dependent transition, metric, duration or a nontrivial product of transports around a loop.

## 3. Why replacing a cell position by two scalar bond positions can lose information

There is a direct answer for a minimal, explicitly conditional orbital model. In the four-endpoint basis let

$$
J_0=\frac1{\sqrt2}[\ A+B,\ C+D\ ],\quad
J_1=\frac1{\sqrt2}[\ A+D,\ C+B\ ],\qquad
J_1^\dagger J_0=\frac12\begin{pmatrix}1&1\\1&1\end{pmatrix}.
$$

This last matrix passes the symmetric combination and annihilates the relative combination. In fact, if each connection has one scalar orbital, the permutation $(AB)(CD)$ acts as identity on the two old positions and as exchange on the two new ones. A side-neutral map must send both inputs to the same one-dimensional symmetric output space. A second symmetry exchanges the inputs and fixes the outputs. Together the symmetries fix the all-ones shape up to scale. Tensoring by a spectator mark does not restore the missing direction. A mark with its own transformation law requires a new intertwiner check.

An exact completion is to keep the difference of the two endpoint amplitudes on each connection as well as the sum. Both full frames are then orthonormal bases of the same four-dimensional space. A relative amplitude on the old bonds becomes a difference across the endpoints of the new bonds. The information was in the state of the connections all along. The completion uses endpoint resolution, and whether these orbital modes are available to the persistent mark is a physical question. Q.11 uses analogous virtual modes for the replaceable vacuum. H.11 precludes simply storing persistent matter in that refreshed factor.

For a concrete positive one-mark test put $P_g=J_gJ_g^\dagger$ and

$$
H_{\rm mark}=\kappa(I-X_{\rm graph})\otimes I_4+
\mathrm{diag}_g[mI+\Delta(I-P_g)] ,
$$

with the identity on the internal $Q$ space. The empty branch has just the geometry switch. The gap penalizes the endpoint difference. On the one-virtual-particle sector the sum of the two Q.11 bond parents actually reduces to $I+2(I-P_g)$ in its own units. This motivates the shape of the probe, without identifying a virtual excitation as a physical particle or fixing $\Delta/\kappa$.

The uniform old state sees switch probability $\sin^2(\kappa t)$. The relative old state is orthogonal to the new symmetric-bond space. Its probability is

$$
\frac{4\kappa^2}{4\kappa^2+\Delta^2}
\sin^2\left(t\sqrt{\kappa^2+\Delta^2/4}\right).
$$

At $\kappa t=\pi/2,\ \Delta=2\kappa$ those probabilities are 1 and 0.31656. A commitment initially on AB gives 0.65828. The comparison with the basis-change control shows how the internal state can influence geometry even when the total amount of commitment is fixed. This is a possible mechanism. Its value is diagnostic, with no measured constant used.

## 4. What history can record

G.1–2 and H.11 prescribe summing class operators first for unresolved histories. If branch records are $|e_i\rangle$, the interference term between paths $i,j$ is multiplied by $\langle e_j|e_i\rangle$. Orthogonal export makes the paths distinguishable. A common output preserves interference. A sum over histories alone does not supply their amplitudes.

**Three kinds of information have different jobs.**

* The old replaceable closure state goes reversibly to the complementary register, including its correlations with a reference. H.8 uses a fresh purified state. Continued supply or recycling remains open.
* The unmeasured geometry, position, relative phase and persistent internal state remain coherent. H.9's 21 internal response strands label channel incidences. They do not give a list of the cells visited.
* Genuine interactions can leave distinguishable records of a route. A branch-dependent reset schedule can also leak this information unintentionally. H.14 exhibits the problem even when the renewed marginals agree.

There are two separate quantitative tests.

**Graph address.** For the selected fermionic two-bond vacuum, the overlap of the two occupied orbital determinants is $\det(J_1^\dagger J_0)=0$. The minus sign from fermionic exchange matters. Exporting these raw states perfectly distinguishes the two graphs. Q.11a decodes the common frame before export, renews the common reference, then encodes the outgoing graph. The overlap is 1 in the test. A fixed graph-independent rotation of the discarded states could never change their overlap. The retained graph must control the transformation.

**Matter address.** P.3 gives a genuine distinguishing statistic. Let $a=P_*(b_f\ne m)$. The square-root defect state has overlap $\sqrt a$ with vacuum and source information $-\ln a$. For two independent sites, an addressed record of a mark on the left versus one on the right has overlap $a$. More generally the classical distributions bound the overlap attainable by their purifications when those addressed readouts are available. I independently enumerated all 840 injective assignments and the orientation multiplicity. For $m=0$, $a=0.8536886267$. Ten independent such exports would leave about 0.20559 of the initial off-diagonal amplitude. This is a counterexample to using those addressed exports as the ideal free H.11 vertex, not a prediction of electron decoherence.

A reversible alternative for this two-site control is to order the exported states relative to the retained mark. With a left mark export $(d,v)$. With a right mark use a controlled exchange to turn $(v,d)$ into $(d,v)$. The two records are then identical. Vacuum still exports $(v,v)$, so the defect-versus-vacuum overlap is $\sqrt a$. The retained branch controls the inverse. History alone can no longer recover the original absolute address. Recovery holds in the common frame or with the retained control, as in P.2 and Q.11a. If one also requires an independently readable absolute address in discarded history, exact free coherence is impossible.

This example reconciles source information with path coherence for the specified product records. It does not automatically remove all perimeter records from an interacting, correlated web. A local reversible circuit, compatible with the shared port encoding and the actual event schedule, would be required. Pure dephasing of alternative geometries by different counts of exported registers is an extra issue for growth.

## 5. Where balance belongs

There are several separate equations. Keeping them distinct makes the answer testable.

**Ports and cells.** Matching compares the two slots of one connection. Injectivity compares all four ports of the cell. A swap replacing a partner leaves the local single-copy rule in force. I.3 proves that one exposed face per cell, with the given singlet and total-spin algebra, acts as a scalar upon return to the encoded singlet. Two fixed active faces give a commuting compression. One cannot assume arbitrary encoded matter gates on the spectator cells. A complete tetrahedral or multi-contact implementation must show how the recoupling is effected.

**Current and charge.** For the orthonormal branch basis, in units $\hbar=1$,

$$
\dot p_1=2\,\mathrm{Im}\langle\psi_1|H_{10}|\psi_0\rangle=-\dot p_0 .
$$

This is the exact current between the two configurations. For resolved states the corresponding currents cancel pairwise, and a conserved charge obeys the intertwining condition above. Gauge Gauss laws act at their own incident sites with a supplied gauge action. They are different from the statistical admissibility cost $K^2$ and from a gravitational energy constraint.

**Gravitational balance.** Vary the complete action with respect to the independent normal-time variables it actually possesses. If $N_p=\sum_a B_{pa} n_a$ and $C_p=\partial S/\partial N_p$, the variational equations for the free $n_a$ are $B^\dagger C=0$ in real orthonormal coordinates. With nontrivial measures use the corresponding adjoint. This gives point equations precisely when all point variations are available. If the frame, measure or embedding also depends on the source, its derivatives contribute, as in H.15. A clock chosen after gauge fixing is not automatically a freely varied multiplier.

A small test reveals why one independent clock per connection is an additional premise. Assign real endpoint rates and give each bond the mean rate of its two ends. Then

$$
2\begin{pmatrix}n_{AB}\\n_{CD}\\n_{AD}\\n_{CB}\end{pmatrix}
=\begin{pmatrix}1&1&0&0\\0&0&1&1\\1&0&0&1\\0&1&1&0\end{pmatrix}
\begin{pmatrix}n_A\\n_B\\n_C\\n_D\end{pmatrix}.
$$

The rank is three. The two sums of bond rates agree. The alternating endpoint variation $(1,-1,1,-1)$ is invisible. A single common lapse is a further restriction. This is a demonstration of the dependence on the variation map. It does not derive that map for the native theory.

A defensible finite first calculation uses H.10's one auxiliary clock $C=p_\chi+H$ or N.15's supplied positive lapse with its flux norm. A conditional state then satisfies $i\partial_\chi\psi=H\psi$. The constraint acts on clock and system together. Setting $H\psi=0$ at every point is a separate, stronger proposal. N.12 and N.15 explicitly leave the many-clock algebra and physical inner product open. Quotienting graph labels removes duplicate names but does not prove the algebra of local normal deformations. O.1's fixed local volume form is also a separate premise and changes the allowed variations.

The [earlier point obstruction](FACE_CONNECTIONS.md) still excludes its precise combination of independently balanced point rows and uniform face terms. Projecting the residual onto a smaller allowed variation space could remove the obstruction. Choosing that space for this reason alone would beg the question.

## 6. Decision for the next model

Start from the phase-sensitive experiment above. Compare the two input states $(|AB\rangle\pm|CD\rangle)/\sqrt2$ with the same occupied-bond probabilities, the same charge and the same duration. A difference in switch probability diagnoses coupling to relative phase. A second test reverses the **entire** operation, including the graph frame and history controls. The calculation here covers both reversible joint motion and the contrasting addressed-record failure.

The next missing derivation is a map from the retained mark into the actual four-port code, with the other three ports of each affected cell and the true gluing frames present. It must carry the charge through the switch, give the correct free history overlap, preserve injectivity and expose the legitimate clock variations. A two-link matrix cannot establish that this map exists on the full network. A finite sector, a continuum deformation algebra and a physical growth prediction are different milestones.
