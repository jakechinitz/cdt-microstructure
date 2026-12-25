# Flat space, one pocket, two pockets

24 December 2026 · [Spatial proof](REVIEW.md) · [New calculations](transition_checks.txt) · [Full theory source](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex)

**A face can admit a pocket without supplying the capacity for it.** The old bond determines the two connections to the exterior. Ten newly active cells require a state of their own. The paper gives a normalized vacuum for that state and a way to export the old one. It leaves the physical supply of fresh registers and the amplitude for activating them open.

The most restrictive result concerns records. If a reversible tick changes at most one pocket, and a one-pocket output has only one retained state, arrivals from zero and two pockets must have orthogonal discarded states whenever both transitions occur. A count-only three-state unitary cannot do that job. Keeping more of the geometry is an immediate option. The two-pocket search already gives seven different loop spectra.

## 1. Which objects are physical?

The opening commitments, §§4.1 and 24.4, and C.8 make the substrate relational. A coordinate can be changed freely. A vertex of a cage complex is an equivalence class of corners and midpoints under the face maps. Identifying vertices changes an incidence relation. It can affect a vertex field, the cochain derivative in H.9a or a transport loop. It contributes no separate capacity register in Q.11.

My working rule permits coincident corners at the relational level if the port, manifold and topology tests pass. I flag such a cell for any metric or matter construction that requires an embedded cage. B.4.3 assumes four distinct neighbors and derives four distinct channel letters. Neither condition proves ten distinct spatial points per cage. H.9a's globally developed flat vacuum has girth six. The curved extension used here permits a different number of local wedges around an edge. All moves below pass even the embedded-cage test.

## 2. Exact spatial operation

Use a marked A-to-B face with transport $H$. Choose the ten-cell sphere of the [brief](../../Native%20network%20toy%202026-12-23/moves/BRIEF_FOR_GPT.md) and open a face of transport $K$. Treat each transport as a map of all six polygon vertices, including the exchange of corners and midpoints.

1. Keep the other 19 sphere bonds. Cut the host bond. Attach the old A end to the pocket B end by any allowed $X$.
2. The pocket A end joins the old B end by $Y=H X^{-1}K$. Check all six rim vertices. This makes the replacement a ball with the old rim parametrization.
3. To contract, recognize a full marked ten-cell copy with exactly those two external bonds. Restore $H=Y K^{-1}X$, check the host ports and distinct neighbors, and move all disappearing information to a recoverable factor. A geometric inverse alone does not reverse a tick of history.

[transition.py](transition.py) uses cells 0 through 127 for the periodic flat box and two ten-cell blocks. The port strings below are the four-label permutations before the corner-to-midpoint exchange.

| Move | Old connection | First new connection | Second new connection |
|---|---|---|---|
| First pocket | 0.0 → 64.0, 0123 | 0.0 → 133.1, 1320 | 128.0 → 64.0, 0123 |
| Second on the seam | 128.0 → 64.0, 0123 | 128.0 → 143.1, 1320 | 138.0 → 64.0, 0123 |

Here 128.0 means cell 128, port 0. The program recovers every initial face map after both contractions. The 60 orientation-class-preserving automorphisms of the unmarked sphere act transitively on its 20 bonds. The three symmetries that fix the cut bond carry the three allowed turns into each other with exterior fixed. Count a single unmarked attachment there. Matter labels, a retained frame or a physical marking can break this equivalence.

| Pockets on that seam | Cells | Shared bonds | Points | Loops | C.8 events per complete layer |
|---|---:|---:|---:|---:|---:|
| 0 | 128 | 256 | 128 | 256 | 64 |
| 1 | 138 | 276 | 142 | 280 | 69 |
| 2 | 148 | 296 | 156 | 304 | 74 |

**Two pockets do not specify a state.** I tried every second location with one representative turn. All 276 insertions reverse exactly. The columns count edges by their order.

| Second location | Choices | 4 | 6 | 8 | 10 | 14 |
|---|---:|---:|---:|---:|---:|---:|
| Remaining host | 231 | 48 | 244 | 0 | 12 | 0 |
| Remaining host | 18 | 48 | 245 | 0 | 10 | 1 |
| Remaining host | 6 | 48 | 246 | 0 | 8 | 2 |
| Inside first pocket | 7 | 42 | 250 | 6 | 6 | 0 |
| Inside first pocket | 6 | 43 | 250 | 5 | 5 | 1 |
| Inside first pocket | 6 | 44 | 250 | 4 | 4 | 2 |
| Either seam | 2 | 48 | 250 | 0 | 0 | 6 |

Different spectra prove inequivalence. Equal spectra need not prove equivalence. These are marked location counts, with no probability interpretation. A scalar loop count assigns all seven rows the same excess of eight loops.

## 3. Where the extra capacity can come from

C.8 assigns four shared labels to one owner event. Twenty extra bonds require **five more owner events per complete tick**. Each pocket contributes ten more cell factors to the Q.11 Hilbert space. A layer with $n_t$ pockets costs $64+5n_t$ events. For $T$ complete layers,
$$
N_{\rm layer}=64T+5\sum_t n_t.
$$
An independent transition region would need its own event assignment. The paper specifies none for this surgery.

At fixed total count, fixed duration and a completely flat baseline already using that budget, any positive pocket occupancy requires compensation. Changing other regions, the number of layers or the event sector can supply it. C.8 allows local fluctuations at fixed total count. O.1 adds a stronger continuum premise. Neither enforces a fixed spatial count on each slice. The six-layer paths 012100 and 011110 each use 404 layer events and end flat. Six flat layers use 384. The first pair is a useful equal-budget comparison even though the two birth counts differ.

Q.11 gives a concrete vacuum. Each active cell has four virtual binary modes and a residual 105-state factor, $1680=16\cdot105$. Each bond has one occupied symmetric orbital. In a fixed fermionic order,
$$
\rho_{g,*}=|\Omega_g\rangle\langle\Omega_g|\otimes\sigma^{\otimes C},
\qquad
\sigma=\bigoplus_{s} (P_s/3)I_3.
$$
The 35 sets $s$ each contain four of the seven letters. All $P_s$ are positive. These three counts answer different questions.

| Increment for a pocket | Dimension ratio | Log base 2 |
|---|---:|---:|
| Unrestricted capacity Hilbert space | $1680^{10}$ | 107.14 |
| Rank of the selected joint vacuum | $105^{10}$ | 67.14 |
| Five hypothetical independent 1680-state records | $1680^5$ | 53.57 |

They are neither additive entropies nor action costs. Even the residual rank exceeds that last register budget. One event responsible for two cells needs a purifying space of dimension at least $105^2=11025$ if it prepares both independent residuals from a pure input with no further partners. C.8 counts events. It never limits the environment of each event to 1680 dimensions. Five four-label registers alone would be inadequate.

### A finite realization with explicit resources

For a two-pocket cutoff one can reserve two inactive blocks of ten cell slots or use a direct sum of the three active sectors. An inactive block has no spatial edges. An auxiliary matching below is a preparation circuit in the register space. It is never an extra disconnected universe on a physical slice.

* Prepare a block with 19 internal bond orbitals and one temporary seam orbital $(a+b)/\sqrt2$ in the one-particle mode basis. Denote the old seam orbital by $(L+R)/\sqrt2$. Exchange the two right modes $R,b$ by the fermionic mode permutation. The occupied orbitals become $(L+b)/\sqrt2$ and $(a+R)/\sqrt2$. The gate includes the minus sign for double occupancy of the exchanged modes. Its inverse is itself. The untransported overlap is zero and the transported overlap is one. The script checks every mode pairing at both insertions. A full face frame still needs the map in §2.
* The extra block supplies 40 virtual modes and 20 occupied bond orbitals. Exchange conserves this padded number. The modes are encoded in the 1680 states. No physical matter charge or ten defects have been created. P.10's matter occupation conservation gives no source of new geometry. A gate confined to the new slots cannot change the old endpoints' reduced state. The seam operation must touch an old mode or use a physical interaction with it.
* Prepare ten residuals with purifying partners using the normalized vector $\sum_r\sqrt{\sigma_r}|r\rangle|r\rangle$. A blank block can be activated in this state. Arbitrary excitations of the larger space cannot be compressed back into the smaller one without an output for the discarded information. A fixed-cell alternative transfers an already available block from a donor region. That changes the donor geometry and requires a causal transport rule.

This realizes the capacity part of an allowed change given a supply. It proves no finite gate depth under H.8, gives no energy source for creating geometric degrees of freedom, and never reads old history back as fuel. P.4 and P.9 put history in the total present state and require non-reuse. P.9's bounded auxiliary energy construction addresses reset energy. It leaves the physical source of new logical capacity open. A dormant supply, a donor region and a larger event sector are distinct physical assumptions. A padded representation alone chooses none of them.

## 4. What gets recorded at a tick

For clarity take an unmarked vacuum input and a transition from geometry $i$ to $j$. Use one possible order, exporting the old replaceable input in the common frame of Q.11a before preparing the new active state. Let $D_i$ undress the old bond basis, $a$ index that input, and $r$ label residual eigenstates of the destination. A conditioned reset can be written
$$
W_{ji}D_i^{-1}|a\rangle =
  |\Omega_j\rangle
  \sum_r\sqrt{\lambda_{jr}}|r\rangle_{\rm active}
  |a\rangle_{\rm old}|r\rangle_{\rm purifier}.
$$
Here $\lambda_{jr}$ are eigenvalues of $\sigma^{\otimes C_j}$. The retained geometry, marked fiber and any spatial transport act separately. The formula specifies an isometry for **each fixed transition**. Combining transitions requires the orthogonality test in §5.

The old state, including entanglement with a reference, transfers to the old register. Tracing the old register and purifier gives exactly $\rho_{j,*}$. No fictitious predecessor is written for a newborn cell. On removal the old register includes the disappearing block. The fresh purifier holds correlations with the new state. These are different records. A face address, a pocket count or a list of surgery instructions is extra information unless the physical coupling writes it.

On the unrestricted capacity input the pure-environment dimension for this full replacement is at least $1680^{C_i}105^{C_j}$. To see this, entangle the input maximally with a reference. Exact replacement leaves the reference maximally mixed and independent of the destination. Their product rank is that dimension, which a purifier must match. The displayed map attains it. The bound changes on a restricted input code. It describes one-step resources, not the number of independent classical choices in a long history. [tick.py](tick.py) verifies all seven directed stay and adjacent maps on a reduced two-level example using every input matrix unit. The dimension argument applies without truncating the local state.

### Can a pocket leave a record without a flag?

**Yes, under a definite condition.** Compare two outputs of a common pure preparation with active capacity as the entire varying present subsystem on each branch. Assume inactive slots are pure, other retained factors are fixed and pure, and the entire purifying complement is permanently exported. A common old input in the same frame can be factored out. A purifying system hidden in some other live register would change this test.

By the [Schmidt decomposition and purification identities](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf), the complementary states have the same nonzero spectra as the respective active states. Test whether the complement lies in the support of the smaller branch. That branch always passes. For $C<D$ the larger branch passes with probability at most
$$
B(C,D)=\sum_{k=1}^{105^C}\lambda_k^\downarrow(\sigma^{\otimes D}).
$$
Indeed, the diagonal entries of a rank-$105^C$ projector in the larger eigenbasis lie between zero and one and sum to $105^C$. Filling the largest entries first gives the bound. The trace norm of the reduced cross term of the two normalized pure branches is at most $\sqrt B$. Projecting the larger branch onto the smaller support leaves a vector of norm at most $\sqrt B$, and the orthogonal remainder contributes zero after tracing the complement.

| Cells compared | Upper bound on falsely reading the larger branch as smaller | Bound on surviving normalized cross term |
|---|---:|---:|
| 128 and 138 | $2.47\,10^{-15}$ | $4.97\,10^{-8}$ |
| 138 and 148 | $3.64\,10^{-15}$ | $6.04\,10^{-8}$ |
| 128 and 148 | $1.82\,10^{-32}$ | $1.35\,10^{-16}$ |

[record_spectrum.py](record_spectrum.py) groups the eigenvalues by the integer sum of pair products in each set. It convolves exact integer multiplicities, checks the total rank and evaluates the probabilities at two precisions using the paper's $\eta_*$. These bounds describe distinguishability in principle. Local observers have no access to P.9's frozen history. A normalized projection or postselection can change a conditional visibility. No birth probability follows.

**The converse requires resources.** If the two spare blocks already carry the same purified residual state irrespective of activation, the full complement can be identical. Changing the active designation and rearranging pure bond modes alone then gives no extra record in that complement. In a continuing implementation one must account for spare partners, the prior state of every updated slot and the timing of exports. Renewing every spare at every tick would add resources outside the active C.8 count. The two-level control verifies both possibilities for a single preparation. Nothing in Q.11a equates schedules of different length.

Thus the old export is mandatory in the selected renewal scheme. The extra record of geometry depends on where the purifiers live, which event boundaries remain distinguishable and whether any spare state is retained. A record of total event count distinguishes 404 from 384. It cannot distinguish the two 404 paths. A record of the per-tick counts distinguishes them immediately. Neither count contains a complete spatial address.

## 5. An exact restriction on a one-tick move

Let $0,1,2$ be **one** selected state in each geometry sector. Suppose a tick has no direct $0\leftrightarrow2$ transition. With normalized discarded states $e_{ji}$ and amplitudes $a_{ji}$, write
$$
V|i\rangle=\sum_{|j-i|\le1} a_{ji}|j\rangle|e_{ji}\rangle.
$$
The isometry condition is $\sum_j a_{ji}^*a_{jk}\langle e_{ji}|e_{jk}\rangle=\delta_{ik}$ for every pair of inputs. The only common destination for 0 and 2 is 1. Therefore
$$
a_{10}^*a_{12}\langle e_{10}|e_{12}\rangle=0.
$$

If both directions into 1 operate in the same tick, the records must distinguish them perfectly in this scalar truncation. A fully coherent three-by-three unitary with both entries nonzero and no direct jump is impossible. The result follows from orthogonality of columns. It also applies to the common destination components of a larger retained space, where the distinction can reside in the geometry or another retained degree of freedom. A tick of a continuous Hamiltonian with adjacent couplings generally has a two-step amplitude within that interval. Alternating two-state gates, a retaining subspace and distinguishable records give other realizations. No one of these is selected by the three spatial diagrams.

For a consistency example, choose normalized columns of probabilities on the allowed edges and give each incoming sector an orthogonal flag. Multiplying each branch by the square root of its probability yields an isometry. The probabilities in tick.py are test values only. With a universal common reset, two sequential real rotations on 01 and 12 give probabilities $(\cos^2 u,\sin^2 u\cos^2 v,\sin^2 u\sin^2 v)$ starting at zero. Both constructions show the missing information in a proposed transition. Neither substitutes arbitrary rates into the single angular weight.

## 6. Two further constraints on a microscopic completion

### Seven letters and a shared bond

C.8 uses one shared label per face for counting. Q.11 specifies the one-cell label marginal and independent residual sets. Taking both endpoints to carry perfectly equal, simultaneously readable classical letters imposes a stronger joint constraint. In Q.11 the central unordered set includes zero while all four neighbors omit zero with probability $u(1-u)^4=0.01731819$, where $u=\Pr(0\in s)$. Then the central zero has no matching neighbor, even under sign reversal. This rules out that literal independent-set plus perfect-copy reading. Q.2 describes a coupled face, where a joint measurement is a possible alternative.

There is a stronger local bound if the sole shared resource for two otherwise independent endpoint readouts is the one binary bond of Q.11. Given the first letter $m$, the second party's possible signal is a qubit state $\tau_m$ with independent local ancillas absorbed into a measurement $E_m$. Then $\sum_m p_m\operatorname{Tr}(\tau_m E_m)\le 2\max_m p_m=0.292623$. This argument assumes local readout without communication or an additional shared resource. It does not limit a joint face operator.

For comparison, hard classical matching can be achieved with correlated sets. Renumber the five B cells by their missing A neighbor. Color edge $ij$ by $j-i$ modulo five. Each vertex sees all four nonzero colors. Given a **fresh** seam letter $m$ with its proper marginal $u_m/4$, choose $s\ni m$ with probability $P_s/u_m$, put $m$ on the cut color and permute the remaining three letters uniformly. Every cell gets each ordered assignment of $s$ with probability $P_s/24$. A fair orientation supplies the factor two. This gives the desired one-cell marginals and a matched patch. It correlates the residual sets and does not implement Q.11's selected tensor product. A marginal test cannot select between these implementations.

### Fixed four-volume still permits stretching in the trial cone

I verified the runaway in the earlier free-length cone family. Use the tetrahedron coordinates of the [previous review](REVIEW.md), height $h=0.2$ and projected apex $R u$ with $u=(0,1,1)$. The apex barycentric coordinates have slopes $(-0.965926,-0.258819,-0.896575,2.121320)$. The cap volume stays $0.76980036\,d^4$.

For an interior triangle containing base edge $ij$ and the apex, area divided by $R$ tends to $|(X_i-X_j)\times u|/2$. The two opposite barycentric gradients have vertical components growing as minus their slopes times $R/h$. Their internal angle tends to half a turn for equal signs, zero for opposite signs. The boundary contribution remains bounded. Summing the six types with the multiplicities in cap.py gives
$$
\lim_{R\to\infty}\frac{\log_2 W_{\rm end}}R=4.7676466.
$$
The coefficient stays positive in a neighborhood of this direction. A flat unbounded integration measure on this family diverges. A volume-only factor is constant along it. The family uses a freely stretched metric and has no established status as a native causal transition. C.8's event budget alone cannot cure this example.

## 7. An equal-budget test that isolates the second birth

Take a time-independent Euclidean transfer $T$ in normalized, orthogonal boundary states. Assume the selected one-pocket state is the same on return, and the components under test are scalars. Write $d_i=T_{ii}>0$ and multiply consecutive matrix elements along the two paths. For Hermitian $T$ with nonzero common transitions,
$$
R_1=\frac{W(012100)}{W(011110)}
=\frac{T_{12}T_{21}d_0}{d_1^3}.
$$
The first birth and last removal cancel. Both paths have 404 settled-layer events and 16 units of accumulated loop excess. If every symbol is repeated $k$ times, both counts scale by $k$. This allows longer dwell times. Counting the diagonal steps gives
$$
R_k=x_{12}^2\,q^k,\qquad x_{12}^2=\frac{|T_{12}|^2}{d_1d_2},\qquad q=\frac{d_0d_2}{d_1^2}.
$$
Consequently $R_2/R_1=q$ and $R_1^2/R_2=x_{12}^2$ when nonzero. A volume term linear in layer count and the additive bulk loop score cancel. Extra transition volumes, if present, belong in the off-diagonal entries and require their own event budget for a fixed-total comparison.

If $T$ is positive semidefinite, its 12 principal minor gives $x_{12}^2\le 1$. If the diagonal log weights are additive in pocket count, $q=1$ and **the extra birth and death cannot increase this path ratio**. With $T_{02}=0$ the normalized three-state determinant further requires $x_{01}^2+x_{12}^2\le1$. Identical adjacent normalized couplings would then give $R_k\le1/2$.

In the old uniform one-angle toy a second birth and death alone contribute $2^{2(3.072953)}=70.81$. That prescription cannot describe these entries of a positive semidefinite transfer with additive diagonal scores. Positive entries alone are insufficient. Q.11b guarantees two-step positivity under its hypotheses, and H.15 even gives an indefinite example before squaring. Blocking two steps changes the entries, can generate a direct 02 transfer, and can spoil additivity. Apply the inequalities to the operator actually constructed. This test also assumes a memoryless transfer on the retained boundary. Unobserved history dependence can invalidate that reduction.

[pair_test.py](pair_test.py) verifies the formula with exact rational matrices, including nonadditive controls and $k=1,2,3,10$. [Results](pair_checks.txt). This is a test of Euclidean matrix elements. Born probabilities require the record calculation.

## 8. What remains to derive

A native law must specify which fresh degrees of freedom can become active at a seam, the causal elementary evolution that does it, and what part of the fresh purification is permanently exported. Then one can contract the permitted interpolations with the angular transfer and the boundary normalization, as H.15 does for a different two-geometry host. G.1–2 and H.11 give the probability rule for the resulting decoherent records. Q.11b excludes counting sampling sequences as physical histories. No proposal frequency, extra price per cell, lifetime floor, or free cone integral follows here.

My preferred controlled comparison is 012100 versus 011110 with the same exterior and 404 settled-layer events, with transition events accounted for separately. It isolates whether the ordering of renewals makes an enduring record. The finite constructions above settle support, resources and inner-product constraints. They cannot select a native birth rate without additional dynamical input.

### Reproduction

Run `python -B transition.py`, `python -B record_spectrum.py` and `python -B tick.py` in this directory with assertions enabled. The latter two use NumPy. The [saved output](transition_checks.txt) is from all three. No manuscript, existing run or VM bundle was edited.
