# Can the native history weights be derived?

24 December 2026. Independent calculation on the four-port network. No sampling, parameter fitting or changes to the manuscript.

**One binary capacity channel per crossed spatial bond gives a one-bit transposition cost under ordinary replica wiring. The native swept edge still needs its own channel count.** The number three in the simplicial construction, the minimum circuit depth of one proposed swap, and the number of binary traces on a swept edge enter different equations.

## 1. What cancels exactly

Use the paper's Q.11 transfer for a binary half-bond, $\rho=I_2/2$. For a circuit of total angle $\Theta$ carrying $k$ identical independent channels its closed weight is

$$
W_k(\Theta)=2^{k(1-\Theta/(2\pi))}.
$$

At zero deficit every $k$ gives one. Thus the perfectly flat graph cannot determine $k$. In the native equal-wedge model let $\ell$ count steps of a spatial circuit and take $\Theta=\ell\pi/3$. Every step state belongs to one circuit. Holding the number of cells and slices fixed holds the total length counted with the same orientation convention fixed. Consequently

$$
\log_2(W_{\rm space}/W_{\rm flat})= k(F-F_{\rm flat}),
$$

where $F$ is the total number of unoriented spatial circuits. This explains why counting loops works *if* the wedge rule and the common multiplicity are supplied. Q.11 gives a semigroup for every positive integer tensor power $K^{\otimes k}$. Its per-channel sewing identity cannot choose between those powers.

For two binary channels, wiring the outputs back in the other order gives

$$
\operatorname{Tr}[(\rho\otimes\rho)\,\mathrm{SWAP}]
=\operatorname{Tr}\rho^2=1/2 .
$$

For a permutation of $m$ such factors the normalized trace is $2^{\#\text{cycles}-m}$, since all indices in a cycle must agree. This gives the one-bit loss at a boundary for an unturned swap. The assumptions are one independent binary state per bond and ordinary trace wiring of the two sides. Q.11a's coherent geometric evolution is an additional operator. The trace calculation alone does not specify its matrix element.

## 2. A local test that separates the two weights

Use the 128-cell diamond graph, twelve periodic layers, and flat layers outside a changed block. Set the two A sites to 0 and 1, with common B neighbour 1. Exchange their port-2 partners with identity frame transport. The changed layers are identical copies. All histories keep the same total number of cells and identical external geometry. Let $W_j$ denote the individual unnormalized history weight with $j=0,1,2$ consecutive changed layers in a fixed time box. There is no sum over locations or move sequences.

[hinge_counts.c](hinge_counts.c) invokes the original net3.c functions directly, outside the Monte Carlo loop. The 108 oriented local choices at A0 and their three frame choices give 324 proposals. All lose six spatial loops on the affected layer. Their time maps lose one loop on entry and one on exit. The extra unchanged interface inside a block carries the same temporal count as in the reference. For space and time coefficients $b_s,b_t$ in bits this gives

$$
W_1/W_0=2^{-6b_s-2b_t},\qquad
W_2/W_0=2^{-12b_s-2b_t}.
$$

Hence the tests of a separately derived microscopic amplitude are

$$
b_s=-\tfrac16\log_2(W_2/W_1),\qquad
b_t=\tfrac12\log_2(W_2W_0/W_1^2).
$$

| Proposed space bits | Extra-layer ratio $W_2/W_1$ |
|---:|---:|
| 1 | 1/64 |
| 2 | 1/4,096 |
| 3 | 1/262,144 |
| 4 | 1/16,777,216 |

At 3:1 the first insertion costs 20 bits, the next 18. The second ratio $W_2W_0/W_1^2$ should equal four. This is an exact test of the model's relative weights. Re-evaluating the weighted Monte Carlo acceptance would put both coefficients in by hand. A genuinely independent check needs the native microscopic transfer or corner-state dimension before assigning the loop coefficients. Extra graph energies per layer would enter the first ratio, so the two-coefficient reading is conditional on the stated ansatz.

## 3. Why the simplicial parity proof stops

In Q.11b a mixed tetrahedron has boundary bundles $(1,n,n,n)$. A four-port patch has an even number of free ends $B=4V-2E$. Thus $1+3n$ is even, $n$ is odd, and the first value above one is three. With the Euclidean triangle areas this gives $\alpha=7$. The paper explicitly limits this selection to that regulator branch.

I.5 identifies the native duals. A spatial loop surrounds an edge swept through time. A mixed loop surrounds a spatial face at a time boundary. H.9a supplies the diamond cage with four skew hexagonal faces. Extruding one such face gives a three-dimensional interface with two caps and six sides. If cap and lateral channel bundles have sizes 1 and $k$, respectively, its boundary count is $2+6k$. It is even for every $k$. A chain of $3k$ four-port nodes has precisely that many free ends. This is only a port count. It establishes neither the required geometry nor a full-rank intertwiner. The tetrahedral parity argument has lost its power to distinguish even and odd $k$ here.

## 4. Two independent consistency checks

**Clock and metric.** C.8 sets the face-label renewal event rate. H.8 gives a conditional circuit description for replacing that record. Q.11a distinguishes geometric transport. The latest swap search gives a three-layer minimum under its shared-face gate convention. Even granting three ticks, an orthogonal product with the I.5 embedding $d/L_*=1.0731$ and Q.11b calibration $A_{\rm ch}/L_*^2=2.7657$ gives swept area $d(3L_*)/A_{\rm ch}=1.1640$ in channel units. At the I.5 equal-transfer interval $a_t/d=4\sqrt2/3$ it gives 0.7851. Three channel areas would require 7.732 ticks in this embedding. Even dividing by H.9a's own projected or faceted face area at the equal-transfer interval gives only 0.8165 or 0.7698. These are conditional geometric ratios, with no rounding to an integer. The gauge clock and the gravity clock may differ.

**A lone turn.** The eight nontrivial single turns at the four ports of A0 each remove four spatial loops. Variant B also charges $2/3$ bit per boundary. A single binary leg with an ordinary linear holonomy $U^3=I$ has normalized factor $\operatorname{Tr}U/2$. Its real possibilities are 1 and $-1/2$, whereas the proposed factor is $2^{-2/3}=0.62996\ldots$. Permuting three entire independent binary legs instead gives $1/4$. Thus neither minimal trace construction yields the variant B turn. A cone sector with one third of a channel area reproduces the proposed exponential as a metric prescription. Realizing it from elementary bond states requires further structure. This argument does not exclude general geometric amplitudes or a model prohibiting lone turns.

## 5. Most direct remaining target

Specify the native state space on the swept edge and what a cut through it counts, without using a desired loop weight. The flat-spectrum three-channel version predicts rank eight there, with a rank-two cap. Equivalently compute the two matched ratios above directly under the proposed native transfer. This separates the unresolved microscopic choice from dynamics at a chosen weight. It leaves the original simplicial result, the old native trajectories and their undecided status intact.

## Reproduction

The manuscript references are to the current full paper, C.8, H.8, H.9a paragraph 2f, I.5, Q.11, Q.11a and Q.11b. In the source, lines 11350, 19863–19880, 20025–20087 and 20116–20138 give the principal equations. See the adjacent native toy folder for SWAP_SEARCH_RULE.txt and HISTORY_RULE.txt. Run [weight_test.py](weight_test.py) with Python 3 and compile [hinge_counts.c](hinge_counts.c) as C11 with assertions enabled, with the original sibling directory present. The included net3.c has SHA-256 f108a7512878c82ee4bdd61ec422c4850ab2fbb7e2137c007b37a6df00174bbc. [Recorded output](weight_results.txt). These checks are outside Lean.
