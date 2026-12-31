# Does a reversible record give a mixed triangle three channels?

31 December 2026. Independent check of the [fourth pass](../NOTE.md) using H.8, P.2, P.9, Q.11 and Q.11b. No simulation results, measured couplings or phase information enter.

**Conclusion.** The minimum pure-environment dilation of a completely renewed binary half-link has four environmental dimensions. Its three output qubits together carry at most one bit of entropy for the specified isometric reset of that one input. Their joint replica trace fails the three-channel test. The minimum endpoint dilation also omits the distinction between paths that P.9 requires the history to retain. Both proposed bridges fail under the existing rules. This result leaves a three-channel regulator available by choice.

## 1. Grant the strongest version of the proposal

Take the reduced half-link channel on arbitrary qubit inputs,

\[
 \mathcal E(X)=(I_2/2)\operatorname{Tr}X .
\]

For the four matrix units the outputs are \(\delta_{ij} I_2/2\). Its unnormalized Choi matrix is \(I_4/2\), of rank four. Each Kraus operator contributes a rank-one outer product of its vectorization. Four are necessary and the four operators \(|j\rangle\langle i|/\sqrt 2\) suffice. In a dilation with a pure fresh environment that is the minimum dimension traced out. This proves the numerical part without taking the rank theorem on trust.

The environment does two jobs. An explicit minimal isometry is
\[
 V|i\rangle=|\omega\rangle_{AR}|i\rangle_H,\qquad
 |\omega\rangle=(|10\rangle+|01\rangle)/\sqrt2 .
\]
H stores the entire old input. R purifies the new A. The complementary channel is \(I_R/2\otimes\rho_H\). The recoverable old qubit fits in H alone. In the coherent Q.11 implementation R can be the neighbour's half of the fresh pair, already on the other side of the original cut. A generic abstract dilation need not name a physical neighbour. Either way the rank calculation grants no extra geometric link. See H.8 lines 6991–7004 and Q.11 lines 19811–26 and 19848–62.

A useful check is to renew both ends together. On arbitrary two-qubit inputs, preparing the pure pair has Choi rank four. Independently replacing each half has rank sixteen and outputs the uncorrelated \(I_4/4\). It erases the coherent bond. Multiplying the two local environment sizes would miscount the actual joint operation.

## 2. The hinge test

Q.11 lines 19864–87 equate the full-turn operator to a half-bond state. At replica number p the trace for r independent channel factors is \(2^{r(1-p)}\). At p = 1 every normalized candidate gives one. At p = 2 the alternatives separate exactly.

Give the old A its maximally mixed state, entangled with a reference X. After renewal, AR and HX are separate Bell pairs. In bits,

| Accessible legs | Entropy | Purity |
|---|---:|---:|
| A alone | 1 | 1/2 |
| R alone | 1 | 1/2 |
| H alone | 1 | 1/2 |
| AR | 0 | 1 |
| RH | 2 | 1/4 |
| ARH | 1 | 1/2 |
| Three independent geometric half-bonds | 3 | 1/8 |

The numerical sum of the three single-leg entropies is three. The correlation between A and R accounts for the entire two-bit overcount. Equivalently, the environment RH is maximally mixed in this example, but multiplying its marginal by the marginal of A discards the very bond Q.11 prepares. No bipartition of ARHX has entropy above two bits.

**Basis-independent obstruction.** For any isometry on this input, including a different minimal dilation, \(V^\dagger V=I\) gives
\[
 \operatorname{Tr}[(V\rho V^\dagger)^p]=\operatorname{Tr}\rho^p .
\]
The joint ARH state has two nonzero eigenvalues of 1/2 each and six zeros. Changing the basis, compressing the environment or moving the purifier cannot convert this spectrum to eight eigenvalues of 1/8. At a positive angle the natural spectral power on the occupied subspace has the single-channel trace. It does not supply an invertible eight-dimensional half-turn state.

For a deficit of \(\pi/2\) the single-channel Q.11 factor is \(2^{1/4}=1.189207\). With three separate channels it is \(2^{3/4}=1.681793\). The difference depends on curvature, so no constant normalization can repair it. Leaving the history as a normalized spectator contributes a scalar one. Even an unnormalized identity factor on four spectator states produces a constant four, with the wrong angular dependence. Supplying two additional angular factors explicitly would change the geometry rule.

P.9 lines 18749–60, 18809–15 give an independent physical reason. Exported history belongs to the global present, yet the paper assigns it to a non-geometric factor outside the area's capacity budget. P.2 lines 17909–19 also warn that a graph-dependent export can retain a geometry address. The de Sitter budget in P.9 does not by itself exclude temporary geometric channels during an update. The calculation above tests the proposed specific identification of those channels with A, R and H. A larger interacting circuit with independently crossing bonds would require its own cut and angular operator. Q.11b lines 20119–38 count Euclidean facets. Its r = 3 construction uses actual geometric facets and their fusion.

## 3. Endpoint compression versus exact records

After n complete binary resets the reduced channel satisfies \(\mathcal E^n=\mathcal E\). For a sequence \(i_0,\dots,i_n\) the ordered Kraus product is
\[
 K_{i_0\ldots i_n}=2^{-n/2}|i_n\rangle\langle i_0|.
\]
All paths with the same endpoints give proportional matrices. Summing the corresponding completely positive contributions leaves Choi rank four. That is enough to reproduce the final system and its correlations with any initial reference, after the records are traced out.

P.9 lines 18704–20 and 18749–70 require distinguishable past outcomes to remain recoverable. In the paper's explicit construction each step allocates a pair slot for old and new labels. Successive slots share the intermediate label. For a binary analogue with full support the counts are

| Ticks | Minimum endpoint environment dimension | Allocated pair space | Consistent paths, any initial | Fixed initial | Both endpoints fixed |
|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 4 | 4 | 2 | 1 |
| 2 | 4 | 16 | 8 | 4 | 2 |
| 3 | 4 | 64 | 16 | 8 | 4 |
| 7 | 4 | 16,384 | 256 | 128 | 64 |

For two ticks, 0→0→0 and 0→1→0 give exactly the same endpoint Kraus operator. Their history basis records are orthogonal. Lossless compression of the record alphabet may remove duplicated labels, but must still distinguish these words. This is a count of potential readable records, separate from the rank of a coherent environment state before records are read. External storage can preserve the words while the local face uses only the reduced map. That is compatible with the paper and leaves the face count undecided.

Consequently \(1+2n\) counts a possible allocation including the present. It is neither a minimum for all consistent record words nor an area theorem. P.9 gives its explicit pair construction for the complete d = 1680 closure register. Applying it to a binary half-link here is a concession to the proposed argument.

## 4. What would settle a different mechanism?

A candidate for a physical three-channel mixed hinge should identify a geometric cut with three distinct entangled pairs in the active network, show the normalized double-turn trace 1/8 and the full angle law under sewing, and export earlier records independently of the geometry path. A cut chosen after assuming three primitive facets passes by construction. Derivation requires that the update force that cut. The present renewal rule also admits the one-channel example in the [previous audit](../Renewal%20and%20entropy%20audit/RESULT.md).

[Deterministic checks](check.py) · [Machine-readable results](results.json). Run **python -B check.py** with NumPy. The script checks all four input matrix units, the joint and independent bond channels, every nontrivial cut of the four-qubit state, angular traces and all binary words through the listed lengths. Line numbers refer to the full TeX source, SHA-256 4C008A8200853B56F3182DA427BB9FB96B68D2499F02DB80DD7CC1B6FD11E1AB.
