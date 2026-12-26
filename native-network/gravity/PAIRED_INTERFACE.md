# A connected four-port interface for variable areas

[Main result](PATCH_RESULT.md) · [Eight-cell certificate](paired_square.py) · [Dimension checks](patch_bridge.py) · [Full manuscript, H.12 and Q.11b](<../../01 Current Papers/Full/Entropic Scalar EFT.tex>)

**Result.** Fix four positive bundle sizes $n_i$ of the same parity, with nonempty coarse invariant space. There is a connected, simple, bipartite patch of four-port spin-three cells, paired on disjoint adjacent edges in the H.12 ground sector, whose contraction followed by maximal external fusion spans
$$\mathcal H_n={\rm Inv}\bigotimes_{i=1}^4 V_{3n_i}.$$
One fixed supply of primitive cells suffices for any bounded set of even bundle counts. A change by two on a shared face can use a two-bond reconnection at the boundary. This is a representation and adjacency result. It supplies no rate for the reconnection.

## 1. An exact eight-cell building block

Use $K_{4,4}$ with vertices $u_i,v_j$ for $0\le i,j\le3$. Omit $u_0v_0$ and $u_1v_1$ to leave four external ports, one on each affected vertex. The other 14 bonds are internal. Pair $u_i$ with $v_{i+1\bmod 4}$. These are four disjoint internal edges. Number ports by opposite index. At the second member of a pair transpose labels $i$ and $i+1\bmod4$ so the common bond has the same paired index. Each node then has four ports with distinct partners after external gluing to other blocks.

For spin three write each external spinor as $(x_i,y_i)$, with $[ij]=x_i y_j-y_i x_j$. A basis of the primitive invariant space is
$$P_k=([01][23])^k([02][13])^{6-k},\qquad k=0,\ldots,6.$$
The seven ratios are independent since the ratio of the bracket products varies continuously. Coupling two spin threes gives intermediate spin zero through six, proving completeness. The inner product of degree-six monomials indexed by the power $a$ of $y$ is diagonal with weights $1/\binom6a$. The invariant bond uses $(-1)^a/\binom6a$ against exponent $6-a$.

Maximal fusion of two aligned cells is polynomial multiplication on each of the four spinors, up to a common nonzero convention factor. This follows directly by multiplying normalized monomials, whose coefficients give the binomial fusion factors in Q.11b. For real spinors $z$ let $c(z)$ represent evaluation in the primitive invariant space. For any primitive polynomials $f,g$,
$$\langle c_6(z),T(f\otimes g)\rangle=f(z)g(z).$$
Thus $c(z)\otimes c(z)=T^\dagger c_6(z)$ in aligned labels, where $c_6$ is the spin-six evaluation vector. H.12 places this in the exact ground space. This step is essential since general independent states on the two cells would not suffice.

Take $z=((1,0),(1,t),(0,1),(1,1))$. With primitive Gram matrix $G$, the coordinates of $c(z)$ are $G^{-1}((-t)^k(1-t)^{6-k})_k$. Use parameters $(2,3,4,t)$ on the four pairs and $t=2,\ldots,8$ for the seven rows. For the columns read the seven external coefficients with exponents $(0,6,a,6-a)$ in order $u_0,u_1,v_0,v_1$. Direct contraction gives

| Rational rank certificate modulo 10007 | Residue |
|---|---:|
| Primitive Gram determinant | 6087 |
| Seven by seven output minor | 9218 |

No denominator vanishes there. A nonzero reduction proves the rational determinant is nonzero. The four external ports therefore carry the entire seven-dimensional primitive invariant space. This also gives arbitrary equivariant two-wire crossing and straight routing tensors by bending legs with the invariant bond. No velocity or tunnelling amplitude follows from this rank.

## 2. From one block to arbitrary same-parity bundles

Let $j_i=3n_i$ and $J=\sum j_i$. Put
$$d_{ij}=\max(0,2j_i+2j_j-J),\qquad
L=2j_i-\sum_{k\ne i}d_{ik}.$$
The expression for $L$ is independent of $i$. Ordering the spins from largest to smallest gives $L=\min(2j_{\min},J-2j_{\max})$. The interval of spins common to the two coupled pairs contains $L+1$ values if $L\ge0$. These give the dimension. The same count follows for either pairing. For a nonempty space an explicit basis is
$$\left(\prod_{i<j}[ij]^{d_{ij}}\right)
([12][34])^a([13][24])^{L-a},\qquad 0\le a\le L.$$
Here bundles are numbered 1 through 4. Each variable has degree $2j_i$. Independence follows by removing the common factor and varying the bracket ratio. The dimension then proves spanning.

Same parity makes every $d_{ij}$ and $L$ a multiple of six. Each $[ij]^6$ uses one primitive singlet between bundles $i,j$. Split the remaining powers into $L/6$ groups of six factors each, using $a=\sum a_\ell$ with $0\le a_\ell\le6$. Each group is one primitive four-port tensor $P_{a_\ell}$ with one leg in each bundle. Combining two singlets also takes one four-port tensor. Maximal fusion at each bundle simply multiplies the polynomials, so these are exact realizations. The check in patch_bridge.py covers 3,195 nonempty sorted quadruples up to 26, in addition to this general argument.

## 3. One fixed graph for every basis vector

The routing must have a common graph for surjectivity on superpositions. Choose a width $B$ divisible by four, large enough for the sum of the four maximum even counts. Reserve one contiguous interval of even length per face. Add dummy slots as needed. Inactive slots are paired, including any dummy slots. Supply one singlet for each inactive pair and contract that pair at the output. Each resulting scalar is nonzero. This also handles a total active width congruent to two modulo four. With odd fixed face counts one may instead place the active slots consecutively and even padding at the end.

Use $B/4$ source blocks, each with four outputs. A source supplies one four-port factor or two singlets. The choice of factor is in its state. Follow them with a fixed series of adjacent two-wire comparators. Use alternating layers on slots $(1,2),(3,4),\ldots$ and $(2,3),(4,5),\ldots$, passing the unmatched ends through or pairing the two ends with an identity. A sufficient finite schedule is $B$ sweeps of adjacent comparisons in increasing index, with all other comparators set to identity. Bubble sorting by destination realizes any required permutation. For a fully layered layout, one can serialize those comparisons in alternating full layers. Every comparator is one eight-cell block and can supply either routing. This construction prioritizes existence over economy.

Every block has two free ports of each color. At a router use one of each as inputs and one of each as outputs. Alternate colors in slot order, reversing input versus previous output. At a source alternate its four outputs. Thus all interblock links connect opposite colors. Alternating full layers connect the source groups. Arrange a final shifted layer so paired unused slots belong to distinct blocks, taking $B\ge8$. Each free port lies on a different primitive vertex, so adjacent virtual boxes may share several wires without a repeated primitive neighbor. A terminal pair closed within one box could also use one of its missing edges if so ordered. The construction needs neither option to repeat a primitive bond.

An inactive pair of boundary slots closes locally between opposite colors. On the other tetrahedron the corresponding pair also closes locally. Reconnect the two bonds across the interface with opposite colors matched. Both sides gain two external channels and every cell keeps its degree. The reverse restores the two closures. A single extra port at one face alone is impossible at fixed other counts since $4V-2E$ is even. The permitted two-port change is a candidate operation on a **relational interface**. Shape matching around a complete 4D hinge requires the same sector at every incident wedge. One interface rewiring alone generally leaves that matched subspace.

## 4. Scope of the result

The map $R_n$ from the tensor product of the paired sectors onto $\mathcal H_n$ is surjective. Hence $I_n=R_n^\dagger(R_nR_n^\dagger)^{-1/2}$ is an isometry, exactly as in Q.11b. An arbitrary coarse transformation can be encoded as $I_{n'} U I_n^\dagger$ on the selected codes. If sector labels differ, retain them as orthogonal count registers. Changing dimension does not automatically define a unitary from one whole sector to the other. A unitary mixing of selected normalized packets in a direct sum is possible. The choice of generator remains extra data.

This construction is for connected spin networks in the sense explicitly allowed in Q.11b. It gives neither an embedded ball of regular tetrahedra nor a proof that every intermediate switch preserves the H.9a cage manifold. The labels on a port can be ordered as stated because we have selected a relational graph with paired alignments. More restrictive spatial face-map rules require a separate embedding. Also unproved are a small local Hamiltonian preparing the code, useful conditioning of large Gram matrices, additivity of fine volumes and a physical frequency for the two-bond move. The potentially large number of routing cells counts toward any primitive capacity budget.
