# What completes a geometric event?

24 December 2026. Independent fixed-capacity calculation for Jake.

[Paper and appendix guide](TWO_LINK_SOURCES.md) · [Prior cell and clock test](CELL_AND_CLOCKS.md) · [Claude's synthesis](../../Space%20from%20connected%20cells%20what%20we%20have%20arrived%20at.md) · [Face clock proposal](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/clocks%20on%20faces/FACE_CLOCK_RULE.txt)

## The useful result

A joining supplies a physical boundary to try. Follow the two bonds made when the pockets were joined. Look one connection outward from their four ends. Allow the legal swaps whose four participating cells all lie in this surrounding set. On the first 20-cell sphere this recovers a unique six-swap family through all 64 of its configurations. The moves can overlap on cells. Their complete port updates work in every order. The bend has exactly six pair interactions. The interacting pairs are precisely the ones sharing cells.

This is a candidate rule discovered on the first example. I tested the same selection on the next layer below. Neither the ontology nor the paper specifies this one-step neighbourhood. The symmetry, topology, joint operator and balance tests answer different questions.

## 1. What follows before selecting moves

* **Ontology.** A localized commitment persists on a cell through a pure change of partners. A physical record of the association can survive even if the empty web returns to its original isomorphism class. Matter motion would require a further transfer. See postulate 3, §§24.1–6, H.11 and P.2–3. The test mark below is a persistent cell reference, without a mass or backreaction term.
* **Architecture.** On a fixed supply of occupied four-port cells, compare two complete matchings on the same ports. Remove common bonds. Every remaining port has one old and one new bond. Following alternate colours gives disjoint even cycles. A nontrivial partner change needs at least four ports. The smallest bipartite one takes AB, CD to AD, CB. A pure frame change on an unchanged bond is a separate case. A cycle alone guarantees only occupancy. One still needs the turns, distinct neighbours, admissible labels, geometry, topology and a reverse channel. A larger cycle need not factor through admissible smaller ones. H.8's complete register replacement and H.9's full tensor do not fix this factorization. The three routings in I.2 concern the inside of the vertex.
* **Many pasts.** A history is composed by matching every outgoing open datum to an incoming one, including retained matter, port frames, clock and any exported register. For a selected boundary write the maps as $K_r$ with record states $h_r$. The outgoing state is $\sum_r K_r\psi\otimes h_r$. Reversibility on the populated input requires $\sum_{rs}\langle h_r|h_s\rangle K_r^\dagger K_s=I$, with the physical inner product and all output sectors included. A two-sided unitary needs a complete reverse domain too. H.8 and Q.11a give a way of exporting replaced data in a common frame. G.1–2 gives the interference rule. If two orderings just describe the same deformation, identify the redundancy before summing. If distinct routes remain coherent, add amplitudes. Orthogonal surviving records remove cross terms upon tracing. Enumerating two orders supplies neither a factor of two in amplitude nor a measurement.
* **Clocks.** An event is complete for composition when its exterior ports are accounted for, its outgoing state and record are admissible, and changing the order of *independent* slices gives the same physical boundary map up to the allowed spatial action. Equality must include relative phases and records. A proposed split failing this test needs causal order, extra boundary data, or joint dynamics. Failure alone does not select between them. N.15 supplies one proper clock and a target algebra for many local variations. It does not say every renewed face can be advanced independently. Q.11a supplies graph-frame transport for a supplied switch. It does not decide which switches fire.

This derives a test for completeness. A unique duration, elementary spacetime filling, amplitude, history capacity supply, or number of independent clock variations does not follow. No G matching or Euclidean preference was used.

## 2. Why simply adding neighbouring pairs fails

Use representative 1 of the saved 20-cell graph. Number its twelve swaps 0 through 11 in saved order. They exchange disjoint pairs of bonds, with definite turns. The cut pairs are printed in [the topology output](event_topology_v2.txt). Swaps 3 and 4 illustrate the problem. In order of states $0,f,g,fg$ the loop counts are 54, 52, 50, 48. The original common-arc test allows 0–1, 0–2 and 1–3. It blocks 2–3.

Write $L_{ij}=(|i\rangle-|j\rangle)(\langle i|-\langle j|)$. On just this square put

$$
F=L_{01}+aL_{03}+bL_{12},\qquad
G=L_{02}+L_{13}+cL_{03}+dL_{12}.
$$

Exact commutation gives $a=b,\ c=d=1$. Just the 0–3 shortcut fails. Adding both diagonals equally to both generators works on the square. This check uses two move clocks. The full face equations have other paths.

I generated every two-step route with disjoint cut ports and at least one shared cell from the 19 saved representatives. The two swaps always share two cells. There are 213 outgoing singles and 544 distinct joint endpoints from 760 ordered paths, summed over representatives. At the first web there are 48 joint endpoints, 36 with one legal ordering and 12 with two. Some second moves become available only after the first. Every candidate has a unique inverse and passes reverse multiplicity checks. These are candidate transitions. Some four-cut unions have an edge incident four times, so sequential legality cannot establish a single spacetime ball.

Give singles and the two kinds of pairs independent real strengths $s,u,v$. A clock at a persistent A-side port acts by a sum of weighted differences $\psi(W)-\psi(W')$. The original weights count common points with each cut face divided by six times the number of cuts. I tested those weights, their forward/reverse average, equal shares only at cut faces, and weights on participating cells. The intermediate port maps include frame changes. A relabeling acts trivially on a class indicator.

For the reversal-averaged face weights, four commutators from class 1 to class 6, in units $1/48^2$, give the following matrix on $(s^2,u^2,uv,v^2)$.

$$
\begin{pmatrix}
-3840&-7980&-9672&1344\\
-3392&-7786&-6390&252\\
-2176&-4584&-4208&280\\
-1776&-4778&-7166&1352
\end{pmatrix}.
$$

The face pairs are (17,0), (5,0), (6,0), (17,1), numbered $4a+r$. The determinant is $-174626067456$. Class 6 has 46 rings and cannot be reached in a single candidate transition. Diagonal potentials cannot affect this entry. A standard insertion followed by removal has net zero ring change. Including $su,sv$ and other targets gives rank six for each weighting. Under these assumptions commutation on scalar web classes forces all three strengths to vanish. This includes counting by path or by endpoint and dropping the singles. The test does not cover a new spatial generator acting beyond relabelings, arbitrary state-dependent couplings, omitted amplitudes, or a different set of clocks.

## 3. Removing intermediate cuts exposes a three-move obstruction

I enumerated all 4,096 subsets of the twelve original toggles. They keep four distinct neighbours and ten distinct points per cell. Of these 2,912 pass the closed sphere checks, including spherical links and elimination of all fundamental group generators. Among the rest 1,142 have first homology dimension one over the field of two elements, 40 have dimension two and two split into two components. These are tests on this sphere sector.

Every one of the 66 pairs has a valid endpoint. The strict arc rule blocks one ordering in twelve cases. The twelve conflicts form one cycle. Removing intermediate arc restrictions clears those twelve. Of 220 triples, 24 acquire nonzero first homology and two disconnect. After switch 0, switches 1 and 9 give 54 and 48 rings separately. Applying both would give mask 515 with nonzero first homology. A reversible gate that waits when blocked now gives different observable results in the two orders. Testing only pairs at the start misses this.

I also partitioned all twelve into connected blocks, where adjacency means sharing a cell, requiring every union of blocks to be legal. No partition into six adjacent pairs works. Of 2,718 successful partitions by endpoints, 825 admit internally legal monotone paths in both directions along every block edge. Only the full twelve as one block is fixed as a partition by all 24 unmarked automorphisms. This is a covering requirement. Releasing it leads to a better result.


## 4. A boundary that can actually be followed

Among all subsets of the original twelve there is exactly one largest family in which every subset works in every order under the strict test. Its six members in cyclic order are 4, 5, 10, 11, 7, 8. The family is invariant under all 24 symmetries at the starting web. All 720 orders work, and all cube edges work backwards. This is one family of *possible* changes. It does not prescribe performing all six.

The joined sphere starts with two bonds across the same six zero-bend points. In the chosen frame they join (0,0) to (19,3) and (9,3) to (10,0). Let $E$ be their four end cells and let $M$ contain every immediate neighbour of $E$ outside $E$. Keep all legal swaps whose participating cells lie in $M$. This gives exactly the six moves at every one of the 64 configurations, verified against the full single-swap table at each intermediate representative. Both joining bonds persist. The six-member family was found first, then this geometric description was inferred.

**What must remain distinguishable?** The 64 configurations fall into eight unmarked web classes. I transported each configuration by every frame isomorphism to its representative. In class 18, five different sets of enabled moves and ten directed assignments give the same bare geometry. Keeping one cell marked can still leave ambiguity. Keeping either one of the original joining bonds identifiable, with its ends unordered, distinguishes the allowed moves and forward/backward assignment in all 56 tested representative-mark combinations. Following both gives a simple explicit neighbourhood rule. The mark is a relation, with no external cell numbering. The result assumes this is the active joining. Deciding which joining is active on a general web is additional information.

**A physical distinction that the empty quotient loses.** Doing all six returns to an isomorphic empty sphere. The two current bonds over the six zero-bend points have moved to a different place. Every isomorphism sends cell 0 to one of 4, 5, 14, 15. Cell 0 itself kept every partner and turn. Its four face sums change from (0,3,3,3) to (6,6,6,6). A commitment there can distinguish the two outcomes without hopping. There is even a fixed shared-label assignment using four of the seven labels which remains injective at every cell and matched at both ends through all twelve original toggles. No endpoint isomorphism for the six preserves that entire assignment. This is an existence check in the shared-scalar model, separate from Q.11's quantum registers.

A join may be identifiable by a surviving physical correlation, by a coherently transported boundary degree of freedom or by specifying the incoming boundary for the whole event. If only an inaccessible past register knows the choice, a local update cannot consult it for free. A clock rule on the web alone then requires a consistent sum over embeddings or a larger current state. Recording each ordering is unnecessary here and would generally change interference.

## 5. A test on the next layer

I froze the rule from §4 and used the saved 154 representatives produced by adding ten cells to 20. In each starting graph I removed pairs of bonds temporarily in memory to find every split into 10 and 20. The count agrees with the stored reverse-joining count in each graph. There are 160 such marked cuts. For every cut I formed $M$ and used the stored legal swaps supported in it. I took the union across cuts, keeping each distinct port update once. This is a test of a fixed incoming boundary. I did not repeatedly rediscover cuts after every swap.

The five unmarked shapes reached directly by inserting into class 1 account for all 120 of its placements and turns. Each row counts a representative once.

| Direct child | Placements | Choices of single swap | Competing pairs | Compatible subsets including empty | Largest subset |
|---|---:|---:|---:|---:|---:|
| c994351758bc | 6 | 0 | 0 | 1 | 0 |
| e909b8a1a65c | 36 | 8 | 2 | 144 | 6 |
| 9ee2d3c3cbba | 36 | 12 | 2 | 2,304 | 10 |
| bf69a978d184 | 36 | 10 | 0 | 1,024 | 10 |
| e95fcadd88bf | 6 | 12 | 6 | 729 | 6 |

Every conflict shares exactly two ports, the two ends of one bond. No move has more than one rival in this sample. Across different cuts in the table 103 disjoint-port pairs work both ways and ten compete. One shape gives no move under this restriction, even though its full table has 36. This is a serious warning for a rule intended to keep every empty web mobile.

**All 6,048 compatible subsets across 154 starts passed the order test**, including one empty subset per start. These are framed choices, with overlaps between isomorphic outputs. For each nonempty subset I built the web directly and required every one-bit predecessor to have passed, each edge to satisfy the common-arc test at both ends, distinct neighbours, spherical link counts and unpinched cells. The toggles have disjoint port data, so their final labelled maps agree. This is an induction over all orders, with rollback along the same edges. At 30 cells I used the inherited local legality tests. I did not separately prove the fundamental group of every endpoint, construct four-dimensional fillings, test newly enabled moves, or transport a dynamical matter state through all of them.

### Exact bend in the sample

Let $x_i$ be 1 if switch $i$ has been applied. Exclude simultaneous rival claims. For the 20-cell six and for every compatible subset in the 30-cell test I obtain the exact ring count

$$
R(x)=R(0)-4\sum_i x_i+4\sum_{\{i,j\}\in P}x_ix_j,
$$

where $P$ consists of compatible swaps sharing **two cells**. I recalculated the edge cycles and took all mixed finite differences. At 30 cells there are 501 single coefficients of −4, 277 pair coefficients of +4 and no higher coefficients. All 475 pairs sharing zero cells and 38 pairs sharing one cell give zero. Every compatible pair sharing two cells gives +4. The rival pairs are outside this polynomial's domain. A switch changes the count by $-4+4k$ when $k$ of its interacting neighbours have already fired. This is a measured identity in these finite tables. It does not yet prove a universal law.

On the first six this is $48+\sum_{i\sim j}z_i z_j$, with $z_i=1-2x_i$ and the cycle order above. The count goes 54, 50, 50 for one switch followed by its neighbour, and 54, 50, 46 for a non-neighbour. A fixed independent price per swap misses exactly this term. The count alone has no time unit and fixes no kinetic strength.


## 6. Reversibility, clock order and balance

**The smallest independent decision supported by this test.** An uncontested swap is a two-state choice. A bond claimed by two alternatives in the same incoming boundary gives three states $0,a,b$. Separate wait-if-blocked transpositions $(0a)$ and $(0b)$ fail to commute. A single Hermitian block

$$
H_{\rm choice}=
\begin{pmatrix}
d_0&g_a^*&g_b^*\\
g_a&d_a&0\\
g_b&0&d_b
\end{pmatrix}
$$

with real diagonals resolves them together. Its exponential reverses by changing the sign of the time. For zero diagonals, $g^2=|g_a|^2+|g_b|^2>0$, an incoming 0 gives $\cos(gt)|0\rangle-i\sin(gt)(g_a|a\rangle+g_b|b\rangle)/g$. A shared bond has one outgoing choice in each branch. This product of two- and three-state spaces has the tested dimensions $2^{n-2c}3^c$ for $n$ swaps and $c$ rival pairs. It is a representation on a fixed boundary. It does not derive that all allowed transitions must have nonzero amplitude.

For one time a self-adjoint sum of the blocks plus the diagonal bend and a compatible matter operator is reversible. Independent clock motions with an interaction need a further consistency check. The nonzero mixed difference 4 rules out splitting the diagonal bend into a sum of functions of isolated switches. In a pair of generators with each flipping only its own switch and nonzero amplitudes at all four corners, the one-flip part of their commutator requires the other generator's diagonal to be unchanged by that flip. This simple independent-clock split fails.

**Even on the six, the earlier symmetrized face kinetics still fails.** Its commutator for faces 0 and 1 has entry $7/576$ from the starting mask to mask 272, in unit coupling. This is a framed result. The full unmarked class calculation in §2 supplies a separate test. Equality of the final gluing in two orders does not ensure equality of the amplitudes.

**An explicit commuting construction and its failure.** On the six binary choices, write $X_i$ for the toggle and $Z_i$ for multiplication by $z_i$. Expand each face bend $B_f=\sum_{p\in f}q_p$ as a multilinear function of $z$ in the fixed A-side port frame. Here $q_p=2-t_p/2$ for the number $t_p$ of tetrahedral tips there. The exact expansions contain a constant, single terms and only the same adjacent pairs. Replace every $z_i$ by

$$
T_i=Z_i+\lambda(X_i-I)
$$

with real $\lambda$. All $C_f=B_f(T)$ are Hermitian and commute. Their row sums are the original bends since each factor acts once on its own constant input. Thus the added kinetic terms annihilate the constant vector, as in a difference rule. The products necessarily introduce linked changes in this construction. The 40 faces and total ring operator passed exact pairwise commutation at $\lambda=1$. The proof works for any real $\lambda$. This construction uses a chosen boundary and a common input frame. It does not follow uniquely from the paper.

The obstruction is short. In all 64 configurations the following linear combination of face bends is the constant 48. Indices are zero-based A-side ports.

$$
12(B_0+B_{39})+4\sum_{f\in J}B_f-5\sum_{f\in K}B_f=48,
$$

* $J=\{5,9,13,16,18,19,21,22,23,24,28,32\}$
* $K=\{6,7,10,11,14,15,25,26,29,30,33,34\}$

Multilinear expansion is unique, so **the same combination of the lifted operators is $48I$**. This holds for any common linear substitution that sends 1 to the identity. There is no nonzero joint solution of $C_f\psi=0$ in that family. In particular, a sign or strength adjustment of the displayed substitution cannot fix it. The result does not apply to arbitrary independent kinetic terms, other sectors, a clock momentum, or a source. For a general difference rule with these row sums, self-adjointness alone implies a common zero vector must be orthogonal to the constant input. The stronger zero-vector conclusion needs the operator identity.

**Frame check.** The 64 configurations split exactly into orbits of the six-cycle rotations and reflections together with global bit complement. The row-sum construction at unit strength does not preserve all class-constant functions. As a control, $T_i=Z_i+\lambda Y_i$, with Pauli $Y$, preserves the original diagonal of the multilinear lift. The total ring operator then respects the cycle and complement symmetries. It descends to the eight classes, with a change of normalization from orbit size $n_j$ to the saved inverse automorphism weight $1/a_j$ via embedding entries $1/\sqrt{n_j a_j}$. I checked the weighted adjoint and intertwining numerically at unit strength. The row sums change and the identity obstruction persists for the lifted faces. The scalar descent gives no proof of local face covariance.

## 7. What this establishes

Follow a physical joining boundary through a complete coherent update. Resolve competing uses of the same ports within a single channel, check every independently claimed intermediate ordering, and include the measured coupling between compatible rewires. This is a working finite description of the geometry choices. The common-arc rule, graph class, fixed incoming cut, retained seam, frozen turns and operator choices are explicit inputs.

The order test is a necessary check for a model in which the remaining spatial action is a relabeling. The paper's full local deformation algebra could contain a nontrivial spatial generator. Commuting operators also do not establish that algebra or produce a physical vacuum by themselves. At present only the one-clock construction has a direct supplied interpretation. With $p_\chi+H$ the equation includes clock evolution. It differs from demanding a stationary zero of every $C_f$.

The next decisive calculation is to vary the lapse of a complete joining with its exterior held fixed, including the incoming clock and exported history. Determine which combinations of face changes can actually vary independently. If the action allows $\delta N=B\,\delta n$, test $B^\dagger C=0$ with the physical adjoint, including any source and clock terms. The identity above is a useful falsification test. Selecting a subspace merely to remove that identity would be circular. The zero-move child also tests any claim that every join necessarily propagates. This work establishes no growth probability, preferred direction, or stable vacuum.

## Reproduction

Use Python with assertions enabled, from this folder, for example `python -B event_seam.py`. Dependencies include NumPy, SciPy, SymPy and NetworkX, the existing review helpers, and the saved beginning and face clock tables. All manuscript and source-run files were left intact.

| Check | Script | Results |
|---|---|---|
| Route and inverse enumeration | [event_graph.py](event_graph.py) | [counts](event_graph_results.txt) |
| Transported commutators | [event_algebra.py](event_algebra.py) | [rank certificates](event_algebra_results.txt) |
| All endpoint and order tests | [event_cube.py](event_cube.py), [event_topology.py](event_topology.py) | [initial checks](event_cube_results.txt), [final classification](event_topology_v2.txt), [masks](event_masks_v2.json) |
| Covering partitions | [event_partition.py](event_partition.py) | [partitions](event_partition_results.txt) |
| Maximum family and expansions | [event_six.py](event_six.py) | [coefficients](event_six_results.txt) |
| Fixed labels, kernels and operator tests | [event_vertex.py](event_vertex.py) | [final checks](event_vertex_final.txt) |
| Reference cell and join | [event_mark.py](event_mark.py), [event_seam.py](event_seam.py) | [marks](event_mark_final.txt), [seam recovery](event_seam_rim.txt) |
| 30-cell candidates and order induction | [event_second.py](event_second.py), [event_second_cube.py](event_second_cube.py) | [pairs](event_second_results.txt), [all subsets](event_second_cube_results.txt) |
| Independent ring counts and mixed differences | [event_interactions.py](event_interactions.py) | [coefficients](event_interactions_final.txt) |

Use the v2 masks. An earlier diagnostic file encoded the two disconnected cases with an off-by-one negative component counter. Both were excluded in either version. The final count is two components per split. The earlier files are preserved.
