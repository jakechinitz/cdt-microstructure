# Does one layer force three channels?

31 December 2026. Independent audit of [Claude's proposal](../NOTE.md). The argument uses no measured gravity, phase results, likelihoods or desired cosmological behavior. The active simulations and papers are unchanged.

**Verdict.** The count and the two unrestricted star ranks hold. Five channels can be assembled in two algebraic stages, but a complete three-channel tetrahedron generally loses information needed for the five-channel patch. One five-channel slab and two three-channel slabs carry different Q.11b weights. The paper still needs a selection principle if three is to be unique.

## 1. The count describes an encoding

Let t be the number of mixed triangles on a boundary tetrahedron, V the number of primitive four-port nodes and c the number of independent cycles in a connected patch. The number of internal edges is \(V-1+c\). Thus

\[
 4+t(r-1)=B=4V-2E=2V+2-2c,\qquad
 V=1+t(r-1)/2+c .
\]

The 3–1 tetrahedron has t = 3 and enforces odd r when a spatial face has one channel. The 2–2 tetrahedron has t = 4. For a tree, \(g=(V-1)/t=(r-1)/2\) is the **average extra patch nodes per mixed face relative to a single node**. The agreement of the two averages is one algebraic identity. With cycles the average increases by c/t. The paper's own r = 3 six-cycle has t = 4, c = 1 and average 5/4. These are static boundary maps. They contain no order of birth. In particular Q.11b's coarse tetrahedron need not be a literal subdivision into primitive tetrahedra.

**Counterexample to reading g as growth.** Start with the five-tetrahedron boundary of a four-simplex. Take its product with an interval, triangulating each prism by the ordered staircase. Subdivide one upper boundary tetrahedron into four, coning each child to the lower apex of its unique incident four-simplex. The future slice has eight tetrahedra and the past has five. Every interior wall has two incidents and the only boundary walls are the named slices. The 13 simplices of type 41/14 and 10 of type 32/23 are admissible for r = 1, 3 and 5. Conversely a product slab has no change in spatial cell count at any of the three r. The same combinatorial expansion can therefore occur with g = 0, 1 or 2. This is a kinematic example, with no claim about its prevalence. It counts spatial tetrahedra, without equating them to physical records.

## 2. What can be assembled in stages?

### One mixed triangle

For maximal fusion of five spin-three legs into spin fifteen, the normalized positive magnetic-basis coefficient has square

\[
 \frac{\prod_{a=1}^5 {6\choose i_a}}{{30\choose \sum i_a}},\qquad 0\le i_a\le 6 .
\]
Fusing the first three and then the resulting spin nine with the other two gives the same coefficient. The intermediate factor \({18\choose i_1+i_2+i_3}\) cancels. I checked all 16,807 inputs with integer arithmetic. This is an exact factorization **with the two other legs still available**. The calculation works for other groupings too. Neither a physical time interval nor a middle spatial geometry enters.

### A complete tetrahedron

Q.11b uses the invariant space of four external spins. The dimension counts intermediate angular momenta allowed on both sides of a pairing. For 3–1 the spins are \((3,3r,3r,3r)\), giving dimension seven. For 2–2 they are \((3r,3r,3r,3r)\), giving \(6r+1\). The latter increases from 19 to 31. Any linear map passing solely through 19 states has rank at most 19.

I tested the stronger question of whether the old cells may be compressed to their r = 3 output while the extra cells are supplied independently. Let A be the r = 3 map, and let \(B_y\) be the r = 5 map with all new inputs fixed at y. A decomposition \(B(x,y)=D(Ax,y)\) requires \(\ker A\subseteq\ker B_y\). Equivalently the row stack of A and \(B_y\) must have the same rank as A. It suffices to disprove this on a subspace of inputs.

| Construction | Rank A | Rank of larger map with extra cells fixed | Certified lower bound on stacked rank |
|---|---:|---:|---:|
| 3–1, Claude star extended | 7 | 7 | 14 |
| 2–2, Claude star extended | 19 | 31 | 50 |
| 3–1, paper chain extended, H.12 pairs | 7 | 7 | 14 |
| 2–2, paper cycle extended, H.12 pairs | 19 | 31 | 47 |

The 3–1 obstruction holds even though the dimensions agree. The new patch can detect a difference the old interface discarded. Q.11b's left Gram normalization is invertible on the image for these surjective maps. It leaves the kernels unchanged. The witnesses rule out a general identity and show that rank alone is not enough to build a middle state. They do not exclude a specially chosen refinement, a larger memory, two independently supplied interfaces or a different dynamical theory.

### Reproducing the patches

* In the unrestricted 3–1 star, the center has external face 0. Each arm carries 123. In the 2–2 star the arm i carries all faces except i. Their ranks are exactly 7 and 19. A leaf with all three external spins on its own face vanishes. Its three aligned legs have maximal spin nine and the one internal spin three cannot close them to a singlet. Equivalently every bracket monomial vanishes on three identical spinors. Claude's apparent rank one is consistent with normalizing a numerical zero.
* In the 3–1 extension replace terminal i in arm i by a cell with exterior 123. In 2–2 replace terminal i+1 in arm i by a cell with exterior i, i+1, i+2 modulo four. Every mixed face now has five ports. These are explicit choices for a proposed identity which did not specify a unique r = 5 routing.
* H.12 (9985–10081) and Q.11b (20163–20211) also use the 13-state ground space of disjoint pairs. A five-cell star cannot be completely paired. Even a four-cell star has at most one disjoint adjacent pair. Algebraic pairing at a distance or across patches requires an extra rule. The paper's ordered four-node chain and six-cycle both give their advertised ranks with consecutive pairs. Port alignment matters.
* For the paired 3–1 extension retain the ordered chain from Q.11b and add a four-cell path connecting its two ends at b and j, respectively. From j toward b the new exterior pairs are 12, 13, 23, 13 with labels written as face numbers. For 2–2 retain the paper's six exterior pairs and insert four extra cells on the closing edge with exterior pairs 01, 23, 02, 13. Pair consecutive nodes in both extensions, retaining the original pairs. All external multiplicities are checked. There is no assumption of a tetrahedral ball with four boundary disks. These are the connected relational networks allowed in Q.11b.

## 3. The weight fails a separate test

Use \(W\) from Q.11b (20213–20256), including the exterior half turns. The geometric duration and the parameter multiplying four-volume supply independent checks. None requires a calibrated simulation.

### Volume rules out identity as a family

In units \(a^4/96\), J.12 (13791–13814) gives the Euclidean four-volumes

| r | α | 41 | 32 |
|---|---:|---:|---:|
| 3 | 7 | √53 | √77 |
| 5 | 19 | √149 | √221 |

These square roots are linearly independent over the rationals. The radicands use disjoint prime factors, so in the multiquadratic field one can change each square root's sign while fixing the others. No nonempty finite positive combination on the r = 5 side has exactly the same volume as one on the r = 3 side at fixed a. Thus even a different combinatorial subdivision cannot preserve the coefficient of the volume term for arbitrary cosmological coupling.

### Angular weight fails even after cancelling volume

Take two closed spatial three-spheres with **14 spatial tetrahedra each**, one with seven vertices (the boundary of the cyclic four-polytope on seven moment-curve vertices), one with eight (three successive stellar insertions into the boundary of the four-simplex). Form an identity product slab on each sphere. Each ordered tetrahedron contributes four four-simplices with lower vertices through position i and upper vertices from i, i = 0 through 3. Repeat the product for the two-step comparison, with its actual middle slice. External slices are fixed within each one-step versus two-step comparison.

The direct computation reconstructs every dihedral angle using the inverse edge Gram matrix, sums interior deficits and boundary exterior angles and verifies wall incidence. Values of log weight below use base two and omit only the common volume term within each row.

| Construction | N41 | N32 | Volume / a⁴ | Seven vertices per slice | Eight vertices per slice | Difference |
|---|---:|---:|---:|---:|---:|---:|
| One r = 5 | 28 | 28 | 7.89618 | 45.33782 | 55.33782 | 10 bits |
| Two r = 3 | 56 | 56 | 9.36546 | 54.19900 | 66.19900 | 12 bits |

**The discrepancy is exactly two bits, a factor of four in relative weight.** Each slab on the eight-vertex sphere has two extra mixed hinges relative to its seven-vertex counterpart, 100 versus 98. Spatial triangle counts and total wedge terms are equal at fixed r. Each extra mixed hinge contributes r bits by the full-turn rule. Hence \(2\times5=10\) versus \(2\times2\times3=12\). Neither a common normalization per step nor a cosmological coefficient can repair the two comparisons simultaneously. This tests individual W, before dividing by automorphisms. The same relative geometric effect survives closing products around a sufficiently long periodic time direction.

### The full transfer is not a formal square either

With fixed spatial boundaries carrying \(n_0,n_1\) tetrahedra, a single causal slab has \(N_{41}=n_0+n_1\). A two-slab history with middle slice m has \(N_{41}=n_0+2n_m+n_1\). Every admissible middle slice is nonempty. The Q.11b count-generating series for one r = 5 step and two r = 3 steps therefore have disjoint powers of \(z_{41}\) for those fixed endpoints. The positive symmetry factors and middle-slice sewing factor change coefficients only. There is no identity of transfers with markers retained. This does not exclude accidental agreement of selected entries after specializing the parameters or equivalence after a nontrivial coarse-graining and coupling transformation.

## 4. What remains of the premise

I recover the illustrative event-volume ranges 0.882–0.975 at three and 1.486–1.572 at five using Claude's chosen composition range. C.8 counts renewed records. H.13 explicitly allows one physical event to span multiple regulator cells. J.12 separates a volume clock from a geodesic or matter clock. The (4,1) Lorentzian heights from the quoted calibration are 6.863 and 11.124 native length units, so two smaller heights sum to 13.727. The Euclidean channel count does not itself establish a Lorentzian area rule.

The count \(1+2g\) is a useful construction. It is reversible algebra for any odd r. A single layer in the existing history sum is compatible with all these channel counts. Calling the layer indivisible therefore does not select three. Requiring the smallest strictly anisotropic allowed channel bundle does select three given one channel on a spatial face. That requirement remains an explicit extra physical premise. A possible future derivation would have to determine the channel content of an elementary mixed face independently of a chosen triangulation, or derive the channel-changing dynamics with a physical clock.

## Checks and files

Run **python -B check.py** in this folder with NumPy installed. [Results](results.json) · [Star and cycle code](ranks.py) · [Paired extensions](paired.py) · [Slab code](slabs.py) · [Growth and fusion checks](check.py).

Rank computations use integer arithmetic reduced modulo 1,000,003. For each primitive node the seven homogeneous basis functions are \(([01][23])^k([02][13])^{6-k}\) for \(k=0,\ldots,6\), where brackets are spinor determinants. Internal legs are interpolated as degree-six polynomials and paired with the inverse binomial singlet form. Maximal fusion is evaluation on coincident external spinors. The paired inputs use the input Gram inverse on evaluation covectors. Multiplication of the coherent polynomials represents aligned fusion, so its adjoint sends an evaluation vector to the product of the two corresponding vectors, in the H.12 sector. The test uses two seeds for the paired extensions. A nonzero minor after reduction proves a nonzero rational minor. The representation dimensions give the upper bounds for all full-rank claims. The auxiliary alternative port-order rank in the raw results is only a lower bound. The exact vanishing of the single-face leaf follows independently by the singlet argument.
