# Adding ten cells while the neighbors still have to balance

24 December 2026 · Independent derivation and finite tests

**The geometry fixes a transfer of bend. It leaves the amplitude of the transfer open.** A reversible operator can account for the transfer and make all the old-cell energy operators commute. Even then the cells can disagree about which state balances. In the smallest test that includes both a size change and the 18 opening swaps, I can prove there is no nonzero empty state for any positive swap strengths and any nonnegative allocation of those swaps among the cells. The restriction to these moves matters.

[Geometry checks](size_kernel_checks.txt) · [Joint operator and swaps](joint_size_checks.txt) · [Regional test](parent_size_checks.txt)

I used the [full paper](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex), especially N.11–15 and Q.11a, Claude's [local proposal](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/BALANCE_RULE_DRAFT.txt) and [latest fixed-size and joining tests](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/exact%20small%20webs/EXACT_RULE.txt). The latter supersede a reading of the earlier pocket ladder as a prediction for empty space. A fixed-size shape level can change the sign of the effective pocket energy. My calculations below test particular ways of coupling that level to size. The 54-cell crystal supplies a control. The two saved 632-cell irregular webs and a 2,008-cell stress case test locality and overlapping changes.

## 1. What changes at an existing cell

Use the draft's local energy equation and bend convention

$$
C_c\psi=(M_c+S_c-D_c-\beta B_c)\psi=0,\quad
\beta=0.26893,\qquad b_c=\sum_{e\ni c}\frac{1}{\ell_e}-2 .
$$

Here a ring $e$ is the cycle of cells around one cage edge, $\ell_e$ is its length, and $B_c$ multiplies by $b_c$. Each of the cell's 12 edges participates. Assume embedded cages, distinct neighbors, six distinct rings on the chosen face and the marked ten-cell splice [checked here](../pocket/transition.py). Marking identifies the same surviving cell in different webs. Its physical meaning must ultimately come from relational data or a consistent quotient.

Cutting the face opens one passage on each of six rings. The cut pocket supplies six paths through four cells apiece. The joined rings have length $\ell+4$. The other 24 pocket rings stay closed at length four. The exact loss of an original cell is

$$
d_{cf}=b_c(x)-b_c(x+f)=
\sum_{e\in\mathrm{rim}(f),\,c\in e}\frac{4}{\ell_e(\ell_e+4)} .
$$

On each ring the $\ell$ old cells lose $4/(\ell+4)$ together. The four newcomers receive precisely that amount on the same ring. The extra 24 whole rings contribute another $24-2(10)=4$ units of bend. Thus for $d_f=\sum_c d_{cf}$, the old part changes by $-d_f$, the new part carries $4+d_f$, and the whole changes by $+4$. There is no freedom in this split once the bend definition is chosen.

In the flat control the two original endpoints lose $2/5$ each. The other 18 affected cells share the remaining $8/5$. Of the ten new cells, two have bend $1/10$, six have $7/10$, and two have $1$. That is $-2.4$ and $+6.4$ respectively for the two populations. On an irregular web, recompute the denominator for each ring.

| Host | Faces checked | Affected old cells, min / median / max | Furthest distance from nearer endpoint | Total old loss range |
|---|---:|---:|---:|---:|
| Flat 54 | 108 | 20 / 20 / 20 | 2 | 2.4 |
| a5, 632 | 1,264 | 8 / 20 / 35 | 6 | 1.5873–3 |
| a8, 632 | 1,264 | 8 / 20 / 33 | 6 | 1.6508–3 |
| g1, 2,008 | 4,016 | 8 / 32 / 212 | 17 | 0.5293–3 |

These are incidence calculations over all faces. I separately rebuilt the extrema of support size and sample overlapping insertions, and undid them. Distance counts bonds in the original graph. A change in a ring observable across 17 bonds says nothing by itself about the time taken by a physical signal. A microscopic one-tick update would need a propagation rule or a bound on ring size.

## 2. Which part of a reversible size operator is forced

Use orthonormal web kets after accounting for the state measure. With $x$ and $y=x+f$ and $U$ a unit phase transporting $y$ to $x$, a positive edge difference has quadratic form

$$
\langle D_c\rangle=h_f w_{cf}|\psi_x-U\psi_y|^2,\qquad
h_f>0,\quad w_{cf}\ge0,\quad\sum_c w_{cf}=1 .
$$

The corresponding off-diagonal entries of $-D_c$ are $h_f w_{cf} U$ and its complex conjugate. This uses a single strength for the undirected edge. In an unnormalized basis of weight $\mu$, require $\mu_x C_{xy}=\mu_y C_{yx}^*$. Reversibility fixes the adjoint pairing. The positive difference, ordering, phase and strength are further choices. A block containing several histories can replace $U$ by a unitary between matching internal spaces, or use an isometry on a specified subspace and its adjoint there.

The local equation in the $x$ row says that the vector of residuals across cells,
$[(M_c+S_c-\beta B_c)\psi]_x$, has to be a sum of vectors $w_{\cdot f} J_f$ over available size edges, where $J_f=h_f(\psi_x-U\psi_y)$. At the opposite end the same contribution has coefficient $-U^*J_f$. **This gives a direct test before solving for the rates.** Project the residual onto the complement of those vectors. Any nonzero component requires another channel or a change of constraint. A sum over cells discards these tests.

An isolated two-state edge with unchanged matter and shape illustrates the restriction. For two old cells $c,d$, the off-diagonal commutator vanishes exactly when $w_{cf}d_{df}=w_{df}d_{cf}$. With all weight on old cells this gives $w_{cf}=d_{cf}/d_f$. On two dimensions a shared nonzero null vector of Hermitian matrices also forces commutation, since its orthogonal complement is one-dimensional. This reasoning applies to an isolated pair. Other intermediate states can alter it. Extending the same split to each new cell using zero bend when absent fails the sign test already on the flat example.

In pure vacuum the original bend vector on the affected old sites would also have to be proportional to the loss vector. Of 1,264 faces this happened at 39 on a5 and 18 on a8, and at none on g1. Every proportional example had zero initial bend there. Even then the local determinant is $-\beta h_f w_{cf}d_{cf}$ on a participating cell. A single isolated positive difference cannot supply a vacuum solution.

**Capacity and history.** A size edge connects sectors. It does not specify a source of fresh state space. If each new cell has dimension $q$, ten independently variable cells require a factor $q^{10}$ in the unconstrained register dimension. A small sector can map isometrically into a prepared subspace of a larger one. An inverse that erases arbitrary new records must carry their information elsewhere. Include the unused capacity, clocks and exported records in the comparison, as in [the earlier review](REVERSIBLE_GEOMETRY.md). The two orders interfere fully only if they end with the same internal state up to phase. An orthogonal order record kills the cross term when ignored. Many pasts gives an amplitude sum with these overlaps. It supplies no unique value of $h_f$ or fresh entanglement. A Hermitian constraint generates reversible parameter transformations. Physical time still requires the paper's clock construction.

## 3. Two overlapping insertions force a new test

Give each of two distinct original faces $f,g$ one available slot. Match new cell labels by face. The two orders reach the same marked final geometry in the rebuilt squares. On original cells write the first losses as vectors $a,b$. The second losses are $b+u$ and $a+u$, with

$$
u_c=-\sum_{e\in\mathrm{rim}(f)\cap\mathrm{rim}(g),\,c\in e}
\frac{32}{\ell_e(\ell_e+4)(\ell_e+8)} .
$$

The final bend is independent of order. The intermediate losses differ because a shared ring is already longer.

N.12 allows a commutator of local normal deformations to generate a spatial displacement. As a **strong finite test** take cell count to measure the closed slice's physical volume and require the displacement to preserve that count as an operator. The matrix element from zero to two pockets of $[C_c,C_d]$ must then vanish. With only single-pocket size hops, the two marked intermediate states, and the proportional split, this requires

$$
p\,a\wedge(b+u)+q\,b\wedge(a+u)=0,\qquad
(v\wedge w)_{cd}=v_c w_d-v_d w_c .
$$

The scalars contain both path strengths, normalizations and phases. All fixed-size shape and diagonal terms drop out because two steps have to add 20 cells. If $a,b,u$ have rank three, the coefficients of $a\wedge u$ and $b\wedge u$ force $p=q=0$. No phase or swap strength repairs this matrix element.

| Original host | Face pairs meeting at a cell | Rank three, exact fractions |
|---|---:|---:|
| Flat 54 | 324 | 324 |
| a5 | 3,792 | 3,792 |
| a8 | 3,792 | 3,792 |
| g1 | 12,048 | 12,048 |

For example, at a5 faces (108, port 1) and (271, port 0), rows 108, 271, 282 of $(a,b,u)$ are $(3/4,1/4,-1/6)$, $(1/4,3/4,-1/6)$, $(1/4,1/4,0)$. Their determinant is $1/24$. The scope is all incident pairs in these samples under the stated rule. Additional intermediate channels, a different allocation, operator-valued transport, closure only on physical states or a different volume observable require their own analysis. The result does not exclude a common kernel in a larger model.

## 4. An explicit joint operator repairs the old-cell commutator

Here is one construction with no rate fitted to data. Keep one binary slot per marked original face in the test. Let $n_f$ project onto occupancy, $X_f$ flip occupancy, and $L_f=I-X_f$. For each original ring define

$$
A_e=\ell_e I+4\sum_{f\supset e}n_f,\qquad
T_e=\ell_e I+\sum_{f\supset e}(4n_f-\gamma L_f),\qquad 0<\gamma<1/2.
$$

The sum uses the available faces along the original ring. $A_e$ measures its exact current length. There are at most $\ell_e$ slots and $0\le L_f\le2I$, so $0<T_e\le A_e$. Choose

$$
D_c=\beta\sum_{e\ni c}(T_e^{-1}-A_e^{-1}),\qquad
C_c=-D_c-\beta B_c=-\beta\left(\sum_{e\ni c}T_e^{-1}-2I\right).
$$

Inversion reverses positive matrix order, hence $D_c$ is positive. All $T_e$ are sums of the same single-slot operators on independent factors. Consequently all these old-cell $C_c$ commute exactly. Expanding $T_e^{-1}$ gives a leading single flip in $C_c$ of $+\beta\gamma d_{cf}/4$ on an empty background. The next order introduces direct simultaneous flips on shared rings. There are also diagonal corrections. This is a different kinetic ordering with no requirement that a constant amplitude be annihilated. Its total scale and long-distance dispersion remain to be derived.

I used $\gamma=1/4$ for the following four-state tests. The last column is the minimum of $\sqrt{\sum_c\|C_c\psi\|^2}$ over unit vectors on the affected old sites' four-state geometry space.

| Sample square | Largest commutator entry, first order | Full operator | Minimum residual |
|---|---:|---:|---:|
| Flat 54 | 0.00001148 | $2.2\,10^{-19}$ | 0.04100 |
| a5 | 0.00005297 | $1.8\,10^{-18}$ or less | 0.21365 |
| a8 | 0.00005297 | $8.7\,10^{-19}$ or less | 0.13578 |

The exponential of the sum followed by its adjoint returned the identity within $1.2\,10^{-15}$. The nonzero residuals rule out a common vacuum in each tested four-state example. Commutation alone solves the order problem only.

**The new-cell difficulty is precise.** Suppose an independent Hermitian constraint for a new cell vanishes on the absent sector. In absent/present blocks it is $\mathrm{diag}(0,Q)$. If an old constraint has crossing block $R$, strong commutation requires $RQ=0$. On all three squares, for each slot there is an old cell with invertible $R$. The smallest singular value in these witnesses is at least 0.00584. Thus $Q=0$ is the only such commuting extension. The same obstruction holds if the commutator must preserve count on this two-slot square, since switching the selected bit can also exchange which pocket is present only at equal total count, and the zero-to-one and one-to-two entries must vanish. **For the latter weaker test, one must check the individual entries** as explained below.

For clarity, in a two-slot square the crossing block has rows of counts 0 and 1, columns of counts 1 and 2. Only the lower left entry of $RQ$ could survive count preservation. The first row of $R$ therefore annihilates $Q$ and the second column of $Q$ must be zero by invertibility. Hermiticity leaves only $Q_{11}$, and $R_{11}\ne0$ for the single flip in the tested construction. The latter follows from the inverse of each ring block, whose off-diagonal single-flip entries are strictly negative after inverting a positive matrix with positive flip entries on the binary cube. To see the sign, conjugate by occupation parity, then expand the inverse as a nonnegative series in the flips between positive diagonal inverses. At least one ring in a crossing witness contains this slot.

This suggests testing a **transport rule for the equations themselves** across a change of capacity. For instance, a lapse (the amount of normal deformation) assigned before the move must say what values the ten new cells inherit, and which additional independent variations become available after the move. Treating all ten as new independent equations with a zero extension to the past is already too restrictive for this candidate. A paper-level solution must also reproduce the spatial momentum generators. Making the energy operators commute everywhere loses that structure.

## 5. A common-state test including real shape changes

Take the 54-cell marked crystal, one chosen insertion, and its 18 genuine first openings. Keep just the size link to the insertion and the opening links and their reverses. The other two surviving candidates rotate the seam and keep its ring histogram. They are excluded here. No two retained openings differ by as few as two bonds in the marked comparison. More distant shapes, further births and other placements can change the conclusion.

**Proof using the original seam.** At the flat state there is no shape move, bend or matter. Its equation on the single reversible size difference forces $\psi_{\rm flat}=U\psi_{\rm inserted}$. The entire size term then annihilates the state in both directions. On the 19 remaining geometries each of the two old endpoints has $b_c\le-4/15$. With any positive semidefinite local shape operator,
$$
\langle C_c\rangle\ \ge\ (4\beta/15)\|\psi_{64}\|^2 .
$$
A common zero forces every 64-cell amplitude to vanish, then the flat amplitude vanishes too. This bound permits arbitrary additional positive shape couplings within those 19 geometries. It relies on the single size difference being the only connection out of flat and on there being no further size exits.

**Independent check at a terminal opening.** Each of the twelve zero-total openings has individual bends from $-1/3$ to $7/10$. The other six have total $+2$ and range $-11/30$ to $+1$. At an opening $z$ with just one swap to the insertion $p$, the vector equation reads
$$
t\,w_{\cdot z}(\psi_z-U_z\psi_p)=\beta\,b_{\cdot z}\psi_z .
$$
The left vector is a single complex number times nonnegative shares. The right has both signs times one amplitude. This forces $\psi_z=0$, and then $\psi_p=0$ for any nonzero swap. Repeating such stars for multiple placements with the same terminal structure cannot cure the problem. Opening an additional independent route out of a leaf removes this particular proof.

**Exact counterexample to total balance as the acceptance test.** Gauge away phases on this tree, set $t=\beta/2=0.134465$, and give flat, inserted and the twelve zero-total openings amplitude 1 each. Give the six other openings amplitude $-1/3$ each. At a total-$+2$ opening, $t(-1/3-1)=2\beta(-1/3)$. At the center $6t(1+1/3)=4\beta$. Every total row vanishes, including the reversible size link at any positive strength. The two proofs above exclude every nonzero local solution. Numerically the normalized summed residual was $5.0\,10^{-16}$. For one allocation by absolute bend changes, the best possible local residual was 0.01771 with $h=39.6353/800$. The special $t$ is a constructed example, unrelated to an estimate of the ripple speed.

A failed finite vacuum is stronger than a suppressed pocket in this example. Even a bare flat ket fails the equation at the adjacent inserted state if the size matrix element is nonzero.

## 6. A solvable comparison with one equation per original region

To see what grouping the newcomers buys, assign the transferred share on each lengthened ring back to the original cells uniformly. With $k$ insertions on that ring, each original cell now counts
$$
\frac{1}{\ell+4k}+\frac{4k}{\ell(\ell+4k)}=\frac{1}{\ell}.
$$
Distribute the intrinsic $+4$ per pocket uniformly among its six original rings and then among each ring's original cells. This defines a possible inherited lapse and regional bend
$$
W_{cf}=\sum_{e\in\mathrm{rim}(f),\,c\in e}\frac{1}{6\ell_e},\qquad
N_f^{\rm lapse}=\sum_c W_{cf}N_c^{\rm lapse},\qquad
B_c^{\rm reg}=b_c^0+4\sum_f W_{cf}n_f .
$$
The columns sum to 1, the rows to 2 when every original face is available. Each of the 12 rings of a cell has $\ell$ original faces. This accounting exactly preserves total bend for the marked splices. It changes the local observable. A boundary cutting through a grouped region can distinguish the two prescriptions.

Now approximate each occupied slot by one identical shape energy $E$, including its intrinsic $-4\beta$. Ignore interactions between shape modes, even where insertions overlap. A regional constraint in empty space is
$$
C_c^{\rm reg}=-\beta b_c^0 I+\sum_f W_{cf}K_f,\qquad
K_f=E n_f-h(I-X_f).
$$
All these operators commute. They are reversible on the marked slot space. The exact criterion for a nonzero common state is the existence of signs $\sigma_f$ such that
$$
\sum_f W_{cf}\lambda_{\sigma_f}=\beta b_c^0\quad\text{for every }c,\qquad
\lambda_\pm=E/2-h\ \pm\sqrt{h^2+E^2/4}.
$$
This follows by simultaneous diagonalization in the product basis. Entangled superpositions can combine successful assignments only. If no assignment succeeds there is no kernel.

* At $E=2h$ on flat 54, assign the plus eigenvector to ports 0 and 1 on the A side and the minus eigenvector to 2 and 3. Every original cell gets weight 1 from each sign and the eigenvalues are $\pm\sqrt2 h$. This gives an exact coherent solution across $2^{108}$ configurations by factorization. Its mean number of occupied faces is 54. It is a dense state. Putting the same number of plus signs on the first 54 faces in file order still solves the total equation but misses a region by 0.09731 at the trial strength.
* On irregular a5, a8 and g1 at the same test values, 15, 25 and 1,128 original cells respectively have $|\beta b_c^0|>2\sqrt{2}h$. Even the largest available regional contribution is too small. This excludes the example solution there for every assignment.
* On flat 54 with $E>0$, the plus count required by the total is $k=-108\lambda_-/(\lambda_+-\lambda_-)$. Each cell must receive plus weight $k/54$. A single face contributes $1/6$ at either endpoint. Both signs are needed, so **$9\le k\le99$**. Moreover all weights are multiples of $1/36$, forcing $k$ to be a multiple of three. These are necessary conditions independent of searching the sign assignments.

I used $h=39.6353/800=0.049544125$ as a scale test, dividing the leading extensive coefficient by $2N$ original faces. This is a choice. A normalized collective first-excitation ket couples to the empty ket with magnitude $\sqrt{2N}h$ for equal real couplings. Dividing the ladder coefficient by the number of faces does not reproduce that ladder matrix element. Q.11a leaves the passage to this marked basis to be justified.

I rebuilt Claude's fixed-size 54-host shape matrix from the 4,481 archived classes, checked reverse multiplicities and used both the full outgoing diagonal and the diagonal restricted to listed neighbors. There are 3,868 boundary classes. The two calculations test sensitivity to this convention and give no bound on an omitted sector's lowest level.

| Swap strength $t$ | Shape energy $E$, diagonal kept / restricted | Required $k$, kept / restricted |
|---:|---:|---:|
| 0.0719 | 0.000263 / 0.000263 | 107.857 / 107.857 |
| 0.514 | 2.0754 / 2.0695 | 2.637 / 2.644 |
| 1.4 | 2.8136 / 2.7347 | 1.934 / 1.991 |

All six miss the regional interval, including the nearly integer 1.991. Here $t$ is a shape coefficient and $h$ a size coefficient. Equating the two, or equating a positive transfer weight directly to a generator coefficient, would need a derivation. These results address the indicated single-mode approximation only.

## 7. What I would test next

The next useful object is a local transition carrying both the change of web and a map of the balances across the seam. For each candidate, keep the old and new registers and spatial displacement variables available. Record where the six ring transfers go, how the local clocks are compared, and which shape exits exist. The geometry determines the transfers. It does not determine the clock map, the sign and normalization of every microscopic channel, or the three spatial generators.

For a finite test, include two overlapping placements, the reverse moves, the next shape neighbors of the mixed-sign openings and the size exits from those neighbors. Keep explicit boundary rows for omitted exits. Check the projected residual from section 2 at every web first. Check the count-changing part of the commutator separately from its count-preserving part. Compare the latter to a specified spatial generator. Finally minimize $\sum_c\|C_c\psi\|^2$ on unit vectors and inspect its behavior when the boundary is moved out. A solution should survive adding the independent new-cell equations, have controlled clock and record transport, and recover the uniform kinetic coefficient with the same measure. The tests above are finite algebraic constraints on a proposal. They do not yet select a physical vacuum, suppress all pockets, or derive a light speed.

### Reproduction

From this directory, run Python with bytecode disabled. The scripts import the local geometry code, use NumPy and SciPy, and read archives in memory.

- [size_kernel.py](size_kernel.py) checks all original faces, ranks for incident pairs and sample inverse moves.
- [joint_size.py](joint_size.py) checks the joint ring operator, the opening graph and the summed-zero counterexample.
- [parent_size.py](parent_size.py) checks the regional solution, irregular bounds and archived shape energies.

All results are new files in the independent review. Existing research runs and papers were left intact.
