# Which moves can the native cages make?

Independent review for Jake, 24 December 2026. [Computed checks](checks.txt) · [Original brief](../../Native%20network%20toy%202026-12-23/moves/BRIEF_FOR_GPT.md)

**The pocket is a genuine local change of a three-torus. The proposed probability of making one does not follow from the commitments.** In the effective equal-wedge Euclidean model, keeping a pocket in place earns 1.552 bits per tick before volume terms. Creating and removing it is a different calculation. I get opposite signs for the complete three-tick curvature contribution from two trial Euclidean fillings of the same boundary at the same volume. The paper has yet to specify the native transition.

| Claim | Independent result |
|---|---|
| 1. Ten-cell sphere and gain | Confirmed. All vertex links are spheres, the fundamental group is trivial, and a compatible insertion preserves the entire topology. The excess is four loops. |
| 2. Cell price | No free extra factor under the single-weight commitment. Normalized renewal gives no automatic tax. The allowed histories, volume, transition geometry and record space still matter. |
| 3. Favorable life cycle | The arithmetic works in the one-angle model. The sign fails to follow from the boundary data, even in Euclidean signature. |
| 4. Wide bends | The loop losses and ambient topology check out. Every changed example folds parts of the rim together and identifies vertices within some faces. An embedded hexagonal tiling would exclude all of them. |

## 1. What the ontology fixes

The full theory's opening commitments 1–5, B.4.3, G.1–2, H.9a §2f, H.11, H.14, P.9 and Q.11–12 draw the following distinctions.

* Geometry is the capacity substrate at a different scale. A port is relational. B.4.3 assumes distinct neighbors in its routing argument and proves injectivity of the **letters** under a single-copy ceiling. It gives no theorem about whether distant vertices of a bent face may coincide. I keep four distinct neighbors throughout the physical slice tests.
* H.9a derives diamond adjacency and girth six for the homogeneous point-inversion development. If each new chart must be a restriction of that very development, a four-ring fails immediately. The pocket needs the extension that permits local frames with curvature. A nonzero deficit is possible with the same local wedges and a different number of them around an edge. H.9a leaves the curved data open.
* Q.11b explicitly allows relational patches more general than tetrahedral balls. An ordinary manifold slice, its topology, the two-kind inversion maps and the requirement that each cage embeds in the quotient are different choices. The first three here come from the brief and toy. I test the last one separately. Even embedded cages need not form a strict simplicial complex.
* Commitment 2 selects the angular trace. Commitment 4 gives operational probabilities to decoherent records. The replaceable register can forget its input while the retained geometry evolves coherently. A history export need not distinguish the two geometries. Conversely, a different number of exported events could distinguish them. H.14 explicitly leaves this issue open across geometries.
* The compact paper's Many-Pasts and renewal discussion gives the same separation. The empirical paper's “Results and basis” treats the microscopic carrier as an interpretation of the effective source. It supplies no native birth operator. The standalone CDT paper, chapters 1–4, inherits the single weight and supplies a specific causal domain, normalized packets, boundary maps and counting rules. Its inheritance theorem requires those data to agree.

The v6 VM bundle's RUN_ON_VM.md, v6_cdt.py, v6_cdt_moves.py and v6_theory_run.py describe four-simplex surgery and a Regge or absolute-value spin-foam sampling weight. Neither the surgery nor an absolute tensor magnitude gives the complex transition for this cage insertion. The current standalone's normalized construction also distinguishes its packets from generic spin-foam weights. I used the sources read-only.

## 2. Spatial proof and an exact insertion rule

[geometry.py](geometry.py) reads the twenty entries from the brief. It builds the polygon identifications directly, traces the segments, and uses the **noncommuting** dual group relations. It imports no original solver. A loop here means a cyclic edge star, counted without orientation.

A segment has two face neighbors. The code checks cyclic stars and distinct transported ends. At a point the link has one triangle per incident T and one digon per M. The face identifications connect those pieces, and the edge cycles make the link a closed surface. For $t$ corners and $D$ incident edge ends its Euler characteristic is $D-t/2$. Every link of the ten-cell web has characteristic two. The counts $(V,E,F,C)$ are $(20,30,20,10)$, with precisely thirty order-four edges. All ten vertices of every cage survive distinctly.

Collapse a spanning tree of the dual graph. Its 20 bonds leave 11 generators. Each oriented edge star supplies the signed word of crossed faces. The script freely reduces these words and repeatedly solves a relation in which one generator occurs exactly once, substituting that word or its inverse everywhere. All 11 generators disappear. The dual three-cells have no effect on this group. By the [three-dimensional Poincaré theorem](https://www.claymath.org/millennium/poincare-conjecture/) the closed connected manifold is $S^3$.

**Insertion rule.** Cut the sphere along an embedded face disk. Equivalently remove a little open thickening of that disk. The remainder is a ball by the [PL sphere theorem in dimension three, Alexander's theorem](https://sschleimer.warwick.ac.uk/Teach/2018_3MFDS/References/Calegaris_notes.pdf). Its boundary is two hexagonal disks joined at the rim. Do the same local cut in the host. In the following formula each letter is a bijection of the six face vertices.

* $H$ maps the old A side to the old B side. $K$ maps the pocket A side to the pocket B side.
* $X$ maps old A to pocket B. $Y$ maps pocket A to old B.
* Require **$Y K^{-1} X=H$** on every rim vertex. Choose one of the three $X$ turns. The equation fixes $Y$.

This replaces a ball by a ball with the same parametrized boundary. The boundary homeomorphism extends over a ball. The exterior is fixed, so the original $T^3$ survives, including its fundamental group. This argument applies at any embedded host face, independently of the other cells. For removal, recognize the entire marked ball and check the restored ports and neighbors before closing.

I tested 20 pocket cuts × 4 host port types × 9 twists. Translation covers the other host positions. All 240 matching choices pass. The 480 mismatches still have spherical links, but give two order-30 edges in place of six order-10 edges and 14 faces with repeated vertices. For the nine twists at one representative cut, mod-3 first Betti number is 3 for each match and 4 for each mismatch. Local Euler tests alone would allow all nine.

| Geometry | Cells | Points | Edge orders with multiplicities | $E-2C$ |
|---|---:|---:|---|---:|
| Initial box | 128 | 128 | 256 × 6 | 0 |
| One insertion | 138 | 142 | 24 × 4, 250 × 6, 6 × 10 | 4 |
| Two separated | 148 | 156 | 48 × 4, 244 × 6, 12 × 10 | 8 |
| Second on first seam | 148 | 156 | 48 × 4, 250 × 6, 6 × 14 | 8 |

As a check, genuine flat periodic quotients with 138 and 148 cells have 276 and 296 edges. Use cyclic translations by $0,1,4,16$ modulo 69 or 74. These give equal cell counts with different global periods. They are controls for the bulk score, not alternate histories with identical time boundaries.

Six pairs of edge stars merge. Thus $\Delta E=30-6=24$ and $\Delta V=20-6=14$. Joining any closed sphere with an embedded hexagonal disk gives excess $E_s-2C_s-6$ for this operation. Repetition on the seam gives no size-independent branching cutoff under this rule. Gluing two such spheres already gives a composite 20-cell sphere with 54 loops and insertion excess 8. No claim of a second primitive shape follows.

## 3. Small closed webs without the original search cutoff

[small.py](small.py) uses a separate exact-cover search. **In this section only, every cage must retain ten distinct vertices.** A connected closed simple four-regular bipartite graph has $n$ cells on each side, $n\ge4$. At a point made from A corners and B midpoints, $3t=2m$ by face incidence. Each B cell can supply at most one midpoint there, so $m\le n$. For $4\le n\le7$ this leaves only $t=2$ or $4$.

Enumerate the adjacency graphs by taking complements inside $K_{n,n}$. The missing edges are empty, a perfect matching, a union of even cycles, or a cubic bipartite graph respectively. For seven per side the code generates unordered triples of missing neighbors with column sum three and removes row and column relabelings. It gets 16 graph representatives.

At a candidate point choose its A cells and one omitted neighbor per A, specifying each T. Each touched B must receive exactly two of the chosen corners into a single M. Require connectedness and cover every A corner and B midpoint once. This fixes the image of every corner across each face, hence the full port permutation. Solve its parity constraints for the local frames, then check the other color of points, all links, and topology. A simultaneous global reversal of frames does not change the unframed shape.

| Cells | Graphs | Covers before parity and embedding checks | Surviving closed manifold assignments | Spheres |
|---|---:|---:|---:|---:|
| 8 | 1 | 0 | 0 | 0 |
| 10 | 1 | 1 | 1 | 1 |
| 12 | 4 | 372 | 18 | 0 |
| 14 | 16 | 318 | 8 | 0 |

Every surviving 12- or 14-cell assignment has nonzero first homology mod 2. The ten-cell example reduces to the trivial group. Counts of assignments are before quotienting residual automorphisms. This establishes one sphere shape through 14 **within the embedded-cage class** by finite enumeration, independently of construction order. The broader class in the original search can admit identifications excluded here. The original four 14-cell maps are absent from closed_webs.txt, which records aggregate counts. I cannot individually identify their pinches from those totals.

## 4. The wide refills

[refills.py](refills.py) decodes the saved polygon shifts, builds the pasted 128-cell background, and also closes each replacement against a mirror of the removed patch. It checks that the old patch has a spherical boundary and that its double is a three-sphere. The same link and group tests certify each comparison sphere. Remove a slightly shrunken copy of the old ball inside the comparison sphere. The remaining replacement with a boundary collar is a ball. This collar matters when two original outside faces are paired directly. Substituting that collared ball leaves the ambient topology unchanged.

The saved files have **93 and 208** FILL records. The reported 97 and 212 exceed the actual counts by four each. Seven are same-size controls, leaving 294 changed rows. Rows can represent related placements.

| Cells | Rows | Loop excess | Direct rim pairs | Faces with repeated vertices in final box |
|---|---:|---:|---:|---:|
| 6 → 6 | 3 | 0 | 0 | 0 |
| 6 → 14 | 30 | −12 | 2 | 16 |
| 6 → 16 | 24 | −14 | 3 | 14–17 |
| 6 → 16 | 36 | −12 | 2–3 | 10–17 |
| 7 → 7 | 4 | 0 | 0 | 0 |
| 7 → 15 | 204 | −16 | 2–3 | 17–32 |

All pass the distinct-neighbor and ambient manifold checks. The longest edge cycle has order 74. None of the changed rows supplies an ordinary filling by new cells meeting every old rim face separately. Requiring embedded hexagons alone already rejects every changed row. A search for genuine wide refills should disallow direct rim pairings and check the resulting vertex classes after gluing to the exterior. The original claims about existence and cost need to name the class of geometry.

## 5. What a new cell costs

For the Q.11 vacuum the residual factors have trace one. A joint reset exports its prior input and prepares a normalized purification. Summing unobserved normalized alternatives yields one. Neither a factor of 1680 per cell nor its inverse follows. The replica quantity $\operatorname{Tr}\sigma^n$ concerns a different contraction. P.9's capacity accounting and the compact paper's history dimension bound could restrict the available register space. They give no universal chemical potential.

Q.11 shows that sewing and two-step positivity allow $D\widetilde T D$. The single-weight commitment excludes an independently appended slice factor. This principle carries over if applied to a specified native history. The free-length proof about subdividing flat regions does not cover curved insertion. Q.11a's binary switch acts on existing cells. Its identity $U_{\rm phys}J=J U_{\rm geom}$ needs a supplied geometric evolution. A change in the number of active cells requires a common Hilbert space or an explicitly normalized map between sectors, with resources for the extra registers and an inverse on the encoded subspace.

Q.11b also specifies a history domain, symmetry factors and volume treatment. If the volume action is $\lambda V_4$, the log weight in bits changes by $-\lambda\Delta V_4/\ln 2$. Ten extra equal-volume product cells cost ten cell intervals per tick, plus the transition volumes. Comparing to an equal-volume control cancels a pure volume term. Comparing to the original unmodified box generally does not. At the quoted bulk score, 0.1552 bits per added cell interval would balance the bulk gain in a variable-volume ensemble, ignoring ends. This is a break-even value, not a fitted price.

## 6. A microscopic test using only legal pockets

For identical wedges of $\pi/3$, total order is $12C$. A metric weight with $b_s$ channels per swept edge gives
$$
\log_2 W_{\rm bulk}=b_s\sum_e(1-\ell_e/6)=b_s(E-2C).
$$
At $b_s=0.388$ the gain is 1.552 bits per tick. The spatial face's projected and faceted areas differ. The geometric ratio $dL_*/A_{\rm ch}$ need not count independent binary systems.

The two 148-cell rows above give a sharper test. Suppose a single identical positive finite-dimensional wedge operator $X$ is traced independently around every edge. Write $w_j=\operatorname{Tr}X^j$. Then
$$
\frac{W_{\rm nested}}{W_{\rm separated}}
=\left(\frac{w_6w_{14}}{w_{10}^2}\right)^6\ge1.
$$
Cauchy–Schwarz applies to the eigenvalues cubed and raised to the seventh power. Equality requires every nonzero eigenvalue to be identical. The loop-only rule predicts equality. Consequently $w_j=r x^j$ for integer support rank $r$. Relative to the flat 138-cell control, the single pocket then has weight ratio $r^4$. Matching $2^{4(0.388)}$ would require $r=2^{0.388}\simeq1.309$.

**The fractional rule cannot be exact for that repeated microscopic trace, even on topology-preserving moves.** This test uses static layers and no prohibited single turns. It does not preclude the paper's effective metric continuation, nonidentical wedges, correlations or coarse areas. It gives a direct discriminator for a proposed native operator.

## 7. Testing birth and death at fixed cap volume

The brief's formula checks out with its assumed incident angles. Nineteen ordinary new faces get half a turn from the product side. The seam gets six quarter turns in total. A further cap wedge on each of the twenty faces gives $0.9616(9-10a/180)$ bits per end. At 104.478 degrees this gives +3.073 per end and +10.802 for three ticks. At 180 degrees it still gives +1.181 over two ticks. The proposed convex construction has extra contacts as MOVE_RULE.txt acknowledges. A skew hexagonal face also cannot be a single planar ridge of a convex four-polytope.

[cap.py](cap.py) tests a different, fully specified effective Regge geometry. Cone the triangulated ten-cell $S^3$ to an apex. The result is a topological four-ball. It is a **trial Euclidean filling** with freely chosen internal lengths. There is no assertion of global convexity, integer channel areas, causal foliation, stationarity or inclusion in the paper's CDT slabs.

In units $d=1$, triangulate each cage into 24 tetrahedra with vertices
$$
T=(-1/2,0,0),\quad M=(1/2,0,0),\quad
F=(0,\sqrt{2/3},0),\quad O=(-1/6,\sqrt{2/3},\sqrt2/3).
$$
Here $F$ is the face centroid and $O$ the cage center. In each local tetrahedron's coordinates the common apex has coordinates $(0,y,z,h)$. This specifies lengths in each simplex, with no single ambient embedding required. Equal distances to T and M ensure compatibility across inverted faces. All shared lengths are checked. Every simplex has positive volume for $h>0$. Total cap volume is $10V_{\rm cell}h/4$.

Sum interior deficits and boundary exterior angles in turns, weighted by triangle area over $A_{\rm ch}$. There are 240 four-simplices, 290 interior triangles and 480 boundary triangles. The end contribution is the cap sum minus one cut hexagon. The ordinary boundary triangles receive the half-turn normalization. At the seam, six product quarter turns replace two, subtracting one additional turn. Use faceted area $\sqrt6 d^2/A_{\rm ch}=1.019884$ consistently here, with $d/L_*=1.0731$, $A_{\rm ch}/L_*^2=2.7657$. The code checks grouped counts against a direct assembly using independently calculated dihedral angles.

| Apex projection $(0,y,z)$ at $h=0.2$ | Boundary bits | Interior bits | Net per end | Two ends plus three bulk ticks |
|---|---:|---:|---:|---:|
| Circumcenter | +9.423 | −4.963 | +3.440 | **+11.535** |
| $(0,3,0.5)$ | +7.720 | −9.252 | −2.551 | **−0.447** |
| $(0,4,0.5)$ | +7.721 | −9.515 | −2.814 | **−0.971** |

Each cap has volume $0.76980036\,d^4$. Entries use the curvature part only, with the same product and seam convention. The last two examples have elongated simplices. The signs are relative to zero curvature contribution with the volume term omitted. A common nonzero volume term shifts all three scores. These fillings fall outside the flat one-angle ansatz. They show exactly what information that ansatz discards. The commitment alone does not choose any row.

## 8. Is the preference physical?

A real Lorentzian action contributes a factor of modulus one to an individual amplitude. That observation cannot establish that the Euclidean bias is artificial. A well-defined transfer can encode genuine energy differences. [Ambjørn, Jurkiewicz and Loll](https://arxiv.org/abs/hep-th/0105267) construct the Wick rotation and transfer for their specific causal triangulations. The native cage domain needs its own construction. Q.11b distinguishes a finite positive two-step operator from one-step positivity and a continuum Lorentzian phase.

For example, take a real symmetric two-state Euclidean transfer with diagonal entries $1,r$ and off-diagonal $g$, with $r>1$ and $g^2<r$. Then $H=-\log T/\tau$ is defined. For $g=0$ the pocket has lower energy but a prepared flat state never creates one. At nonzero $g$ the maximum coherent transition probability is $4g^2/[(r-1)^2+4g^2]$. The diagonal preference alone fixes neither a rate nor the observed population. This example illustrates the missing datum. It does not identify the bulk score with a physical transfer matrix element.

For unresolved alternatives use $C_A=\sum_{h\in A}C_h$ and $\mathcal D(A,B)=\operatorname{Tr}(C_A\rho C_B^\dagger)$. When the records decohere, condition their diagonal weights on the realized present. An unrecorded pocket that disappears may interfere with a history in which it never formed. An exported distinguishing register can remove that interference. Neither route determines the matrix element for its birth. Even in a Euclidean ensemble, relative abundance also depends on multiplicities and the volume constraint. Counts of Monte Carlo proposals give no additional physical histories.

**Next calculation.** Keep a flat exterior and mark one face. Use the no-pocket and matched-pocket sectors, with a second seam insertion as a control. Specify allowed four-dimensional interpolations, time, volume, the boundary inner product, the source of fresh registers and the output records. Compute the two diagonal transfers and the forward and reverse matrix elements with identical exterior data. Test sewing, positivity on the physical support and record overlaps. Compare the two equal-size arrangements in §6. If the off-diagonal element is forbidden, the spatially legal pocket is unreachable from flat by that transition. If it survives, compute its record probability or the Euclidean ensemble observable with a justified continuation. These tests come before a large sampling run.

### Reproduction

Run `python -B geometry.py`, `python -B refills.py`, `python -B small.py` and `python -B cap.py` from this directory, with assertions enabled. Only cap.py uses NumPy. The scripts print to standard output. [checks.txt](checks.txt) records all four runs. Original simulations, move files, VM bundle and papers were left unchanged.
