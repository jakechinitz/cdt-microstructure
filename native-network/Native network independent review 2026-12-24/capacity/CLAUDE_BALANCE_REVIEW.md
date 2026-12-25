# What the new growth results establish

24 December 2026 · [Recalculation](balance_crosscheck.py) · [Numbers](balance_checks.txt) · [Reversible moves and interference](REVERSIBLE_GEOMETRY.md)

I read the [balance draft](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/BALANCE_RULE_DRAFT.txt), [growth tests](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/irregular%20space/IRREGULAR_RULE.txt), [patch search](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/patch%20search/PATCH_RULE.txt), [birth argument](../../Native%20network%20toy%202026-12-23/birth%20of%20cells/BIRTH_RULE.txt), and [timing rule](../../Native%20network%20toy%202026-12-23/swap%20timing/RULE_SWAP_TIMING.txt). I used the archived graphs, completed logs and fresh finite matrix calculations. No simulation was started or changed.

**The central advance is a falsifiable constraint proposal.** Its weak point is local consistency. I can make the summed constraint vanish exactly on eight actual fixed-capacity geometries while proving that no state there satisfies all the local equations under the positive local shape assumption. I would check that obstruction before fitting a speed or expanding the search.

## 1. Independent checks on the data

* The [legal moves log](../../Native%20network%20toy%202026-12-23/legal%20moves/LEGAL_RULE.txt) and the independent search agree on 18 strict openings. A ten-cell insertion followed by one of twelve openings gives zero total excess loops. The same combination leaves ten positive and thirty negative cells, with total positive and negative parts $+23/6$ and $-23/6$ on the representative 138-cell web. I confirmed the original pocket's $+6.4$ and $-2.4$ split.
* Claude's search rules predate this review. I treat that overlap as a consistency check. The searches share the pocket and conventions. Both sets of tests find rigid flat space for the restricted move family. No general rigidity theorem for bigger moves follows.
* I rebuilt the twelve final growth graphs directly from the compressed archive, verified four different neighbors, spherical vertex links and embedded cells, measured vertex occupancies and computed all ordered pair distances. This is a check of saved endpoints, without a new trajectory or an independent proof of their complete spacetime histories.
* Holding the total bend close to zero gave mean distance 11.217 at 2,008 cells and a largest vertex share of 1.843%. Free growth gave 8.147 and 3.013%. The effective dimension over 508 to 2,008 cells is 3.52 at the first endpoint measurement and 4.20 after more swaps. Both miss the declared upper limit of 3.4. The drift makes an asymptotic dimension claim premature.
* With local penalties and the total held, mean distances at 1,008 cells range from 18.79 to 22.27 versus about 8.3 for the flat comparison. One correction matters for the free control. The C distance summary in grow.c normalizes over distances 1–60. The free T=5 graph has diameter 80 and 5.19% of all ordered pairs beyond 60. Its full mean distance is **31.32**, above the reported 29.4. This strengthens the long-distance failure.
* All six balance-placement and random-control endpoints at 3,072 cells miss at least one target. At 0.1 swaps per cell per tick and radius two, balance placement gives bend per cell +0.0462 and largest point 1.416%, while random placement gives +0.0618 and 0.911%. Each passes a different criterion. There is no replicated placement advantage. The controls recalculate the insertion budget from their own evolving geometry, so these are matched in target size rather than identical time histories.
* The growth programs are algorithms for assembling webs. In bal.c the local partner proposal uses a shared edge loop, the target counts successful swaps, and the placement is one-way. Those ingredients can bias the sampled web even when the explicit score penalty vanishes. These tests exclude their particular recipes. They leave other probability laws open.
* I averaged the corrected loops_per_cell column over the last 40 half-tick observations of each of the 16 completed 138-cell timing cases. At scale 1, results range from 1.558 to 1.890. Neither K gives a smooth pair of starts. At scale 1.5 all eight cases are below 1.75. Including the left endpoint leaves these decisions intact. The larger 260-cell cases were incomplete at inspection. Their transient readings are excluded.

## 2. Why the signed ladder deserves attention, with a qualification

The [ladder code](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/checks/froth.py) uses $k=0,\ldots,K$ and positive size-edge coefficients $h_k=39.6353(N+10k+5)/400$. Let $L$ be the positive difference operator with quadratic form $\sum h_k|\psi_{k+1}-\psi_k|^2$ and $a=4(0.26893)$. The two comparisons use the lowest eigenvector of $L\pm a k$.

At $N=128$, the attractive sign gives mean pocket count 395.59 for cutoff 400 and 794.34 for cutoff 800. The other sign gives 1.08935 at both cutoffs. At $N=524288$ it gives 24.2377. The low fraction is real within this ladder. The growing kinetic coefficient and linear potential explain the scale. A packet of width $w$ near the origin has costs of order $N/w^2$ and $w$, suggesting $w\sim N^{1/3}$ and a fractional size of order $N^{-2/3}$.

There is a decisive distinction between a lowest eigenvector and a solution at zero. For $L+ak$, a zero must be constant across every hop and vanish at every $k>0$. Hence only the zero vector works. This holds for every finite cutoff above zero with all hops positive. The opposite overall sign of the empty balance equation gives the same kernel. The first eigenvalue is 2.11116 at 128 and 39.3841 at 524,288. Claude flags this correctly. No physical empty state of this truncated constraint has yet been selected. The reward comparison is likewise a ground-state diagnostic of a specified operator.

The uniform wavepacket check uses the coefficient it recovers. At fixed local $N$, the lattice symbol per cell is $4c\sin^2(sp/2)/s^2$ for $c=39.6353/4$. Differentiation gives the stated group-velocity relation $\theta^2=4c m(1-ms^2/(4c))$. This checks the discrete dispersion prescription. The derivation assumes the selected size variable, clock and hop. It supplies no independent law for choosing a ten-cell insertion.

## 3. The 54-cell test already has an obstruction

Write the proposed local operator as
$$
C_c=M_c+S_c-D_c-\beta B_c,\qquad \beta=0.26893.
$$
Here $M_c$ is nonnegative matter, $S_c$ the proposed nonnegative local shape operator, $D_c$ the magnitude of the subtracted size contribution, and $B_c$ diagonal in a marked geometry basis with eigenvalues $b_c=\sum_{e\ni c}1/\ell_e-2$. Positive local $S_c$ is stronger than positivity of the sum. What follows assumes the local condition and a common identification of the cells.

I tested the 54-cell periodic box Claude proposes. No one- or two-bond change survives the strict spatial tests among 75,330 candidates. Adding one pocket gives 64 cells and the same 18 genuine openings as in the 138-cell case. Fix the original face and retain the pocket plus those 18 outcomes. For each cell in each configuration I computed $b_c$ by rational summation over the actual edge stars.

**Eight original cells have strictly negative bend in every configuration**, both at 64 and at 138 cells. At the two original endpoints the largest possible value is $-4/15$. At 64 cells the endpoints are 0 and 27, and at 138 they are 0 and 64. All 19 entries at either endpoint belong to
$$
\{-2/5,-11/30,-1/3,-19/60,-4/15\}.
$$

For every normalized superposition in this sector the expectation of $-\beta B_c$ at either endpoint is therefore at least $4\beta/15=0.0717147$. A necessary condition for a physical state is
$$
\langle D_c\rangle=\langle M_c+S_c-\beta B_c\rangle\ \ge\ 4\beta/15 .
$$
The sum of bends over the original exterior cells is at most $-12/5$ in every one of the 19 configurations, so the total exterior size contribution must be at least $12\beta/5=0.645432$. This is an expectation bound in the draft's units. It gives no speed or probability of growth.

No strength or phase of a locally positive shape term solves this if size dynamics is absent on those cells. Allocating growth exclusively to the new ten cells fails here. Including the original flat state, changing the placement, admitting additional states, allowing local terms of either sign or changing the observable used as local curvature can alter the bound. It is not a no-go for the full theory. A fixed total cell count alone also does not set every local expansion term to zero.

## 4. A concrete false positive for the summed test

Use the eight actual configurations of [the three-switch calculation](REVERSIBLE_GEOMETRY.md). The sum of bends is $4-4k$ for $k$ toggled switches. Suppress the size and matter terms in this control. Choose the unsigned shape Laplacian with equal strength $t$ on the three bit flips $X_i$. The total operator is
$$
C_{\rm sum}=t\sum_i(I-X_i)+a(k-1),\qquad a=4\beta .
$$
Three independent two-state diagonalizations give
$$
E_{\min}=3t+a/2-3\sqrt{t^2+a^2/4}.
$$
It vanishes exactly at $t=2a/3$. The numerical residual was $1.17\times10^{-16}$. The initial pocket has probability 0.512 in that ground state. Yet 20 cells have strictly negative bend in all eight states. Every positive local decomposition of that shape term fails the local test without a compensating size contribution. This value of $t$ is a constructed control, never a fitted physical rate.

## 5. Next mathematical test

First specify how a size hop acts on the exterior and identify the common cells across different sizes. Build all $C_c$ on one domain before solving any one of them. For a finite positive inner product, stack the maps vertically and test the smallest singular value. Equivalently the positive matrix $\sum_c C_c^\dagger C_c$ has kernel exactly $\bigcap_c\ker C_c$, since its quadratic form is $\sum_c\|C_c\psi\|^2$. Test stability against increasing the cutoff and report the residual by cell. A small eigenvalue of the sum of the constraints is insufficient. This test alone does not establish the constraint algebra or a physical inner product in the continuum.

There is also a calibration problem. On the exact flat 54-cell starting state a Hamiltonian supported only on these legal two-bond changes has no outgoing graph entry. Its restriction there supplies no propagating graph wave from which to read a speed. Fixing a strength by $c$ requires specifying a background that supports a family of wavelengths, a clock and the map to metric perturbations. Even then one velocity need not fix every independent channel.

The [full theory](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex), N.12–15, supports the opposite kinetic signs for homogeneous volume and shape. It explicitly leaves the simultaneous local constraints open. The birth argument separately rules out pairwise joined beginnings if whole-tick product cages carry a consistent time direction along each connected spatial slice. The two starts require opposite time orientations across their shared cap. Unequal-boundary blocks evade that premise. The spatial exchanges checked here alone do not define those blocks.
