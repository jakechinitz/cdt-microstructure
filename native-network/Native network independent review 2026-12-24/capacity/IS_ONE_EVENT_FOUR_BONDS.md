# Does one renewal have to include four whole bonds?

Independent test, 24 December 2026 · [Exact checks](event_checks.txt) · [Code](indivisible.py) · [Previous register analysis](CAPACITY_AND_THE_CLOCK.md) · [Full paper](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex)

**A complete cell reset must reach all four local ports. Giving that same event both ends of all four bonds requires a further condition.** There is a strong geometric reason to prefer four over two if each bond needs one owner. In the symmetric vacuum, cells acting separately cannot even choose two bonds each consistently using the quantum resources of Q.11 alone. A coordinated choice works. A whole-cell gate can also operate without assigning ownership of any bond.

I used the register, the symmetries and the history map as tests. No gravitational calibration entered. All results below concern renewal on fixed graphs. They test the flat, one-pocket and two-pocket configurations separately.

## 1. Where the inference changes meaning

| Source in the full theory | What it requires |
|---|---|
| §§3.3 and 22, lines 444, 2295–2316 | Faithful resolution selects temporal independence under the stated constraints. Many-Pasts conditions on records after the dynamics specifies their joint measure. The old replaceable system can survive in history. |
| H.8–9, lines 6976–7023 and 7181 | A completed local reset erases all dependence on the old cell, even through a reference. H.9 adopts the tetrahedron as the native gate. The depth-one permutation in H.8 assumes a prepared fresh input. The comparison bound concerns checking injectivity directly. |
| P.8, lines 18659–66 and 18689–96 | The fresh input is uncorrelated with the old present. Complete replacement is required each tick. Fresh inputs at different sites can be entangled with each other. |
| Q.11, lines 19767–19861 | Each cell holds four virtual modes and a 105-dimensional residual. Each coherent bond spans two cells. The specified reset is a joint channel on the graph. |
| C.8, lines 5213–22 | The counting argument defines an event as a complete four-label record and counts a shared label once. Carrying that definition over to ownership of whole coherent bonds is an extra identification. |

The [toy search rule R2](../../Native%20network%20toy%202026-12-23/SWAP_SEARCH_RULE.txt) explicitly makes this last identification. A Q.11 cell has dimension $2^4\cdot105=1680$. Four **whole** bonds contain eight virtual modes, four at neighbors. The residual is a separate factor. A physical map between these two descriptions has to specify who acts on those additional modes and residuals.

## 2. An isolated two-bond operation fails H.8

Let the proposed event replace two incident bonds and even give it the center's entire residual. Leave the other two local modes $U$ untouched. The old inputs with occupations $00$ and $11$ on $U$ remain perfectly distinguishable. Both have even parity. A full reset would give the same output for both.

For a quantitative test, entangle $U$ maximally with a four-dimensional external reference $R$. Project $RU$ back onto the original maximally entangled state. An operation confined to the other factors passes with probability 1. H.8 with the Q.11 marginal leaves $I_R/4\otimes I_U/4$, which passes with probability $1/16$. The gap is **15/16**. The isolated event cannot be a complete renewal at any center. The argument applies to any omitted local mode.

This test also catches an overstrong version of the four-bond proposal. A neighbor touched through one bond has three local modes left over. Its analogous gap is **63/64**. Requiring every touched cell to finish in the same event, with unsplit bonds and a single touch per mode, propagates the event across the entire connected graph. Four-bond stars require a distinction between the center and its neighbors. Alternating centers on successive ticks cannot change what happened inside either tick.

## 3. Can the cells even choose two bonds each?

Assume each bond has one endpoint owner per tick. A two-bond rule requires each cell to own exactly two of its incident bonds. This is a test of the physical assignment, even if only the completed layer has to erase the old state.

### A deterministic rule from geometry

A rotation fixing a cell must preserve a pair picked uniquely from the unmarked geometry. The even tetrahedral rotations move any pair to all six pairs. Even a threefold rotation fixing one port cycles the other three and preserves no pair. It also cycles the three ways of dividing the four ports into two unordered pairs.

I propagated frame rotations through the actual face transports, checking $T' h_u=h_v T$ on every directed bond. The chosen root is cell 0, on the original cut for the pasted examples. The last two columns count how many cells receive inputs from the indicated number of groups in the two specific schedules of the previous analysis.

| Graph | Rotations fixing root | Fixed pairs | Four-bond groups per cell | Two-bond groups per cell |
|---|---:|---:|---|---|
| Closed pocket, 10 | 12 | 0 | 5 from one, 5 from four | 10 from three |
| Flat, 128 | 12 | 0 | 64 from one, 64 from four | 128 from three |
| One pocket, 138 | 3 | 0 | 69 from one, 69 from four | 138 from three |
| Nested example, 148 | 3 | 0 | 74 from one, 74 from four | 148 from three |

The counts of contributing groups were also checked for all 276 second attachment sites with one chosen compatible transport per site. The symmetry test for two pockets used the displayed nested example. A generic asymmetric graph can carry more distinguishing information.

### A local quantum rule

Allow every cell to consult its entire Q.11 register, private randomness and private ancillas. Allow any simultaneous local measurement. Require actual owner choices, no communication during selection, no additional common random seed or prior schedule, and the fixed unmarked Q.11 vacuum. Cells may share the entanglement already in their bonds.

Pick a center $v$. Its four distinct neighbors lie on the same side of the bipartite graph. **No two of them share a bond.** After tracing out the other cells their joint state is a product. This follows directly from the edge product and the independent residuals of Q.11, with the usual even local fermionic observables. Local measurements at the four neighbors therefore give independent answers about their respective edges to $v$. A measurement at $v$ cannot alter this unconditional distribution.

Let $X_i$ indicate that neighbor $i$ claims its edge to $v$. Perfect agreement and two claims at $v$ require $\sum_i X_i=2$ in every outcome. Hence

$$
0=\operatorname{Var}\!\left(\sum_i X_i\right)=\sum_i p_i(1-p_i),
\qquad p_i=\Pr(X_i=1).
$$

Every claim must be deterministic. This rules out using the existing entangled pairs to generate a genuinely random, perfectly coordinated two-owner schedule in one local round. In the symmetric flat vacuum, port symmetry and exactly two claims per cell give $p_i=1/2$. Only $6/16$ neighbor patterns have the right count. **At least 5/8 of trials have a disputed bond at that center**, and the expected number of disputed incident bonds is at least $E|\sum_iX_i-2|=3/4$. The center could know all four answers and still face that counting obstruction. These are lower bounds for this protocol, independent of the number of cells.

The variance argument works for any fixed quota. At a site with transitive port symmetry the only deterministic invariant quotas are zero and four. A known A/B orientation can distinguish which class takes four. Selecting the class at random across the whole graph would itself need common information.

### What survives

I enumerated all assignments on the closed pocket by selecting two edges at each A site and imposing the complementary count at each B site. **216** work. None is fixed by all 60 orientation-preserving class-preserving symmetries, or even by the three that fix a specified cut. A uniform draw over the 216 respects the symmetries in distribution. Each local pair occurs 36 times. This draw supplies correlations among the four neighbors which the independent local operations lack. A previously stored matching, an extra correlated field or a coordinating preparation stage changes the hypotheses.

Apply the same scrutiny to four. The earlier implementation gives each A host its own residual and one matched B residual. There are 44 perfect matchings on the closed pocket. None is invariant under the full group. The **bond** assignment can be symmetric while that particular **residual** assignment breaks symmetry. Renewing the residuals locally avoids choosing a matching, and then a clock rule must say how those operations are counted.

## 4. A complete tick can conceal the grouping

Prepare one fresh coherent pair per edge and a purified residual per site, jointly independent of the old system. One can batch the preparations by the coordinated two-bond assignment above. The state itself needs no pairing of edges. At each site use a single whole-register permutation on its old, fresh and blank history registers. All sites do this in the same layer. The product of those local permutations obeys

$$
|\psi\rangle_{RA}|\Psi_{\Gamma,*}\rangle_{FP}|0\rangle_H
\longmapsto
|\psi\rangle_{RH}|\Psi_{\Gamma,*}\rangle_{AP}|0\rangle_F .
$$

Here $R$ is arbitrary, $P$ purifies the fresh state and $A$ contains all active cells. The equality follows on every basis vector by moving each old site to its history slot and each fresh site into its place. Linearity preserves all correlations. The residual moves with the site. The Q.11 encoding stays inside the injective code. The check compared two pairs of bonds, single bonds and site permutations on all 256 old occupation patterns times 16 fresh terms of a four-edge star, including fermionic signs. The residual permutation is covered algebraically.

Two independent endpoint *replacement channels* give $I_4/4$ on a bond, with overlap $1/4$ against its target projector. The simultaneous local installations above give overlap 1 because their inputs already share the fresh bond. Preparing that resource has a cost and causal structure which H.8 leaves outside the depth-one installation. This example respects whole-cell installation. It does not turn a two-bond preparation into a complete cell event.

The same completed isometry exports the same old state, including its reference correlations. It writes no extra fact about which pairs were batched. Many-Pasts provides no reason to count 216 distinct recorded pasts in that case. An actual schedule register, a partial-step intervention or coupling to a clock could distinguish implementations. A retained free mark must still leave no path information in discarded output. For coherent alternatives of geometry, Q.11a (lines 20066–88) also requires transport to the common frame before export. The fixed-graph identity proves no transition law between graphs.

## 5. The conditional four-bond theorem

Suppose each counted event must by itself replace its center for arbitrary old inputs. Its bond outputs are restricted to that center's incident edges. Each mode is written once in a layer. Require that events acting on disjoint outputs have independent preparation resources and cannot communicate or pass outputs within the layer.

1. H.8 forces all four local halves into the center event.
2. On product old inputs, separate events under these assumptions can only produce a product across their outputs. Each Q.11 edge is entangled, so its other half must belong to the same event. This is the step bypassed by the prepared shared input in §4.
3. With $x_v$ indicating a host, every edge satisfies $x_u+x_v=1$. A connected bipartite net has exactly two solutions, the two orientation classes. Four-regularity gives $4\sum_v x_v=2N$, hence $N/2$ hosts. Nothing here requires alternation.

Equivalently one can stipulate whole-bond ownership directly. The count concerns bond hosts. The completion must still specify residual handling. Even a four-bond channel can factor into four edge replacements. A unique symmetric choice of host does not prove that a physical interaction is indivisible.

## 6. A separate clock test

A fair common choice of host class gives host-indicator covariance $+1/4$ at distinct same-class sites and $-1/4$ at opposite-class sites. Suppose the continuum events of C.8 are assigned in advance to $N$ equal disjoint spacetime bins, one per site for a common tick. Independent Poisson counts conditioned on exactly $N/2$ events put probability $2(N/2)!/N^{N/2}$ on the two legal patterns. At 128 sites this is $3.49\times10^{-46}$. Even uniform sampling without replacement gives only $2/\binom{128}{64}$.

That specific fixed-bin identification fails. C.8 calls the graph a coarse relational structure. A graph constructed from a sprinkling afterwards would require its own derivation of the relation between hosts and continuum events. The count alone supplies no longest-chain statistics.

**Recommendation.** Keep four as a conditional rule for a clock that counts complete incident-bond updates with one endpoint owner and no additional pairing data. Specify whether a clock can register a partial update, what supplies correlated fresh inputs, and what renews the nonhost residuals. If the only physical record is the completed tick above, its history cannot decide the grouping.
