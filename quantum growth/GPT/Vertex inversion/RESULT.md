# What a second relationship can contribute

26 December 2026 · [Initial tests](PLAN.md) · [Capacity and numerical checks](CHECKS.md) · [Previous angular comparison](../Valley%20test/RESULT.md)

**One additional dynamical assumption gives a reversible tendency to fill gaps.** The calculation starts from the paper's actual bond exchange and the number of links in the directed web. It predicts a 3 to 2 ratio for the original comparison. The ratio follows conditionally. The paper does not pick the coupling. I would keep this as a candidate for the geometric generator.

![Four-line result](comparison.png)

## 1. Backwards from the measured gap

In the earlier four-dimensional comparison, a specified gap and a specified tip each had one allowed filling on the retained metric edges. The gap's Euclidean weight was 0.990603 of the tip's at zero volume price. If used directly as hopping strengths, the missing multiplier must exceed 1.00949 to change the sign. With phases alone, single-history magnitudes start equal. The old 10% strength variation was an illustration. There is no measured target for this variation.

Two incoming arrows coexist in one web. The order of listing them gives no extra alternative under the many-pasts rule. H.8 and Q.11 prepare a normalized state and export the old one. Q.11a can coherently transport this state between graph frames with an arbitrary chosen graph unitary. That is why the replacement rule alone cannot determine the transition. Q.8 allows a finite geometry-dependent capacity factor. The separate shared-label calculation gives about 1.0048 for the extra loop, too small under the Euclidean reading. [Checks and assumptions](CHECKS.md) give the details, including a failed port filter.

## 2. A specific extra postulate

**Couple a one-event geometric change linearly to the net change in coherent bond exchange, with one common real coefficient per link.** Compare both endpoints in the same capacity frame. Use the adjoint for removal.

Here is the motivation and its limit. The exchange part of Q.11 is

    X_e = c†_L c_R + c†_R c_L .
    Ω_e = (|10⟩ + |01⟩)/√2 .
    X_e Ω_e = Ω_e .

Every term is even in fermionic operators. Disjoint bonds commute. In the unmarked reference sector the sum of these terms has eigenvalue L, the number of active relationships. Each exchange returns exactly the same state. In this model no fresh flag says which exchange acted. The individual terms are contributions to a single transition matrix element. Each causal graph still appears once. A physical record of the active link would invalidate this addition. The old register is exported in the common frame as in Q.11a.

There is also a simple conditional uniqueness argument. Suppose the amplitude response depends only on net active links, is additive for disjoint increments, and has no separate event term. Then f(r+s)=f(r)+f(s) on positive integer changes, so f(r)=r f(1). These assumptions go beyond the paper. The exchange term has a direct physical interpretation as the response of the bond Hamiltonian to varying its hopping coefficient alone. Varying the **whole** Hamiltonian instead gives zero on the vacuum. Averaging its exchange terms gives one wherever links exist. Both alternatives use the same normalized bonds. Neither many pasts nor the vacuum state chooses the sum.

In a common frame with a shared reference for inactive bonds, let L be diagonal and T+ the bare one-event raising operator with any distinct unresolved histories already combined. The postulate gives

    B+ = [L,T+]             B− = (B+)†
    H  = H_diag − h(B+ + B−) .

In particular ⟨new|B+|old⟩ = (L_new−L_old) ⟨new|T+|old⟩. This is a Hermitian generator at finite cutoff. The full exchange operator gives the same compression on the reference sector. A pure rephasing by L would leave magnitudes unchanged and would give a different law. The rule applies here to additions and their reverses only. It supplies no independent rearrangement law and does not derive the real-time generator from the Euclidean sum. No multiplier has been added to Q.11b.

## 3. What the web actually counts

I called the previous web builder on the matched tip and gap with the same exterior. Splitting the base arrow replaces one link by two. That adds one net link. The tip also has one side link. The gap has two. The measured changes across the four families were (1,1,0,0) and (1,1,1,0). The first seed has just the split. So the new exchange strengths are h, 2h, 3h, and 4h for zero through three supporting sides. The first event is allowed. This counts changes in the whole directed patch, including any side link at the far end. The stated 3/2 applies to the original comparison with no further event attached. Adding an identical further link on both sides changes the ratio to 4/3.

I also checked two adjacent stacks, including unequal heights. The split links add k+l. Rank-preserving side links add min(k,l). Each extra position j has a partner precisely when j fits on the opposite side. A reversal removes the same increment. For a regular graph of stacks the generalization is

    V = B + Σ_i k_i
    L − L_background = c Σ_i k_i + Σ_{ij adjacent} min(k_i,k_j)
    Δ_i L = c + number of neighbours with k_j > k_i .

Each edge enters once. B counts original units. c=1 is the split itself. c=2 is a comparison with an additional guaranteed supporting link per unit. The local ratio depends on the actual neighbours. A pair of isolated stacks has a ratio 2/1. The earlier tip already had one supporting neighbour, hence 3/2. A single universal 3/2 for all paired states would be wrong.

For the simulation I retained the earlier aligned k_i+1 insertion histories. Their distinctness requires order-preserving transport of old units. Coherence requires equal phases and common final records. For strictly rank-matched snapshots the link count alone says nothing about the number of such histories. Treating all these insertions as having the same net link change uses maximal matching at a given height. Persistent mismatched strands, missing arrows or history tags could violate this step. The test used the directed web to check incidences. It did not construct all the four-dimensional fillings for the simulated trajectories.

## 4. Why the sign gives smoothing

For coordination z define g = h(c+z/2). This matches the leading uniform volume kinetic coefficient to the earlier g. It fixes the unit of time for the comparison. Neither the absolute microscopic h nor the price q follows from the vacuum. Write R = Σ_edges max(1,|k_i−k_j|). Counting additions and removals gives the exact row sum of the positive hopping matrix away from the cutoff,

    D = 2gV − gB − hR .

For each edge ij the contact contribution in units of h is k_i+k_j+1−max(1,|k_i−k_j|). The expression follows by counting k_i+1 up and k_i down amplitudes with the contact present only when the shorter side covers the new rank. I verified the identity exhaustively on pairs and four-cycles with heights 0 to 5. A cutoff only reduces the hopping sum.

For H_diag=qV, q=−2g+ε and initial heights zero, energy conservation and twice the product bound give

    |q|(⟨V⟩−B) ≤ ⟨D⟩
    h⟨R⟩ ≤ gB + ε(⟨V⟩−B) .

Thus **if the mean volume becomes unbounded**, the limsup of ⟨R⟩/⟨V⟩ along growing sizes is at most ε/h. On a four-cycle with c=1 and ε/g=0.02 that is 0.04. This is conditional on growth. It does not show that growth continues, that individual histories smooth, or that the bound persists for a different diagonal.

## 5. Finite test with removals

Four stacks on a cycle, initially bare, with no externally supplied time profile. Every stack can grow and shrink. I used the same q/g=−1.98 benchmark and exact symmetry reduction of the reachable invariant sector. This cycle is a reduced toy graph. A true one-family sheet has more directions.

| At gt=2 | Mean total units | Standard deviation | Unevenness at 8 units | At 12 | At 16 |
|---|---:|---:|---:|---:|---:|
| Equal hopping per insertion position | 20.43 | 9.16 | 0.686 | 0.808 | 0.862 |
| Link exchange, same diagonal | 7.91 | 3.51 | 0.485 | 0.432 | 0.351 |
| Link exchange, diagonal follows the hopping | 8.37 | 4.01 | 0.585 | 0.665 | 0.634 |

Unevenness means Σ_edges |k_i−k_j| / V at a specified total V. Giving all stacks zero extras initially does not ensure uniformity later. At fixed V the control is exactly uniform over weak compositions, even at finite total cutoff. Its unbounded mean is B[1+(2g sinh(wt/2)/w)²], w²=4g²−q², and its variance is B times m(1+m) for mean extra units m per stack.

With the fixed diagonal, the 12-unit states were **46.5% less uneven** than control at that same size. They carry only 3.45% probability at this time. The 16-unit states carry 1.02%. Ratios across these bins are conditional comparisons, not a time sequence. The larger outcomes are rare. Even comparing the entire distribution to the equal-hopping control at matching mean volume gives 0.414 vs 0.662 for the ratio of expected total height difference to expected volume.

The third row uses H_diag=−D+0.02gV−gB, with D taken from the untruncated graph. Up to an alternating volume phase and an additive constant, this is the negative divergence kinetic alternative motivated by Q.11a. It agrees with the first diagonal for uniform hopping. Its shape term cancels the previous energy argument. At 12 units the improvement falls to 17.7%. Smoothing persists in this short comparison under both prescriptions.

**Decision.** A local link coupling can supply the sign and a calculable strength. The finite dynamics slows down considerably. Neither de Sitter growth nor sustained expansion is established. Before a large run, determine whether the same microscopic insertion supplies a diagonal return term. On the cycle a direct check would distinguish a constant diagonal at fixed V from a shift of +hΔR. That measurement must come from an independent effective action or return amplitude. Fitting it to smoother histories would make the test circular.

[Checks and reproduction](CHECKS.md) · [Matched volumes](matched.csv) · [Four-stack histories](ring_52.csv) · [Pair controls](pair_240.csv)
