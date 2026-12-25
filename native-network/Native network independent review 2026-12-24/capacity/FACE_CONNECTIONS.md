# Matter on connections and the next layer

Independent review for Jake, 24 December 2026. This supersedes the optimistic interpretation of the 30-cell boundary in [the earlier check](BEGINNING_REVIEW.md). It keeps the earlier graph and changes which webs must satisfy the equations.

**Result.** With one equation at every point and every connection contributing equally to its six positions, the first joined web is forced to zero. The argument uses the 30-cell equations with arbitrary outgoing amplitudes to 40 cells. It also covers any larger extension with the same local support and the same 10 and 20 move tables. It does not prohibit a history of growing space in the theory.

## What carries matter

Jake's premise puts matter in the connections themselves. The full paper's opening commitments 2–5, §23.1, the face-exclusion discussion in H and the renewal identity in H.11 give a useful way to make this precise. A face connects two relational ports. Even the vacuum can pair ports in a state with one bit of entanglement. A persistent commitment of connection capacity can distinguish a particle from that vacuum. A face restriction is one concrete realization. Counting every ordinary connection as the same mass would give $2N$ identical terms on every closed four-neighbour web with $N$ cells, insensitive to the partner pattern.

A connection carries both the choice of partner and the state of the paired ports. A persistent pattern can involve several connections. A bare unmarked table of partners can miss persistent state information. No independent mass was injected here. The earlier adjustable diagonal source was a test of a different model.

## What follows about the swap

Cut connections $F=(a,b)$ and $G=(c,d)$ and join $(a,d),(c,b)$. The local ports remain. The partners change. A sharp conditional derivation is possible.

1. Suppose the contribution to the local clock equations is additive in the two cut connections, even where they meet. Give equivalent connections equal shares of one normalized swap.
2. Suppose the contribution of one cut is insensitive to its surroundings, the three cyclic turns and interchange of the two sides. One side has three corner positions and three midpoint positions. A turn permutes each triple and the side change exchanges the triples. The six coefficients must agree.
3. Each occurrence then contributes $1/12$. At a point $p$ the fraction is $(1_{p\in F}+1_{p\in G})/12$. A shared point receives twice as much as a point met once. A single joining face carries $1/6$ per position with the same assumptions.

These symmetry statements apply to an unmarked isolated cut. A second face selects an intersection and a committed state can select a channel. Additivity and the absence of sensitivity to that intersection require justification. Even a symmetric interaction can weight the intersection separately. The paper's one angular weight for a history does not fix a decomposition into point clocks. The six cage positions are also a choice in going from the port algebra to the geometry.

Many-Pasts constrains the sum of indistinguishable alternatives and the records which make them distinguishable. In the full paper H.10 averages a self-adjoint constraint with an explicit clock, $p_\chi+H_\Lambda$. It does not derive a separate zero equation at each cage point. Projecting a finite list onto the common kernel of such rows is an additional proposal. Its normalized layer fractions do not by themselves give time-dependent probabilities.

## Extending through the 30-cell equations

I used the saved data from [the beginning](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/the%20beginning/BEGINNING_RULE.txt). Number 0 is the smallest closed web and number 1 is the unique direct joining of two copies. The other numbers follow the stored class order. The proof allows arbitrary extra swap neighbours at 30 and arbitrary 40-cell successors, including complex amplitudes and either sign of the size term. There is no need to enumerate those successors to exclude growth. This is an exact feasibility test for a nonzero start under the proposed sign. It does not calculate a 40-cell distribution.

On a web $W$ let $A_{pf}$ equal one when point $p$ lies on face $f$. Write $t_p$ for the number of tetrahedral corners and $q_p=2-t_p/2$. All the proposed swap, growth and inverse terms are sums of whole face columns, including the six-point seam of a removal. A source carried uniformly by an individual connection has the same form. Even giving every face its own arbitrary complex value $J_f$ only gives

$$
-\frac{\beta}{2}q_p\psi_W+\sum_f A_{pf}J_f=0 .
$$

The values $J_f$ here are allowed more freedom than a real move table can provide. Impossibility with that freedom excludes every choice of actual outgoing amplitudes. Since each point touches $3t_p$ faces, for any signed point weights $v$ with zero sum on each face,

$$
v^T A=0,\qquad v^T q=2\sum_p v_p.
$$

If the last sum is nonzero and $\beta\ne0$, the amplitude of this web vanishes. A signed sum of the point equations cancels every possible contribution carried uniformly by faces and leaves a nonzero bend. This holds component by component for a vector of internal states if the bend acts as a scalar and the face support assumption holds.

| Equations imposed on | Webs checked | Forced to zero by this local test alone |
|---|---:|---:|
| 10 cells | 1 | 0 |
| 20 cells | 19 | 15 |
| 30 cells directly reached from those 19 | 154 | 140 |

Surviving a local test only means this particular obstruction is absent. The 154 count covers direct joinings, with no assumption that these exhaust the 30-cell swap closure. All 120 joining choices from each of the 15 excluded middle webs reach excluded children.

**The short contradiction.** The 20-cell web numbered 2 (76f9c906d8a4) has a signed sum with $v^Tq=-2$. Its amplitude vanishes. Its 120 joining choices lead to four distinct 30-cell webs, all excluded. It has no direct removal. Of its 16 swaps, eight go to web 4 and four to web 5, both excluded. The last four go to web 1. Summing the point equations leaves only $-4\tau\psi_1=0$. Thus the first joined web is absent for any nonzero swap strength. Independently web 3 (ab0297675fea) gives $-2\tau\psi_1=0$.

With the original empty-start equation and proposed sign, $-(10\beta+20h)\psi_0+20h\psi_1=0$. Positive $\beta,h$ then force the start to vanish too. Changing the start equation alone cannot restore web 1. The reversed sign still excludes the joined amplitude, even at the value of $h$ that cancels the start diagonal. With bend off the constant solution survives for difference operators, providing a control. With swaps off the short contradiction loses its last step.

## What connection states could change

There are two places a connection model can enter. A contribution at web 2 that is diagonal in its own amplitude vanishes when that amplitude does. For a term carrying a neighbouring amplitude into web 2, the four independent swap columns matter separately. For web 2 the unnormalized point columns have a four-row determinant of $-16$. For web 3 the two columns have a two-row determinant of $4$. Hence each returning contribution must vanish separately. Multiplication by an arbitrary nonzero complex phase or an injective state transport for each of these swaps cannot help. This does not cover a coherent sum of microscopic paths within one swap whose combined transport has a kernel. Nor does it cover a change to the support of the bend or the move.

I tested an extra assumption that a committed connection must keep its two endpoints. The 12 outgoing swaps from web 1 cut 12 disjoint pairs of connections among its 40 faces. Each fixed connection forbids at most one swap. At least 12 fixed connections would be needed to forbid all these exits by that mechanism alone. This is a combinatorial diagnostic. It gives no particle mass or evidence that locking 12 works dynamically.

A minimal next calculation would distinguish the state of the connection from the naming of either endpoint. For a single committed channel entering on $(a,b)$ the alternatives are to preserve the pair and veto the cut, carry the commitment to $(a,d)$, carry it to $(c,b)$, or encode it jointly. In a two-channel model with an orthogonal one-commitment basis, symmetry under exchanging the sides allows a coherent transport $U=e^{i\alpha}(\cos\theta\, I+i\sin\theta\,X)$, where $X$ exchanges the two channels. The reverse uses $U^\dagger$. This family illustrates the freedom even with exchange symmetry and reversibility. The paper does not set $\theta$ from these assumptions. A history output identical for the alternative routes retains interference. Orthogonal route records remove it in the reduced state. A reversible description keeps the exported registers.

The calculation rules out merely changing that angle while keeping the same whole-face support, injective transport and point equations. The useful question is which local variations the connection algebra actually permits. For instance if allowed clock variations are themselves $\delta N=A\,\delta n$, varying the action tests $A^TC=0$ for point residuals $C$. A residual in the null space of $A^T$ then goes untested. This is exactly the part responsible for the obstruction. It would be circular to discard it solely because it prevents growth. Derive the permitted clock variations and the response of a committed connection before changing the equations.

## Reproduction

* [face_obstruction.py](face_obstruction.py) reconstructs incidence matrices and computes exact integer witnesses using SymPy. Run `python -B face_obstruction.py` in this folder.
* [face_witnesses.json](face_witnesses.json) records all 155 independent local exclusions. Within each web the point order follows first occurrence by cell, then by local cage slot.
* [check_connections.py](check_connections.py) checks those integers by direct summation, verifies the necessary child and swap destinations and computes the nonzero minors and the fixed-connection count. Run `python -B check_connections.py`.
* [layer_probe.py](layer_probe.py) is the exploratory numerical check. The proof uses integer arithmetic. No existing run or paper was changed.
