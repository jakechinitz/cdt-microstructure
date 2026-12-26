# The native graph at one tick

24 December 2026. Independent audit of TICK_BITS_RULE.txt and the full paper. Deterministic checks only. [Outputs](cage_results.txt).

The two three-tick runs with free-standing turns lost almost all their six-step incidence. The toy permits two distinct departures from a literal reading of the cage and angular-transfer constructions. Both can be tested on the first exchange out of flat space. The minimum lifetime for smooth equilibrium remains unknown.

## 1. Area, microscopic trace and clock

C.8 gives $L_*=c\tau_*$, $V_{\rm site}=v_{\rm ev}/(2L_*)$ and a **regular coarse** channel area $A_{\rm ch}=2.7657L_*^2$. Using the H.9a diamond volume for this site gives $d=1.0731L_*$. In an orthogonal product with time, one tick sweeps area $dL_*$. The resulting area ratio is 0.388003 per tick and 1.16401 over three ticks. A spatial face in the same embedding has projected area 0.96156 or faceted area 1.01988 in channel units. Setting the face to exactly one channel instead yields 0.39568 or 0.38420 on the swept edge. Near 0.4 is a reasonable geometric estimate. An exactly binary cap, a fixed tick and a fractional independent trace on each side are additional microscopic identifications.

Q.11a gives $U_{\rm phys}\mathcal J=\mathcal J U_{\rm geom}$. On any two graph basis states the intertwiner works both for identity and for $\exp(-i\theta X)$ where $X$ exchanges the states. The latter gives transition probability $\sin^2\theta$ in one measurement in that basis. This illustrates freedom in the identity alone. The paper also specifies collective count dynamics, which would need a map to these particular port exchanges and an account of how histories are read. C.8 times label renewal. SWAP_SEARCH_RULE explicitly assumes the same gate clock for geometry. Even a minimal circuit depth of three does not specify a distribution of dwell times or a hard exclusion on turns.

## 2. Exact obstruction for one repeated positive transfer

Use the ordinary trace of the same positive angle-only operator on each equal wedge, with independent loop factors as in the proposed microscopic reading of Q.11. Let $X$ be its full turn and $\rho=X/\operatorname{Tr}X$. Write $p=\operatorname{Tr}\rho^2$, $q=\operatorname{Tr}\rho^3$. The volume normalization cancels because the following layers have equal total length. All three layers pass the necessary link test below.

| Layer in the 128-cell box | Length 6 | Length 12 | Length 18 | Weight relative to flat |
|---|---:|---:|---:|---:|
| Flat | 256 | 0 | 0 | 1 |
| A0 port 2, A1 port 3, frame 1 | 244 | 6 | 0 | $p^6$ |
| A0 port 2, A1 port 2, frame 0 | 245 | 4 | 1 | $p^4q$ |

Both exchanges lose six loops and have identical temporal costs on entry and exit. Both can be held for the same number of ticks. The loop model gives $2^{-6b_s}$ per changed layer to both. Hence $p=2^{-b_s}$ and $q=p^2$. For eigenvalues $\lambda_i$,

$$q-p^2=\sum_i\lambda_i(\lambda_i-p)^2.$$

Equality requires every nonzero eigenvalue to equal $p$. The support rank must be $2^{b_s}$, an integer. This is the Q.11 positive power-sum argument applied to actual native loops. It requires only relative weights and both examples are available even with isolated turns disabled.

At 0.388 the required rank is 1.309. The mismatch has a lower bound. Newton's identity gives $q=(3p-1)/2+3\sum_{i<j<k}\lambda_i\lambda_j\lambda_k$. Matching the first exchange forces $q\ge0.64628$ versus $0.58398$ requested. The second exchange then weighs at least 1.10668 times the first per changed layer. For three layers that is a factor of at least 1.35. This gives a concrete test of an alternative microscopic transfer.

The fractional coefficient is legal as an effective area weight. A positive single repeated finite-state trace cannot generate it exactly in this toy. Correlated ticks, nonidentical wedges, other geometric matrix elements or a different trace can change the calculation. This argument selects no preferred lifetime or integer. In particular it gives no reason to select three.

## 3. The same complete loop spectrum can hide different local geometry

Interpret a cell as the ten-vertex H.9a cage with four hexagons. Label the four trivalent corners $T_i$ and the six bent midpoints $M_{ir}=M_{ri}$. The directed state $(i,j,l)$ exits face $r=6-i-j-l$ along the segment joining $M_{ir}$ to $T_j$. The inversion gluing across face $r$ with rotation $G$ identifies

$$T_i\sim M_{G(r),G(i)},\qquad M_{ri}\sim T_{G(i)}.$$

This induces exactly the step $(G(r),G(i),G(l))$. [cage_check.py](cage_check.py) checks both directions for all 12 rotations and 24 states. It identifies segments and vertices separately, checking segment counts against the directed circuit counts. The gluing is a specific extension of the cage interpretation to curved graphs.

A small surface around a point in a closed three-manifold must be a sphere of Euler characteristic two. At an identified vertex each trivalent corner contributes a triangle to this surface and each midpoint a digon. With $t$ triangles, $m$ digons and $D$ incident distinct hinges, its Euler characteristic is $D-(3t+2m)/2+t+m=D-t/2$. The two ends of each hinge stay distinct by the A/B and corner/midpoint coloring. Summing over vertices gives $2E-2C$ for $C$ cells and $E$ unoriented loops. Thus spherical links require $E=C+V$. Passing is a necessary check only. Even the thin periodic tube passes.

| A0 port 2 exchanged with A1 port 3 | Vertices | Hinges | Minimum link Euler characteristic | Length histogram |
|---|---:|---:|---:|---|
| Frame 1, permutation 0231 | 122 | 250 | 2 | 244 sixes, 6 twelves |
| Frame 3, permutation 1032 | 123 | 250 | 0 | 244 sixes, 6 twelves |
| Frame 7, permutation 2130 | 122 | 250 | 2 | 244 sixes, 6 twelves |

All three have the same matching, temporal loss of two bits and full spatial histogram. The original net4 and net4s checks accept the histories as admissible for every minimum from 3 to 12 with the exchange held exactly that long. No weight depending only on loop lengths can distinguish them. Of 324 oriented A0 swap proposals, 72 fail this test and 252 pass. All eight lone turns pass. These are proposal counts, not sampled probabilities.

Both three-tick logs with isolated turns end at averages of 0.056 and 0.059 loops per cell. Across 24 slices of 128 cells this gives at most 173 and 182 loops allowing rounding. Each closed slice needs at least 130 given both vertex colors. In each run **at least 23 of 24** final slices fail even the global bound. The swap-only mean 1.018 gives no such conclusion. In the earlier net3 half-scrambled pilot, 858 of 864 recorded slice observations failed the link test. These observations overlap and have different starts from net4. They are a check of the code and state space only.

If singular microscopic graphs are intended, keep them and test emergent geometry at larger scales. If each slice must be a closed spatial manifold, the current move set needs an admissibility condition. Restricting it would change the model. Neither reading guarantees a smooth phase.

## 4. Why eight ticks has little diagnostic power from flat

For a first proposed block of width $w$ in 24 periodic layers, either $K\le w\le24-K$ or $w=24$. A swap proposal reaches a valid local choice with probability $(3/4)^3$ from diamond. A lone turn is nontrivial with probability $2/3$. The respective Metropolis factors are $2^{-6(0.388)w-2}$ and $2^{-4(0.388)w-4/3}$, with the boundary deductions omitted at full width. [flat_escape.py](flat_escape.py) sums over the actual proposal mixture with ideal uniform draws and 12,288 attempts per sweep.

* With swaps only at eight ticks, the expected first move takes 4,438 sweeps. The chance of zero accepted moves by 1,600 sweeps is 69.7%.
* With turns at eight ticks the first move takes about 65 sweeps on average. That run did move and remained near flat. The log includes mean life 1,024 in a 24-slice periodic history. The code reports total port-time divided by change count, including constant ports in the numerator.
* With turns at twelve ticks the probability of zero moves by 1,500 sweeps is 86.0%.

These are first-move probabilities under the sampler, not physical times or equilibrium odds. The results establish access to a disordered state at three ticks. They do not establish an equilibrium threshold at eight.

## Reproduction

Run python -B cage_check.py, python -B loop_trace.py and python -B flat_escape.py in this directory with the saved pilot files. Compile [cage_net4.c](cage_net4.c) twice with C11 assertions enabled, once with -DSWAP_ONLY. It invokes the original checks without running the sampler. The source hashes for net4.c and net4s.c start E0BD7C499F30 and 41C1D87496E1. [loop_trace.py](loop_trace.py) enumerates all first-move histograms. These calculations are outside Lean. The papers, toy sources and runs are unchanged.
