# What does the paper require two cells to share?

31 December 2026. Source is the full theory paper, SHA-256 4c008a8200853b56f3182da427bb9fb96b68d2499f02db80dd7cc1b6fd11e1ab. The line references below are to the TeX source with that hash.

**The paper requires a common physical channel. Its selected vacuum already assigns the complete geometric weight. Making a classical mark readable separately on both sides is a further statement about records. Even that statement would not fix the relative weights of geometries.**

## 1. What the primitive rule shares

The fifth commitment (234–240), Section 5 and Q.2 (19033–77) begin with two oriented descriptions of one face. Put both frames in the same orientation. Two spin-3/2 slots decompose as

\[
 V_{3/2}\otimes V_{3/2}=V_0\oplus V_1\oplus V_2\oplus V_3,\quad
 Q=6P_0+5P_1+3P_2.
\]

Sharp matching transmits the seven-dimensional joint space \(V_3\). For instance, lowering the highest weight once gives

\[
 |3,2\rangle=(|3/2,1/2\rangle+|1/2,3/2\rangle)/\sqrt2
\]

where the entries on the right are the two magnetic quantum numbers. Matching is perfect and the two individual readings differ every time in this basis. The transmitted value 2 is collective. A common classical record of the total can be created with an appropriate measurement. No individual four-dimensional input slot alone can distinguish all seven total-spin values perfectly.

This concerns the primitive inputs. In the **encoded** Q.11 vacuum there is another obstruction. The independent unordered-set registers at the two cells imply that two original cell-local readings agree with probability at most 0.571665, as derived in [the earlier trace study](../Label%20trace%20and%20geometry/REPORT.md). The entangled virtual bond is real. It does not make the classical cell-local marks identical.

C.8 (5212–22) uses stronger bookkeeping. It counts 2N shared face labels for N primitive sites on a balanced complex and correlates the records through closure. Taking that literally as a common face record is possible. Taking it as perfect agreement of the two existing Q.11 local mark observables conflicts with the bound. A map from the collective observable to the counted record, including its renewal, is still needed to transfer that calibration. Q.11b's coarse simplices need not be literal primitive subdivisions (2525–28).

### Existence check for a common record

On a finite balanced four-regular bipartite primitive graph, the four edges at each cell can be given four different colors consistently. A set of k vertices on one side sends 4k edges into vertices each accepting at most four, so it has at least k neighbors. Hall's condition gives a perfect matching. Removing it and repeating decomposes the edges into four matchings.

Choose a single unordered set s with the paper's probability \(P_s\), assign its four marks to the four matchings by a uniform permutation, and draw each local orientation fairly. Each edge then has one common mark and each cell has exactly \(P_s/48\) on each routing and orientation. Repeating this normalized prescription from scratch contributes one to the conditional trace. This is a deliberately correlated mathematical witness. It uses a common random set, has limited joint support, and does not implement the local Q.11 vacuum, its entanglement, a local propagation law, or all the C.8 entropy assumptions. It demonstrates why even the same one-cell tables plus perfect sharing do not imply a Gibbs multiplier.

## 2. Where the weight enters

For a specified geometry T let \(u_T(m)\) be the positive shared-label integrand including the uniform reference and \(Z_T=\sum_m u_T(m)\). Let \(W_T\) include the selected geometry action, symmetry divisor and volume treatment. Compare two possible joint laws before the single global normalization.

| Construction | Joint weight | Geometry marginal | Labels conditional on T |
|---|---|---|---|
| Normalized preparation | \(W_T u_T(m)/Z_T\) | \(W_T\) | \(u_T(m)/Z_T\) |
| Decorated Gibbs ensemble | \(W_T e^{\beta\mu N_c}u_T(m)\) | \(W_T e^{\beta\mu N_c} Z_T\) | \(u_T(m)/Z_T\) |

Both can refresh the marks completely at every step. They have identical conditional label statistics. Their geometry laws differ. Merely observing a reset or shared labels cannot decide between them.

For the first law, a normalized isometry for the additional record would send each geometry basis state to itself tensored with \(\sum_m\sqrt{u_T(m)/Z_T}|m\rangle\). This is one map defined on all geometries before any present is selected. It preserves the geometry probabilities. This example does not establish its locality or the preservation of off-diagonal coherences after discarding records. Normalizing alternative pasts separately after selecting a desired present would violate G.2 (6352–66). Sections 3.3 and H.11 add probabilities for distinguished records and retain interference where distinctions have not been recorded.

The second commitment at line 228 independently specifies the **whole** Euclidean weight as the angular bond trace. It fixes the full-turn normalization. The Q.11b realization uses normalized isometries whose paired contractions are one (20196–20273). The angular trace survives. In this realization any further vacuum correction must be one, as also stated at 2529–31, H.10 at 8881–91, Q.11 at 19942–54 and J.12 at 13816–24. The current r = 3 vacuum test therefore has no missing independent face-label weight. The first row is an illustrative way of attaching normalized records, not a derivation that Q.11 uses a classical Gibbs state. A nontrivial label contribution could be part of a derived interacting transfer, but multiplying the already complete vacuum by row two would change the model.

## 3. A local check on literal identification

For a slice given by the boundary of a four-simplex, the dual graph is the complete graph on five cells. I held one cell's four shared indices open, contracted the other four cells, multiplied by the held tensor and normalized. The partition function also agrees with a separate closed contraction. The total variation distances below compare each joint marginal with its own isolated-cell law.

| Rule | Isolated mean closure squared | Shared mean | Total variation |
|---|---:|---:|---:|
| J.2 collision penalty 3 | 49.922203 | 49.892829 | 0.010596 |
| Strict injectivity | 50.222915 | 50.220304 | 0.004295 |
| Strict, no closure tilt | 50.666667 | 50.666667 | 0 |

Thus even strict injectivity and exactly the same local energy do not guarantee the Q.11 marginal on a closed slice. A constant centering cannot change a conditional marginal. This tiny example concerns a valid spatial host, not the balanced primitive graph of C.8. Reproduce with shared.py.

## 4. October and the subtraction

[8 October measure audit](../../cdt_native_point/measure_test_2026-10-08/REPORT.md), Section 3, used a different bare point. [9 October decision](../../cdt_native_point/resource_ledger_2026-10-09/record_measure/DECISION_geometry_measure.md) then chose a conditional record prescription with an admissibility gate. Its dynamics are an extra choice. Neither document is a measurement of the present three-channel runs.

The issue in that audit is real. With \(N_c=N_{41}/2\), omitting centering adds \(-\beta\mu N_{41}/2\) to log weight. Switching from a uniform reference to the raw seven-state trace adds \(N_{41}\ln 7\). At \(\beta\mu=2.49\), these give **alternative** offsets relative to the centered uniform convention of −1.245 and +0.701 per \(N_{41}\), respectively. For any \(+bN_{41}\) in log weight the count-basis shift is \((\delta\kappa_0,\delta\Delta,\delta\kappa_4)=(6b,-b,b)\). The two shifts in Δ are therefore +1.245 and −0.701. They are not error bars on 0.326. Both effects cancel exactly at identical \(N_{41}\). With the quadratic volume pin alone they do not cancel identically.

In Sections 24–25 and J.2, the homogeneous reference is a prescription. Given the ensemble and reference, its free-energy density is specified by the partition function and estimated by thermodynamic integration. The common shift \(E\mapsto E+C,\ \mu\mapsto\mu+C\) cancels. This is a calibration, not a parameter freely fitted to smoothness. Choosing the reference and the joint law still needs justification. In particular, automatic invariance under a common energy shift does not uniquely select the decorated measure. The comparisons here remove the entire linear term by matching counts, without estimating or choosing that reference.
