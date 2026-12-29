# The equal-length web and Entropic-EFT-Lean

27 December 2026. Checked against [main at 63bccaab](https://github.com/jakechinitz/Entropic-EFT-Lean/blob/63bccaab8ffd0341c4aa43c4e1cd8d2bdca12138/README.md). The target is the paired, contact-allowing experiment with ten net wall crossings. The earlier three-channel CDT campaign and the optional layered control are separate experiments.

**Decision. Continue the one-channel calculation.** Its relative geometric weight at fixed volume agrees with the angular formula. The old interpretation of the simplex counts fails for the new geometries. The result survives because one channel and equal Euclidean lengths make the angular weight depend only on the total number of triangles and the total number of simplices.

## What carries over

* [Appendix Q](https://github.com/jakechinitz/Entropic-EFT-Lean/blob/63bccaab8ffd0341c4aa43c4e1cd8d2bdca12138/Entropic/AppQ/Algebra.lean#L288-L305) sets b = ln(2)/(2π) and gives the trace exp(bδ) per channel. [SingleWeight](https://github.com/jakechinitz/Entropic-EFT-Lean/blob/63bccaab8ffd0341c4aa43c4e1cd8d2bdca12138/Entropic/Extensions20261213/SingleWeight.lean#L59-L73) gives the assumptions on the scalar transfer, continuity, angle splitting and the state after one turn.
* [The channel relation and parity test](https://github.com/jakechinitz/Entropic-EFT-Lean/blob/63bccaab8ffd0341c4aa43c4e1cd8d2bdca12138/Entropic/AppQ/Algebra.lean#L392-L414) allow one channel with α = 1 and three channels with α = 7. Neither identity uniquely selects a branch. The area formula there uses the usual mixed triangle. In the new experiment every Euclidean edge is equal after rotation, so even triangles with just one marked time edge have the same area.
* [HostCount](https://github.com/jakechinitz/Entropic-EFT-Lean/blob/63bccaab8ffd0341c4aa43c4e1cd8d2bdca12138/Entropic/Extensions20261119/HostCount.lean#L25-L64) explicitly assumes the triangle-count relations. The [claim ledger C10-115](https://github.com/jakechinitz/Entropic-EFT-Lean/blob/63bccaab8ffd0341c4aa43c4e1cd8d2bdca12138/ledger/LEDGER.md#L1006) identifies the geometric inputs.

## The count that changes

Let Kij count four-simplices whose signed time-edge component has i vertices on one side and j on the other, i ≤ j. Vertices outside that component are allowed. The paired experiment excludes K11. The two conventional types are K14 and K23. The new types are K12, K13 and K22.

Write W for the number of spatial tetrahedra and S for spatial triangles. Each K12, K13 or K14 has one spatial tetrahedron. K22 and K23 have none. Count each spatial tetrahedron on both sides of the gluing, and each spatial triangle in its two spatial owners.

    2 W = K12 + K13 + K14
    4 W = 2 S
    S = K12 + K13 + K14

The old identification S = K14 fails whenever K12 or K13 occurs. At sweep 10,100 in the even 2,048 run there were 916 spatial triangles, 764 conventional K14 blocks and 152 K13 blocks. Those 152 account for the discrepancy exactly.

Let n,E,F,T,M count vertices, edges, triangles, tetrahedra and four-simplices. For a closed triangulation with Euler characteristic zero and vertex links of Euler characteristic zero the three relations are

    n − E + F − T + M = 0
    2 T = 5 M
    2 E − 3 F + 4 T − 5 M = 0.

They imply F = 2n + 2M. In HostCount.logW_counts use P = S and Q = M − S as effective groups. Then F − S = 2n + P + 2Q. Interpreting P as the number of ordinary (4,1) pieces would be wrong. At equal lengths the action can also be obtained directly without such a grouping.

## Angular weight and volume controls

Each regular Euclidean four-simplex contributes ten angles θ = acos(1/4). Summing hinge deficits gives

    log W_angle = b (2π F − 10 θ M)
                = n ln 4 + c M
    c = ln 2 (2 − 5 θ / π) = −0.0678222915799843.

The factor 4 per vertex already comes from the hinges. Applying a further factor per vertex would double count it. Every allowed type has the same angular cost, giving zero type asymmetry. The native target before symmetry counting is

    log W_run = n ln 4 − 0.8 M − 0.02 (M − M_target)²
              = log W_angle − 0.732177708420016 M − 0.02 (M − M_target)².

The implementation splits these terms between dW and diffweight. The larger build includes optional KK, DD and LL overrides for controls. Recorded native samples matched the default expression. At fixed M the relative angular weight is exactly 4 raised to the change in n. The extra terms control the sampled volume. They cancel at the same M and influence comparisons across M. A strictly fixed-volume analysis should condition on M or account for the bias. Neither control coefficient is established here as a physical constant.

## Lean verification

Lean 4.35.0 returned exit code 0. The checked file contains the repository's Appendix Q declarations from lines 288–305 and 392–414, the HostCount body, and the new bridge lemmas. The check used the repository's mathlib pin 56a005855ea17e0b0958f73ec801ae140b0a1679. Each of unit_branch, spatial, totals, grouped, angular and fixed_volume printed only propext, Classical.choice and Quot.sound as axiom dependencies.

[CheckedSource.lean](CheckedSource.lean) is the exact self-contained source checked with the pinned mathlib. [NativeCompatibility.lean](NativeCompatibility.lean) provides the same new proofs with normal project imports, ready to review. [check_lean.py](check_lean.py) reads the upstream declarations directly from the pinned Git commit and runs the local compiler on the combined source. Pass the Git checkout path as its only argument. This was a targeted check. The complete upstream library and the separate import-based file were not rebuilt.

The proof establishes consequences of the stated incidence assumptions. It does not formalize the C code, construct the topology, prove erasure of all labels or establish equilibration.

## Direct checks

The [saved audit](counts.csv) covers all 8,000 measurements from the two 1,024 experiments and a snapshot of 367 measurements from the active 2,048 runs. The latter cover 18,800 sweeps from the even start and 17,900 new sweeps from the humped start. The raw mesh check covered 4,000 and 183 frames respectively. Every checked frame passed. Every logged row differed from the literal old spatial-triangle count. The maximum absolute discrepancy between recorded and reconstructed log weights was below 5 × 10⁻⁹, consistent with rounded logs.

The [reader](audit.py) groups ten triangle incidences per simplex by vertex IDs, sums deficits using the measured orders, counts spatial owners, checks wall pairings and classifies each signed simplex. Run python -B audit.py --all to check the available frames again. This checks stored geometry and weight records. It does not verify each attempted transition.

## What remains an assumption

* [FiniteRegulator](https://github.com/jakechinitz/Entropic-EFT-Lean/blob/63bccaab8ffd0341c4aa43c4e1cd8d2bdca12138/Entropic/EFT/Lattice/FiniteRegulator.lean#L38-L57) includes a proposition named hostConnectedAndFoliated in a data structure. A field of type Prop does not prove that every physical host must be foliated. The present experiment allows spatial contacts. It cannot be cited as satisfying a global-foliation premise.
* Extending two-owner pairing to all spatial triangles, the legal move catalogue, symmetry convention, causal checks, topology, period and Euclidean continuation remain inputs. This is the geometric sector. It does not explicitly sum matter or capacity labels.
* [Compatibility.History](https://github.com/jakechinitz/Entropic-EFT-Lean/blob/63bccaab8ffd0341c4aa43c4e1cd8d2bdca12138/Entropic/Compatibility/History.lean#L6-L10) distinguishes a growing archive from a periodic example. The periodic regulator has no demonstrated identification with an infinite archive or unitary time evolution.
* [ReggeGraviton](https://github.com/jakechinitz/Entropic-EFT-Lean/blob/63bccaab8ffd0341c4aa43c4e1cd8d2bdca12138/Entropic/ReggeGraviton/Graviton.lean#L5-L17) concerns a linearized operator on a specified lattice. Convergence, de Sitter scaling and the graviton spectrum of this ensemble require separate evidence.
* Recalculate the action from the actual hinge areas and angles before changing α or channel assignments. The simplification here is specific to equal lengths.

The archived data and manuscripts were left unchanged. No changes were pushed to GitHub.
