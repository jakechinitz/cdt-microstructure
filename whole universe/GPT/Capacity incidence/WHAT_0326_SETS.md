# What selects three, and what 0.326 actually does

26 December 2026. Paper derivation and read-only comparison with the large-volume engine. No phase result was used to choose r. No simulations were started, resumed, stopped or changed.

## 1. A precise version of the proposed premise

**Proposed local rule.** Within a single four-simplex, the incidence pattern of its hinge channel counts must determine which links advance time, up to time reversal, using the least primitive capacity that permits this reconstruction.

This has two independent demands. The first asks the geometric counts to encode the causal split locally. The second chooses the least costly such encoding, with cost measured by the number of primitive facets. Both need stating. The existing commitments motivate the first through the identification of geometry and capacity, but do not limit the decoder to hinge counts. A bound on local capacity does not imply least resource usage.

Start with the two-length continuation, a common mixed multiplicity r, one spatial channel and the 4+1 and 3+2 vertex splits. These are the two standard types available once a proper spatial manifold and the local cone conditions of CHANNELS_AND_CLOCK.md are required. Alternatively assume this causal simplex domain directly.

* At r = 1 all ten triangles report the same count. The incidence data of an abstract simplex are invariant under every permutation of its five vertices. All ten edges are equivalent. No relabelling-invariant rule can choose a nonempty proper subset as time edges. The same argument can be expressed as an ambiguity among five 4+1 partitions and ten 3+2 partitions.
* At r > 1 the channel pattern distinguishes the two counts. Four spatial triangles give the boundary of the unique four-vertex spatial base. One spatial triangle gives the three-vertex side and leaves its two-vertex complement. The cross-edges in the recovered partition are precisely the time edges. Thus no extra edge-type list is needed inside that simplex. Adjacent reconstructions still have to agree and a time orientation is still needed. An isolated 2+2 tetrahedron has four equal mixed counts and cannot alone tell which pair belongs on each side. A stronger rule demanding recovery from each single tetrahedron's counts would fail even at three.
* Each simplex contains a 3+1 tetrahedral wall with 1+3r external ports. In the Q.11b patch construction 4V−2E is even, hence r is odd. By the two requirements above r = 3. The explicit connected interfaces in Q.11b establish availability on this branch. This avoids assuming that every larger odd number has a successful realization.

**Why it remains a postulate.** Nothing in the five commitments at lines 224–250 of the full paper makes the triangle multiplicity the only observable that can tell space from time. In C.8 a clock is a chain of renewals. A signed causal incidence or an old-to-new record relation can distinguish the roles even when the rotated areas coincide. At r = 1 the Lorentzian squared lengths +a² and −a² are already different. Equal Euclidean lengths do not erase that information if the arrows are retained. A one-bit hinge on either kind of triangle obeys the same per-channel gluing law. Q.4 separates geometric and capacity data. H.10 (9130–9139) and the closure ledger (20322) explicitly leave the geometric host open. Full support over a specified set of histories does not order different encodings by how few channels they use. Without excluding other information, the least count is one. Without minimality, oddness and distinguishability do not select a unique value.

Section 24 and Q.11b therefore permit a clearly stated conditional model. The argument for r = 3 uses the information available at one simplex, independently of whether its dynamics makes a smooth universe.

## 2. Which number is fixed?

The candidate r = 3 sets α = (1+3r²)/4 = 7, so the magnitude of a time edge is √7 times the spatial edge. It also gives the local parity clock under the conditions in CHANNELS_AND_CLOCK.md. The value 0.326 is a derived coefficient of the Euclidean counting action, not that length ratio or the duration of a step.

Write n = N₀, A = N₄₁, B = N₃₂, M = A+B. J.12 (13733–13788) gives the curvature-only action

    S_curv = −6 ln(2) n + 0.347502036108 A + 0.021363708074 B
           = −6 ln(2) n + 0.326138328034 A + 0.021363708074 M.

The paper's convention uses κ₄(A+B)+Δ(2A+B). The engine uses k4 M+Δ A. Thus k4 = κ₄+Δ in the same action. The curvature-only value is −0.304774619960+0.326138328034 = 0.021363708074 in engine coordinates. κ₀+6Δ = 2.20205311516 + 6×0.326138328034 = 6 ln 2 up to rounding. At fixed n and M the difference in curvature action per additional A in place of B is Δ. This is a coefficient identity, with no assumption that a one-piece exchange is legal.

The Rule 31 source C:/cdt_phase_test/engine_z/born.cpp, lines 562–571 and 632–641, uses

    S_run = −(κ₀+6Δ)n + Δ A + k4 M + 0.001(A−260000)².

H1 through H4 specify κ₀ = 2.20205311516 and Δ = 0.326138328034, with the capacity gate off. The k4 input starts at 0.923, and the feedback updates k4. The source SHA256 starts f5a4cb80, matching Rule 31. The feedback coefficient includes a separate volume control and cannot be identified with the curvature-only number. With k4 held at a common instantaneous value,

    S_run − S_curv = (k4−0.021363708074) M + 0.001(A−260000)²

up to rounded input coefficients. No change of meaning for 0.326 occurred. The previously studied equal-length unsliced model had Δ = 0 and a vertex factor of four. It is a separate branch.

* At fixed A, the explicit Δ A term cancels, but the vertex coefficient remains and the k4 term still weights B. Varying Δ at fixed κ₀, as in a phase scan, also changes the vertex coefficient. Holding κ₀+6Δ fixed instead is a different experiment.
* At fixed A and B both volume controls cancel from relative weights. Matching a complete measure still requires the same topology, admissible histories, clock period, symmetry division and boundary conventions.
* Merely deriving slices or evaluating each angle directly will not alter this action on the same histories. Changing the number of permitted histories, the volume measure or a genuine nonfactorized coupling could alter the ensemble. Each would require a stated reason.

## 3. Actual separation between volume conventions

J.9 and J.12 give the rotated volume at α = 7 as

    96 V_E/a⁴ = √53 A + √77 B.

The Lorentzian expression is √59 A + √91 B in the same units. Each B contributes 20.5% more rotated volume than each A. Neither M nor A alone equals V_E. For a volume fugacity λ in exp(−λV_E), the added coefficient of M is λa⁴√77/96 and that of A is λa⁴(√53−√77)/96. A volume term thus shifts the total coefficient seen in count coordinates if the physical volume is allowed to fluctuate. The curvature contribution stays 0.326138328034.

Holding physical volume exactly fixed is subtler still. Since √(77/53) is irrational, two integer count pairs have exactly equal V_E only if both counts coincide. An exact constraint fixes composition too. A finite window or a specified limiting procedure is needed to let the mixture fluctuate. For a finite window the remaining volume weight must be declared. O.5 cancels a common factor at exactly fixed primitive event count or volume. C.8 and J.11 do not identify the number of primitive renewals with a prescribed simplex count. The volume choice remains open.

## 4. A direct witness from already saved geometries

The following two rows in C:/cdt_phase_test/large_volume_2026-12-08/runs/{H1,H4}/profile.jsonl have exactly the same three counts. They were located by matching counts in the saved tails, without a selection on a phase statistic. The companion same_counts.py reads only the two identified records and their configurations.

| Run | Sweep | N₀ | N₄₁ | N₃₂ | Largest vertex order | Largest slice count |
|---|---:|---:|---:|---:|---:|---:|
| H1 | 1,201,118 | 40,698 | 259,996 | 330,606 | 10,962 | 15,218 |
| H4 | 1,350,330 | 40,698 | 259,996 | 330,606 | 15,767 | 15,494 |

The second largest vertex order is 43.8% higher. Both rows have identical angular action and identical geometric volume. Any common choice of count-only couplings gives an action difference of zero. This comparison holds at common coefficients, regardless of their separate historical feedback values. It says nothing about relative symmetry factors or how many geometries realize each shape. Changing couplings can still shift which count sectors dominate. Two rows do not diagnose an equilibrium phase.

## 5. Status of the larger runs

J.14 separates the 32k normalization test from start independence. The normalization criterion passed on one eligible primary chain. Start independence was undetermined. The 128k continuation failed stationarity and the width gate, without a decisive alternation result. The 260k study is a separate, larger test. The saved watcher file dated 25 December lists H1 through H4 paused near three quarters of the planned measurements. The December 23 brief reports disagreement among starts. Neither a final large-volume failure nor a resolution follows from these records. No new phase diagnostic or reading was applied.

For a new physical prediction the unresolved point is which histories carry distinct weights at the same coarse counts, or which histories are physically admissible. Q.11b's normalized patch contractions themselves equal one. The J.2 decoration is another measure and would need a separately justified attachment. Counting the same vacuum factor twice would be a change of theory.
