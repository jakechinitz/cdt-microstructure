# Five channels as a regulator test

27 December 2026. No H engine process launched. The existing four recovery lanes and their release condition remain untouched. This review uses the full manuscript, the C.8 calibration held fixed, the archived H implementation and two archived 80-layer starting geometries. The intended comparison was proposed in Ticks per layer/NOTE_CLAUDE.md, section D. The candidate was proposed after the results at one and three were known. The derived couplings use no phase or profile data.

## Decision

There is a concrete, numerically supported connected interface for five channels. It is reasonable to test sensitivity to that regulator. Five is not selected by renewal. The bare Newton scale remains fixed in this construction. The relative probabilities on a finite lattice change. There is no implication that the measured Newton ratio or phase must be identical at two different finite regulators.

Selecting the first value that passes would be a parameter search. The number of free curvature parameters in this family is smaller than in a two-dimensional scan, assuming one spatial channel, the common length rule, the connected patch prescription and vacuum normalization. Counting parameters alone does not establish fewer assumptions. The layered domain, topology, continuation, normalized code and volume prescription are still substantive. No general conclusion about an extended phase follows from failure at one size or one number.

## What is shared and what changes

The full paper (source hash in EDGE_RATIO.md) gives J.12 at lines 13714–13823 and Q.11b at 20116–20260. With the same one-channel spatial area and C.8 calibration, G0/a² = √3/(16 ln 2) = 0.156176319415459. The spatial step a and G0 therefore stay fixed. The magnitude of a time edge in units of a changes from √7 to √19. The ratio is a Euclidean mixed triangle channel count, with no requirement of five native ticks.

An integer r above one on this branch excludes one-time-edge triangles. At r = 2 the area would be nonintegral. At r ≥ 3 the triangle inequality already fails. Parity excludes even r in the stated four-port patch with no auxiliary exterior ports. Under the orientation, closed manifold, local cone and topology hypotheses in CHANNELS_AND_CLOCK.md, only layered pieces remain and a periodic clock follows. The period and topology are still inputs. At r = 1 one can choose layered or more general geometry. The limited evidence on those different ensembles does not prove that all equal-length models fail.

Set A = N41, B = N32, M = A+B, n = N0. For an identical labelled combinatorial history, the counting and 1/C conventions can stay the same within the layered branch. Let S41 and S32 denote the weighted dihedral sums divided by 2π. The curvature log weight is

    (2r ln 2) n + ln 2 [(1+r−S41) A + (2r−S32) B].

The H engine (engine_z/born.cpp, lines 562–571 and 632–641) uses log weight

    (κ0+6Δ)n − Δ A − k4 M − ε(A−target)².

With the J.12 angular amplitude, Δ = ln 2 [r−1−S32+S41]. The curvature contribution to engine k4 is ln 2 (S32−2r), equal to the paper's curvature κ4 plus Δ. The feedback value is a separate volume control. Numerical recomputation used 70-digit arithmetic and the inverse simplex Gram matrix for every angle. It reproduces the r = 3 coefficients within the printed precision.

| Quantity | r = 3 | r = 5 |
|---|---:|---:|
| α | 7 | 19 |
| κ0 | 2.20205311516 | 3.4215623928143537 |
| Δ | 0.326138328034 | 0.5849849021308499 |
| κ0+6Δ | 4.15888308336 | 6.931471805599453 |
| Paper curvature κ4 | −0.304774619960 | −0.5722180401130830 |
| Engine curvature k4 | 0.021363708074 | 0.01276686201776695 |

At identical A and B, an additional vertex contributes a factor of 64 at three and 1,024 at five. The ratio changes sixteenfold per unit difference in n if such histories are compared. This is a coefficient identity. It does not predict whether the largest vertex shrinks. At exactly fixed A the separate Δ A term is constant. At equal n,A,B all such weights remain exactly degenerate, including the two orders of temporal sewing in TEMPORAL_RESULT.md. In particular a larger Δ supplies no direct preference for the smoother of those two orders. It can change the distribution through counts and entropy.

At fixed a, the rotated volumes of 41 and 32 pieces increase by factors 1.67670 and 1.69415 respectively. Even the relative four-volume of the two types changes. Fixing A and using the same feedback procedure replicates a count convention. It does not match physical four-volume. A physical-volume fugacity would in general shift both coefficients of M and A. A claim of regulator independence would require a scale-matched sequence and control over cutoff effects.

## Connected realization beyond parity

I used the published primitive spin-three singlets, the same 13-dimensional paired subspace from block_map.npz and the same singlet sewing convention as the Q.11b cycle. The following external face pairs specify each consecutive primitive cell around a cycle. Two other ports connect it to its predecessor and successor. Pair consecutive cells from the beginning of each list.

* 3+1 interface, eight cells: 01 23 12 13 23 12 23 13. External counts (1,5,5,5), maximal spins (3,15,15,15).
* 2+2 interface, ten cells: 01 02 12 13 23 03 12 01 03 23. External counts (5,5,5,5), maximal spins (15,15,15,15).

The dimensions of the invariant targets are 7 and 31 by matching the two pair spin ranges. Coherent evaluation of 4,096 sampled columns of each contraction reached those upper bounds. Smallest required singular value divided by largest was 0.320 and 0.092 respectively. Sixteen held-out evaluations per map gave maximum relative row-space residual below 3 × 10⁻¹⁵. The reference r = 3 cycle gave 19 as expected. The first unconditioned probe for unequal spins was numerically unstable, producing apparent rank above the known dimension and holdout error 0.0095. I switched to area-balanced closed normals for that interface and reran all three. No geometry-run data entered the selection.

Full row rank of even a column subset supports surjectivity of the full map. On that condition Q.11b Gram normalization gives an isometry and the common vacuum contraction of one. This is a numerical rank witness for a new choice of connected patches. It does not supply a proof in exact arithmetic, actual normalized full tensors, a triangulated fine ball, or a unique microscopic dynamics.

## Pilot preparation and limits

r5_staged contains two separate 800-sweep templates, no launcher and no long schedule. C40 and C15 were checked against the signed-off input file hashes in the archived H amendment. cdt4z.exe and measure.py match the archived manifest. Every spatial tetrahedron in each seed has two owners with tips in opposite adjacent intervals. Every spatial triangle has two tetrahedral owners. The mod-two spatial first-Betti-number consistency check passed in all 160 layers. This is a necessary topology check only.

| Archived seed | N41 | Total pieces | H central alternation q | Largest order fraction |
|---|---:|---:|---:|---:|
| C40 | 64,000 | 143,820 | 0.00338 | 0.0243 |
| C15 | 63,946 | 143,262 | 0.12002 | 0.0423 |

Use fresh separate working directories if the pilots are later authorized to run. The settings use the H engine's feedback, ε = 0.001, gate off, 80 layers, target N41 = 64,000 and reseeding. I chose initial k4 = 0.923 + [κ0(5)−κ0(3)]/6 = 1.126251546276258. A (2,8) insertion adds one vertex and six A, so this preserves its initial action increment compared with the old H start. It is neither a measured critical value nor a fitted phase choice.

An offline check of the elementary (2,8) proposal on both seeds found 32,000 and 31,973 eligible spatial bases. At the initial setting the conditional Metropolis coin accepts with probability one for that move before final filters. The conditional coin for a valid addition of two B pieces is about 0.105. Basic motion is available. This does not test equilibration or the low-coherence row mentioned in J.1 line 13221. The old row was a finite scan at other settings. An actual short pilot at the new point remains pending. The user set a four-run ceiling and all four lanes are active. Nothing was queued behind their release gate.

For a pilot record actual attempts, accepts, k4, pin residual, topology checks, N32/N41 and profiles by start. A short test can expose immediate failures. It cannot clear the phase, certify the claimed 3–4 day estimate or measure de Sitter scaling. In particular:

* A width exponent needs several sizes at the same r. One pair at 64k cannot measure it.
* Section D specifies L ≤ 0.135 without a formula or time window there. The H metric q in the table is the archived central-window statistic. Do not silently substitute it for L.
* The registered J.14 estimator, 0.076503 s̃0^(4/3)/k1, has no explicit r in the spatial-volume convention. Its measured inputs can change. At three the 1.064 result was the sole eligible 32k primary run. The reported 64k A5 check was 0.893. The prior comparison band 0.80–1.25 concerns the central ratio under eligibility checks. This is not the interacting matter response.

Reproduce offline with r5_dictionary.py, r5_interfaces.py, prepare5.py and odds5.py. Read r5_numbers.json, interfaces.json and r5_staged for the numerical outputs.
