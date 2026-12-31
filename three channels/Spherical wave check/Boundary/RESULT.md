# Can one stretched slice induce shear two layers away?

31 December 2026 · r = 3 · completed short pilot · **inconclusive**

The free interior still tracked its starting shear after 1,500 sweeps. The estimated boundary contrast was much smaller than the difference between starts and smaller than the neutral-control offset. All six trajectories missed the turnover and volume criteria. No inference of wave propagation or absence of waves is supported.

![Signed response at two layers](response.png)

## Primary comparison

Hold t = 0 fixed, use the same ordinary weight inside, cross three boundary shapes with two interior starts and measure a spatial Fourier component using the torus winding coordinates. These are six separate small manufactured histories. The 64k production pair uses a different topology and remains independent. Normalize by the signed boundary half-difference. Sweeps index sampling progress. Each physical separation is measured within one snapshot.

| Starting interior | Negative boundary | Neutral boundary | Positive boundary | Half-difference, positive minus negative |
|---|---:|---:|---:|---:|
| Negative | −0.310 | −0.408 | −0.284 | +0.013 |
| Positive | +0.241 | +0.171 | +0.285 | +0.022 |

Last five checkpoints, two steps from the boundary, real projection averaged over both directions. The boundary estimate averaged over the two starts was +0.0176. The starting-interior half-difference averaged over the three boundary conditions was +0.2831, about 16 times as large. The neutral mean minus the midpoint of the signed pair was −0.1018. Earlier the boundary estimate was +0.0311. A small same-sign effect in two starts cannot overcome either confound. These are descriptive contrasts with one chain per condition.

| Distance | Late real boundary | Late real start | Late imaginary boundary | Late imaginary start |
|---:|---:|---:|---:|---:|
| 1 | +0.0240 | +0.4715 | −0.0272 | −0.1753 |
| 2 | +0.0176 | +0.2831 | +0.0330 | −0.3929 |
| 3 | +0.0004 | +0.0275 | +0.0039 | −0.4744 |

Imaginary values take the direction-antisymmetric part. At distance 3 the two routes reach the same layer. The small real value is consistent with phase cancellation. The imaginary reading still remembers the start. Minimum one-step phase coherence at distance 2 was 0.617, with centroid nonuniformity at most 0.059 over the last five samples. Coordinate gauge and index changes affected endpoint readings by less than 10⁻¹⁵. This test uses an intrinsic spatial readout. The prior global spherical chart worked on 0/24 slices and the earlier 99.2% described ideal local directions only.

## Did the sampler forget its start?

| Boundary, interior | Mean late N₄₁ | Original free tetrahedra retained at end | Original diagonals left of 360 | Direct flips possible at sweep 100 → 1,500 |
|---|---:|---:|---:|---:|
| +, − | 5,457.6 | 69.8% | 308 | 7 → 4 |
| −, + | 5,459.6 | 70.2% | 325 | 12 → 2 |
| 0, − | 5,451.6 | 73.0% | 326 | 11 → 6 |
| 0, + | 5,466.0 | 71.1% | 312 | 12 → 1 |
| −, − | 5,458.0 | 72.4% | 325 | 5 → 0 |
| +, + | 5,471.6 | 71.6% | 322 | 11 → 1 |

Every original free vertex survived. Between 94.8% and 95.6% of original spatial edges survived, averaged over free layers by trajectory. All six last-window means exceeded the target 5,184 by 5.2–5.5%, outside the 2% limit. The inherited volume setting was unsuitable for this small pinned torus. The desired turnover was over 90% per free layer. All frames were integrity checked. The production run was not used for this assessment.

All 360 marked free diagonals admitted a simultaneous change at fixed action on the starting grids. This was checked against fresh construction with every free bit reversed. Direct moves on copies were checked for reversibility and topology. Only 5–12 marked squares still met the sufficient criterion after 100 sweeps. This neither excludes other paths nor establishes an equilibrium barrier. Simply adding this one proposal late would have few chances to act. The same-count subfamily alone gives no transfer bias between marked squares. See [method and argument](METHOD.md).

## Decision

Stop the short test here. The results do not justify a wave search using the present initialization. The next inexpensive check is to prepare interiors with no prescribed coherent mode using independent randomized free diagonals before the ordinary sampler starts. Use independent backgrounds as well as paired opposites. Calibrate the volume setting on that ensemble from volume alone. Require the same volume and turnover criteria and opposed-start recovery before scoring any source. A neutral start by itself can hide slow mixing. If the initial graph still dominates, switch to equilibrated backgrounds or a validated nonlocal sampler before increasing size. Even a successful Euclidean response would still need additional polarizations, wavelength dependence and a propagation test.

[Pilot rules](PILOT.md) · [Scoring](SCORING.md) · [Data](scores.json) · [Move diagnostic](DIAGONAL_CHECK.md)
