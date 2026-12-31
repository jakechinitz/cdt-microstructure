# Polarization calibration on populated spherical histories

31 December 2026 • archived r = 3, N₄₁ ≈ 32,000 • two lineages

**The spatial detector responds to each prescribed pattern. Neither channel passed all the selectivity requirements.** A response to a known pair is materially easier to obtain than identifying a single distortion. The first detector on these histories attempted a global map and qualified on 0/24 slices. The subsequent 99.2% result concerned ideal directional observations only. The present test uses real spherical triangulations and legal fixed-length edits.

[Response diagram](Calibration.svg) · [Procedure and rerun instructions](METHOD.md) · [Predeclared gates](PLAN.md) · [Scores](scores.json)

## Source integrity

Use the two 110k snapshots for calibration and the 140k, 170k and 200k snapshots from both parents for checking. These are six later observations from two chains. The 64k chains were left running. All edits were on copies, with the geometry engine, gravitational couplings, edge lengths, topology, volume and per-layer piece counts unchanged. No equilibrium claim follows for a deliberately edited sample.

The eight snapshots provide 419 disjoint disk placements, 45–66 per snapshot. The native full audit and reverse checks passed. The time-zero veto leaves one unedited layer in parent 332639 at 140k and 200k. Both remain in the sample. A sign bug in the original file labels was caught in development. The sign check verified every one of 6,704 disk choices directly on the archived copied edges. The [orientation correction](CONVENTION.md) and literal file-label scores are retained.

Intrinsic local geometry supports both signed drives. Projecting the actual shortened diagonal in the closest local orthogonal material frame gave mean direct components of 0.573 and 0.611 on a scale with maximum 1. Mean absolute unintended components were 0.041 and 0.028. Two patches with singular reference frames contributed zero in this secondary check. The horizontal axes are local marks. This construction cannot establish globally transverse, divergence-free eigenmodes on the three-sphere.

## Spatial response

The registered gate requires at least five correct signs per six held-out cases. Each mean absolute unwanted response must also be below one third of the mean direct signal. The ratio in the first leakage column is the unintended output in response to each designated drive. The trace and sham columns use that row's output when given the nuisance drive. Leakage is averaged in magnitude to avoid accidental cancellation.

| Input | Correct signs | Other component | Trace drive | Random drive | Verdict |
|---|---:|---:|---:|---:|---|
| Plus | 6/6 | 22.8% | **43.8%** | 31.4% | Misses trace limit |
| Cross | 6/6 | **43.7%** | 25.7% | 33.0% | Misses component limit |

Mean signed spatial responses in thousandths of the original probe energy were 0.945 and 0.836 for plus and cross on parent 312558, and 0.752 and 0.493 on 332639. The unweighted edge control reproduced the correct sign on 6/6 for both and failed the same two gates. The source's harmonic extension uses that unweighted graph and the readout shares the X,Y loads. Recovery alone would be insufficient to attribute a response to curvature.

In the additional [identification test](SINGLE.md) the spatial reader got both type and sign right on 12/24 single signed inputs using the corresponding unedited reference. It mistook 2/12 trace controls and 0/12 random controls for shear. Comparing complementary copies improved identification to 16/24 with no control falsely called shear. The two signs of a pair are dependent. The six checks of direction above always ask for a particular component, whereas this task asks which component and sign were present without supplying either. See [classification counts](identification.json).

## Four-dimensional response

The first spatial template was ineffective. Every cos(Z) multiplier stayed positive, so no selected diagonal changed compared with the time-only template. The uncorrected files remain in scores.json and provide no additional evidence. The [spatial phase repair](SPATIAL.md) shifts the phase by a quarter cycle without changing any gradient or move. Each of the eight groups now includes both signs of the spatial multiplier. The same six later examples are reused, making this check exploratory. The four-dimensional readout compares the forward and backward sides of each spatial tetrahedron in the area-weighted magnetic curvature proxy.

| Corrected spatial modulation | Plus signs correct | Cross signs correct |
|---|---:|---:|
| Magnetic curvature, primary | 3/6 | 4/6 |
| Unit deficits, primary | 2/6 | 4/6 |
| Magnetic curvature, alternate time template | 3/6 | 3/6 |

Both channels failed. Even the sign of the average primary response depended on which parent supplied the snapshots. In thousandths of proxy units, the direct plus and cross coefficients were +0.341 and −0.064 on 312558 and −0.348 and +0.225 on 332639. Across 48 paired transverse readings (six holdouts, four drives and two components) the full and unit-deficit responses correlate at 0.994. These correlated measurements are descriptive. The detector reads mostly information already present in incidence. The angle-only remainder also failed the leakage requirements.

The spatially modulated patterns use different sets of local marks at successive layers. They encode a prescribed change of spatial shear without solving a wave equation or enforcing frame transport. Consequently failure of the magnetic proxy cannot distinguish an inadequate detector from a source without the required magnetic signature. The spatial and magnetic experiments use different sources and sensitivities. A useful next check is an independently calculated mixed space-time derivative for one coherent transported packet before trying to read it in a free web. No extra simulation is warranted from this result alone.

## Artifacts

[Repaired code](phased.py) · [Repaired scores](phase_scores.json) · [Source audit](realized.json) · [Graph cross-check](independent.py) · [Chart](Calibration.svg)

The original score manifest reflects the files in place at first scoring. For a fresh replay use a new result location to preserve those records. After the original tests, phased.py makes the 64 exploratory repairs in memory and saves compact measurements, masks, and connectivity digests. Then use phase_score.py and display.py. The corrected plot uses raw thousandths so it does not inflate the curvature observations by dividing by a tiny calibration coefficient. All analysis jobs have ended.
