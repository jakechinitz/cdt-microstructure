# Torus shape detector • offline results

31 December 2026. **The instrument passed the static checks. The physical stiffness ratio remains unmeasured.** I used the three existing December L6H1 geometries plus exact mathematical controls. No simulation, queue entry, manuscript edit, production change or stiffness fit on a physical ensemble.

[Original derivation](DERIVATION.md) · [Draft marks](DRAFT.md) · [Offline plan](CHECK_PLAN.md) · [Transport comparison plan](DUAL_PLAN.md)

## Saved r = 3 histories

| Archived sweep | Old marker failures | Layers verified from geometry | N₀/N₄₁ | N₃₂/N₄₁ | Density gate |
|---:|---:|---:|---:|---:|---|
| 1,000 | 0/16 | 16/16 | 0.08428 | 1.65062 | Miss |
| 2,500 | 12/16 | 16/16 | 0.08927 | 1.57872 | Miss |
| 6,000 | 16/16 | 16/16 | 0.10932 | 1.48014 | Miss |
| Required | | all | 0.15878–0.16198 | 1.23925–1.28983 | Both |

The [archived rehearsal](<../../Graviton campaign 2026-12-10/chart_lifetime_evidence/L6H1_test_plan.json>) used one adapting 16-layer chain, at the current κ₀ and Δ. The [old marker log](<../../Graviton campaign 2026-12-10/chart_lifetime_evidence/L6H1_marker_health.txt>) reported many broken local charts. The October [v1](../../cdt_tt_protocol/production_v1/production_plan_8x3.json) and [v2](../../cdt_tt_protocol/production_v2/v2_plan_template.json) production plans used κ₀ = 2.0 and Δ = 0.4, so their histories cannot replace matched r = 3 data.

The new analysis reads the times and simplices without the stored point markers. It uses the December integer winding routines, removes the time winding using a spanning tree with an exact integer check, and restricts a single spatial basis to all slices. The three spatial periods were primitive on all 48 layers. The closure check includes triangles across the temporal seam. A single-layer basis twist was detected on all layers. Direct assembly with the October tetrahedron stiffness and the weighted edge formula agreed. Maximum relative solver residual was 1.62 × 10⁻¹⁵. Gauge shifts, a common integer shear and relabeling preserved squared adjacent shape distances to within 4.36 × 10⁻¹³ in the specified scaled error. Only 31–37 distinct cycle vectors at most were needed per slice in each snapshot. The new integer index code has no 40-vector shortcut.

## Do two measures of shape agree?

The first probe minimizes energy on vertices weighted by edge order. The second places one variable in every spatial tetrahedron, joins face neighbors with unit conductance and solves for the transport tensor. Three shared vertex lifts independently specify the same integer jump for each dual edge. Both probes use the same winding classes. They are two discretizations of transport on the same tori, so common bias is possible.

| Sweep | Median RMS log difference in shape | Maximum | Dual / vertex RMS step |
|---:|---:|---:|---:|
| 1,000 | 0.0090 | 0.0170 | 0.9771 |
| 2,500 | 0.0149 | 0.0240 | 0.9899 |
| 6,000 | 0.0339 | 0.0513 | 0.9735 |

No layer exceeded 0.10 and no RMS step comparison differed by 10%. The absolute shape mismatch rose with age in these three snapshots. Repeat at the required densities. Equal RMS step sizes alone do not demonstrate pointwise agreement of five velocities. The comparison does not measure gravity.

## What the standards establish

Ten periodic tilings tested the baseline, a scale change, two axial period changes and both directions of shear in each of three coordinate planes, with every tetrahedron regular. Their trace-free responses span five dimensions. Worst relative tensor error against the analytic transport metric was 1.49 × 10⁻¹⁴. The dual calculation on the six-state unit cell agreed to 1.23 × 10⁻¹⁴. The scale change had negligible trace-free response.

There is an important normalization trap. In the ordered regular-tetrahedron tiling the edge energy matrix per cube is \(10(I+\mathbf{1}\mathbf{1}^T)/(12\sqrt2)\), by summing all six orderings. For period columns B the reference is \(|\det B| B^{-1}D B^{-T}\). The diagonal steps privileged by that tiling give a factor of four between the extreme eigenvalues even in the nominally cubic reference. Its \(\det M/V\) is 1.15741. Equal coordinate side counts do not establish a physically isotropic cube. Use the measured metric as reference and count volume separately. These tests validate the transport observable and leave its absolute identification with a coarse gravitational metric on a disordered torus open.

## Estimator tests

Twenty-one exact covariance designs used periods 16, 24 and 40. For each period, the estimator recovered the inserted normalized ratios 0.5, 1, 2 in the presence of a volume restraint, a potential and modest cross coupling. The largest relative matrix error on those nine cases was below 4 × 10⁻¹³. Only the three matched cases met the point criteria. The tests also rejected unequal shape slopes averaging to the right answer, strong volume-shape mixing, a missing √2 for off-diagonal coordinates and an added fourth-order term. One fourth-order example at period 40 looked almost exactly like a ratio of 2 until the independent slope check failed.

This uses the exact input covariance of a known quadratic action. It does not test Monte Carlo equilibration, finite-sample bias, confidence coverage, frame tracking between samples or the full empirical fit. Each remains necessary before claiming gravity agreement. The signed bare ratio is −3/8. The positive effective magnitude 3/8 and normalized target 1 require the extra hypothesis in the [derivation](DERIVATION.md).

## Decision

Keep the 64k pair running. Nothing is scheduled. A future authorized test should begin with the unpinned 32k, 16-layer **density screen only** under the draft settings. A 40-layer torus at 32k has a combinatorial ceiling below the draft vertex-density band. The 16-layer screen might still fail. Avoid tuning local physics or selecting isolated frames to force it through. The new winding method can assess homogeneous shape. A passing result cannot establish gravitational waves.

## Evidence

[Winding audit](wind.py) · [1,000](audit_1000.json) · [2,500](audit_2500.json) · [6,000](audit_6000.json)  
[Reference tilings](standards.py) · [Data](standards.json)  
[Dual probe](dual.py) · [1,000](dual_1000.json) · [2,500](dual_2500.json) · [6,000](dual_6000.json)  
[Estimator](precision.py) · [Controls](precision.json)

For a separate analysis copy with the same relative directories, use Python -B on wind.py, standards.py, dual.py and precision.py in order. The scripts use the existing low-priority memory guard. They preserve the archived records and check existing outputs.
