# A working reference for expansion on a diamond network

26 December 2026. Classical model, periodic space, dimensionless units.

**What works.** A strongly distorted, expanding 3D metric relaxes toward local de Sitter curvature even when one direction initially contracts. We can enlarge the network repeatedly while evolving this metric. This gives a target for replacing the assumptions one by one.

**What drives it.** The model assumes classical Einstein evolution with a positive cosmological term and selects the expanding solution of the initial constraints. The evolution code never prescribes a scale factor or fits a time profile. A control with fixed resolution gives effectively the same expansion. Added sites supply numerical resolution. The causal claim that creating cells drives expansion remains open.

## How to run

Extract the kit with both sibling directories intact. In Adaptive diamond use Python 3.13 with the packages in requirements.txt. Leave assertions enabled. Each launch writes new timestamped folders. Use one invocation at a time. The first command runs the qualification checks, an oblique wave and a zero-vacuum control. The second and third launch the strong distortion at two resolutions. The fourth draws the latest complete strong run.

```
python -B demo.py
python -B demo.py stress
python -B demo.py fine
python -B figure.py
```

To repeat the wider matrix after the demo, run the commands below. Each tuple sets initial width, wave orientation (1 oblique, 0 axial), vacuum term, time step in thousandths and mean spacing trigger in thousandths (0 disables refinement). The angle checks require regenerated state files. The archive includes JSON measurements and omits the large final arrays, which remain beside the original runs on the PC.

```
python -B local.py test 15,0,3,10,67 19,1,3,5,56
python -B evolve.py 15,1,3,10,67 15,1,3,10,0 15,1,0,10,67 19,1,3,5,56 15,0,3,10,67
python -B angles.py
```

## What the simulation assumes

1. Begin with a periodic diamond graph with two sublattices and four reciprocal ports per site. The rest directions have equal lengths and mutual cosine −1/3. The graph is connected and each site has four distinct neighbours. The regular template already supplies dimension, topology and a smooth initial geometry.
2. Solve the initial conformal constraint on a skew periodic box of coordinate period 0.55. Add three transverse trace-free disturbances of amplitude scale 0.035. Choose the expanding branch. Set Λ = 3 so the reference rate √(Λ/3) is one. The zero control solves the constraints anew for Λ = 0.
3. Advance the metric, its normal velocity, lapse and shift with a classical vacuum solver and fourth-order Runge–Kutta. The inherited equations are in Native 3D/Moving web/frame.py. The main version places metric data at A sites. B sites route two-link walks. Each spatial derivative uses a centered eighth-order stencil reaching four such walks either way. A second implementation uses periodic spectral derivatives. The initial solve, the mean in the clock gauge and the refinement operation are global.
4. If mean physical pitch crosses the specified threshold, increase side width by four and resample the fields in Fourier space. This rebuilds a regular graph. It does not supply a local birth, reverse process, or measure over histories. Immediate restriction back to the old grid checks interpolation only.
5. For mild runs a test wave uses all links of both sublattices. It sees only the mean scale, has no backreaction, and is compared with the same continuum mode on that scale. No wave probe was run in the strong case. No graviton claim follows.

## Measurements

PLAN.md records the original test. The local stencil and the high-shear test are extensions. The diagnostic in Native 3D/metric.py combines orthonormal time, spatial and mixed curvature blocks relative to constant curvature Λ/3. Percentages below use the unit positive-vacuum reference. The RMS is volume weighted. The 1% tolerance concerns the local average of the three principal rates. Individual directional rates can lie further from one. Sampling is every 0.05 plus constraint checks across refinements.

For success the last four samples must have RMS curvature deviation below 5%, worst point below 10%, and local mean rates within 1%. Sampled constraint errors must stay below 0.001, lapse positive, shear reduced at the end, and a centered time differentiation check within 0.00001. The code requires positive vacuum for a positive-vacuum pass. Judge the zero control from its measured expansion.

| Run through 1.05 | Linear size ratio | Mean rate | Worst curvature deviation | Peak constraint error | Probe error |
|---|---:|---:|---:|---:|---:|
| Oblique, local 15 → 27 | 2.85783 | 1.000003 | 3.14% | 3.68e-6 | 2.78% |
| Oblique, local 19 → 31 | 2.85783 | 1.000003 | 3.14% | 5.67e-7 | 1.81% |
| Axial, local 15 → 27 | 2.85783 | 1.000004 | 2.82% | 2.03e-6 | 2.78% |
| Zero vacuum, local 15 | 1.02345 | 0.021557 | Different reference | 2.94e-5 | 4.79% |
| Oblique, spectral fixed 15 | 2.85783 | 1.000003 | 3.14% | 5.77e-7 | 3.29% |

The matched spectral adaptive and fixed runs agree in scale to better than 1e-12. The fine local oblique run reduced peak shear from 0.0844 to 0.00436. The probe has a finite discretization error. These are short deterministic runs. They test neither an arbitrary rough universe nor a closed-sphere volume profile.

## A harder starting point

Add diag(1.5, −1.5, 0) to the trace-free initial data, keeping the waves. The homogeneous calibration recovered the anisotropic analytic volume to a relative error of 6.8e-10. Both disturbed runs **failed at 1.05**. Even at that final instant the RMS curvature deviation was 5.048%. Both passed the same sustained checks by 1.50.

| Fine run, shear_20261226_110418 | Start | Time 1.50 |
|---|---:|---:|
| Principal rates across the grid | −0.238 to 2.878 | 0.977 to 1.020 |
| Mean expansion | 1.32306 | 1.000033 |
| Peak shear | 2.203 | 0.03184 |
| Peak curvature deviation | 213.64% | 1.673% |
| RMS curvature deviation | 200.49% | 1.310% |
| Physical volume ratio | 1 | 104.56 |
| Numerical sites | 13,718 | 265,302 |

The fine evolution took 203 seconds on this PC. Eight refinements changed instantaneous volume by at most 6.7e-16 fractionally. The largest immediate recovery error in state components was 1.92e-13. The maximum sampled constraint residual was 6.53e-6 or less. Recomputing final curvature with spectral derivatives changed the peak by under 2e-12. The coarse run ended at 118,638 sites with a peak deviation differing by under 5e-8. Both used step 0.01, so this pair primarily checks spatial resolution. The two derivative checks share the same underlying metric equations.

Two extra resolution cautions matter. The earlier maximum spacing goal of 0.10 was missed in the coarse strong run (0.115) and met in the fine run (0.0871 or less at samples). An angular energy check on a separate tetrahedral subdivision of the fine endpoint gave raw residual 0.001107 at width 32, above 0.001, and 0.000496 at width 48. The corresponding extrapolations were 0.0000326 and 0.00000650. See fineangles_20261226_110826. The zero-vacuum mild control also missed 0.001 in raw angular residual at width 32 (0.0176, extrapolated 0.000472). These extra checks cover selected states. The angular action did not drive this evolution.

## What to replace first

Freeze these measurements for comparison. Keep the classical equations and replace only the global resampling step with a local change to connectivity and field transfer. Compare the two on the same initial state. Check volume and constraint jumps, loss of probe coherence and convergence of curvature first. A viable replacement should also preserve the quiet zero-vacuum control. This isolates the cell rule before asking whether the paper's own action can replace the gravity equations.
