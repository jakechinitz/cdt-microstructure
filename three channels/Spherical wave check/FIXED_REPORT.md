# Reading shear encoded by connections alone

31 December 2026 · r = 3 · diagnostic only

**One transverse shear pattern is readable with every edge length fixed.** The local curvature proxy reproduced a previously unseen irregular pattern on one 144,000-simplex web with 8.23% relative RMS error. The graph already encodes the pattern so strongly that a constant-deficit control recovered its shape too. This experiment establishes sensitivity to a prescribed shear. It gives no evidence yet for dynamical generation, masslessness, a pair of propagating modes or quantization.

[Calibration image](Fixed_readout.png) · [Earlier detector results](REPORT.md)

## 1. How noisy are the actual histories?

The earlier global spherical chart qualified on **0 of 24** saved slices. The two-ring direction check qualified at **1,016/1,024 (99.2%) only for ideal directional readings**. Neither result measures sensitivity to actual angle deficits. This follow-up uses a different, explicitly defined proxy.

For a triangular hinge h, let A be its area, δ the full angular deficit in radians and n the number of incident simplices. In the rotated Euclidean geometry form the unit bivector normal to h. Split it into time-space components e and spatial components m under the spatial dual. In an orthonormal frame set

$$B_{\sigma} = \frac{1}{V_\sigma}\sum_{h\subset \sigma}
  \frac{A_h \delta_h}{n_h}\,{\rm STF}(e_h m_h^T).$$

STF takes the symmetric trace-free part. This distributes the integrated Regge curvature over the incident pieces and projects onto a magnetic tensor. The total angular weight is conserved by the allocation. The allocation and choice of frame are detector assumptions. This is not the calibrated flat-space Jacobian of the earlier test.

Use the 1,024 previously selected centers in eight verified checkpoints from lineages 312558 and 332639. When averaging, unfold the adjacent pieces first and form B in the center's frame. Discard pieces with multiple shortest development paths. Weight by simplex volume. The reported σ is the square root of the mean of the five squared coefficients, equivalent to an RMS over isotropic projections. It includes real geometry and all background structure. It is not a statistical error bar.

| Reach from a center | Pooled σ | Range among eight snapshots |
|---|---:|---:|
| Center piece | 1.0570 | 1.010–1.113 |
| One crossing | 0.6127 | 0.593–0.631 |
| Two crossings | 0.4280 | 0.413–0.442 |

First estimate before constructing the signal, using unit response to a continuum wave with metric coefficient h and equal spatial and temporal wavelengths L in spatial edge units. The peak magnetic coefficient would be b = h(2π/L)²/2. For independent peak observations aligned in phase and orientation, the number for nominal signal to noise 3 is ceil((3σ/b)²).

| L | h = 0.01 | h = 0.10 | h = 0.30 |
|---:|---:|---:|---:|
| 8 | 173,314 | 1,734 | 193 |
| 16 | 2,773,023 | 27,731 | 3,082 |
| 32 | 44,368,367 | 443,684 | 49,299 |

These use two-crossing σ and ignore smoothing of the signal. They are scale estimates only. Even 1,024 independent aligned observations at h = 0.10 would require L around 7 or shorter under those assumptions, where a smooth approximation is questionable. Overlapping neighborhoods, correlations, unknown phase and the lack of a shared frame prevent treating 1,024 centers as 1,024 independent observations. Monte Carlo sweeps are not physical time.

## 2. How the fixed-length test works

Use periodic xyzt boxes with marked axes, Euclidean squared lengths 1 within a layer and 7 across it. The topology is a torus for calibration. The production slices are spherical. These constructed geometries were never drawn from the production weight.

Begin with 24 ordered paths per four-cube. When x and y are consecutive steps, the two orders for that pair triangulate the join of a square and the common remaining simplex. Switch their shared diagonal consistently at each xy square. This operation preserves the count of each allowed time type and all assigned lengths by type. Every constructed web was checked for paired facets, distinct simplices, full coordinate determinant magnitude one per piece and equal counts of the four time orientations. Total volume and volume per z,t bin are fixed. The integer coordinates specify connectivity and orientation, never the physical length of an edge.

On a fixed transverse leaf, both generators of each xy parallelogram have unit length. Its diagonal x+y or x−y also has unit length. Thus the scalar product is −1/2 or +1/2. With strip signs s_j depending on x but constant in y, a flat development has generators (√3/2,s_j/2) and (0,1). The periods measure a shear, at unchanged area. Read H = mean(s_j)/√2 from the actual diagonal edges. This is the off-diagonal coefficient of the period metric in the prescribed marker basis. It describes the intrinsic leaf, not an independently established four-dimensional continuum strain.

The curvature reader was given the web, time labels and marked axes. It received no input bit array. It uses the simplex time normal, projected z-gradient and an orthogonalized transverse frame. The detector averages the single-piece proxy by volume within each marked z,t bin. It does not use two-ring smoothing. The sign test targets a plus-shaped magnetic response to an xy metric shear. Rotating the axes by 45 degrees exchanges the patterns as an algebra check. Only one independent shear was injected.

## 3. Tests and limitations

The large input was proportional to sign(cos(2πz/L) cos(2πt/L)). The mixed variation is measured by ΔzΔt H on forward grid differences. The gain is the sine-sine coefficient of measured B plus divided by the sine-sine coefficient of that mixed difference, at cell centers. Grid periods here count z steps and time layers. They are different from the equal physical wavelengths in the noise table.

| Period L | Strong positive | Strong negative | Gain |
|---:|---:|---:|---:|
| 6 | 0.103045 | −0.103045 | 0.081972 |
| 10 | 0.037096 | −0.037096 | 0.081972 |
| 14 | 0.018927 | −0.018927 | 0.081972 |

The uniform, z-only and time-only controls gave mixed coefficients below 4 × 10⁻¹⁹. A mixed Fourier projection already suppresses single-variable inputs. The z-only web still had local structure. Leakage to the other transverse pattern was below numerical resolution. **Two other components, xz and yz, each appeared at about 38% of the intended amplitude.** There is substantial directional contamination outside the transverse plane. The sine-cosine, cosine-sine and cosine-cosine components at the fundamental were negligible in the strong examples.

For weaker inputs, use 20 strips and three y cells. Keep the period shear fixed while scrambling the order of strips at each leaf. In the paired experiment, use the same random rankings for both signs. The paired gain is from half the difference. One scramble per setting tests feasibility only.

| L | Mean sign magnitude | Paired scrambled gain | Departure from strong gain |
|---:|---:|---:|---:|
| 6 | 0.1 | 0.08208 | +0.14% |
| 6 | 0.2 | 0.08105 | −1.12% |
| 10 | 0.1 | 0.09108 | +11.11% |
| 10 | 0.2 | 0.08677 | +5.85% |

All four gains were inside the prewritten 20% tolerance. Scrambled zero-net-shear backgrounds reached about 1.5% and 10.9% of the respective weaker paired signals. The two-crossing noise table is optimistic for these raw bin measurements. If a noisy history contained the *same* weaker ordered pattern, the single-piece scatter 1.057 and observed peaks 0.01030 and 0.00371 would call for roughly 95,000 and 731,000 independent equal-weight peak readings respectively. A uniform-phase standing-wave fit has mean squared template 1/4, multiplying those counts by four. This comparison assumes comparable background response and coherent alignment. It does not predict the number of saved snapshots or physical wave amplitude.

## 4. Independent irregular input and the failure of specificity

A random five-level input on 100 z,t bins was held out from calibration. We fixed the strong gain before computing this result. The reader's plus component correlated 0.99669 with the expected mixed difference. The relative RMS error was 8.23%. Random vertex, simplex and within-simplex relabellings reproduced the answer to 10⁻¹⁰. The odd part obtained by reversing every diagonal agreed to 1.4 × 10⁻¹⁴ in relative norm. That exact cancellation points to a property of this construction.

Recompute the same readout after substituting one radian for every deficit while retaining incidence, areas and local frames. Its correlation was **0.99682**. The one-radian scale is arbitrary. To see why this matters, decompose the physical deficit δ = 2π − Σθ before the linear readout.

| Contribution | Projection onto the expected signal |
|---|---:|
| Constant 2π with actual incidence | +1.17154 |
| Negative sum of dihedral angles | −0.16710 |
| Full deficit | +1.00445 |

The arrangement of the pieces already reveals the pattern. The angle sum modifies its amplitude. This control is not an alternative physical weight. Correlation alone would make even the constant readout look successful. The test therefore cannot separate a geometric encoding from a dynamical spin-two effect.

## 5. What would advance the result

The useful next experiment is a response away from the imposed pattern. Prescribe a small signed boundary shear, keep an interior region free of programmed flips, and sample matched histories with the original weight. Require a reproducible response in disjoint interior neighborhoods away from direct contact with the source, compare with the incidence-only and scalar controls, and vary wavelength and separation. First establish a legal boundary construction and enough statistical power. No such run was started. A Euclidean response would still require mode, dispersion and real-time checks before a graviton claim.

## Files

NOISE_PLAN.md, FIXED_PLAN.md, STRIPES_PLAN.md and HOLDOUT_PLAN.md record the sequence. Each later question was chosen after the preceding results. Run noise.py, fixed.py, stripes.py, holdout.py and display_fixed.py in order in a separate copy with the original directory structure and dependencies described in [the earlier report](REPORT.md). The inputs are archived, source-hash checked 32k states. Outputs are noise.json, fixed.json, 20 stripe files, holdout.json and Fixed_readout.png. No production code, coupling, protocol, checkpoint or manuscript changed.
