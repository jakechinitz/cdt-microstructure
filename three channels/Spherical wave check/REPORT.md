# Can we measure gravitational waves on the spherical webs?

31 December 2026 · r = 3 · exploratory instrument tests · no changes to production

**We recovered planted plus and cross patterns from actual deficit angles on two manufactured lattices. The live histories keep edge lengths fixed, and that last calibration has yet to be done for changes of connectivity. There is no detection of waves in the sampled universes.**

## What worked

| Question | Evidence | Reading |
|---|---|---|
| Can we use one round coordinate system on each spatial slice? | 0 of 24 charts passed | Stop this route on these data |
| Does one spacetime simplex offer enough angular directions? | 0 of 101,698 centers passed | No |
| Does including its five neighbors suffice? | 71,344 of 101,698 passed | 70.2%, short of the 90% target |
| Do two crossings to neighboring pieces suffice? | 1,016 of 1,024 sampled centers passed, 126–128 of 128 in each checkpoint | Yes for ideal directional data |
| Do actual angles carry both injected wave shapes? | Worst error 4.20% at the shortest test wavelength and 0.067% at the longest | Yes on two variable-length test lattices |
| Do r = 3 webs generate propagating tensor modes? | No calibrated response to fixed-length changes of links yet | Open |

The full paper's H.10 gives the conditional tensor argument under its metric and action hypotheses. J.10 identifies the loss of continuous spatial shape fluctuations in a frozen-area linearization. J.11 estimates gravity from volume fluctuations. A measurement of propagation requires independent, directional information. The December torus campaign used a different spatial topology. Its marks and all current run protocols remain unchanged.

## The angle measurement

The magnetic part of the Weyl tensor is a useful target. Around a homogeneous isotropic background it vanishes for a linear scalar perturbation and responds to waves. See [Gauge-Invariant Scalar-Induced Gravitational Waves from Physical Observables](https://arxiv.org/abs/2309.14624) for the continuum motivation. Vector modes and nonlinear structure can also contribute. A measured magnetic tensor by itself would not establish a gravitational wave.

Work in the locally rotated Euclidean geometry. Split a bivector into its three time-space components e and three spatial components m under the spatial Hodge dual. For a normal plane the ideal sectional reading is

$$K=e^T Ue + m^T Vm + 2e^T (A+B)m.$$

Here U and V are symmetric 3 by 3 matrices, A is antisymmetric and B is symmetric trace-free. The identity part of the mixed block drops out by the algebraic Bianchi identity. B is the five-component magnetic target up to sign convention. The other 15 coefficients are fitted freely. For a direction fixed in advance, two transverse templates test plus and cross. Recovering five components does not count propagating polarizations.

On each saved web, set spatial squared lengths to 1 and the rotated mixed squared lengths to 7. Develop neighboring simplices by placing the opposite vertex across the shared tetrahedron using its distances to that face. Use the central simplex's time normal. Omit any triangle with multiple shortest developments. This removes duplicate records and avoids a choice of transport path for tied hinges. It cannot remove general path dependence in a curved neighborhood.

Fit a single constant curvature tensor over the neighborhood. Project the target columns orthogonally off the nuisance columns. A pass needs rank five above 10⁻⁹ and condition number at most 10. Among the same 1,024 random centers the one-crossing check passed at 697, the two-crossing check at 1,016. One of the latter 1,024 lacked full rank and seven more exceeded the conditioning limit. The passes used a median 69 directions with median condition 1.68. Their worst synthetic coefficient error was below 7 × 10⁻¹⁴. Centers overlap and snapshots share lineages. These counts describe resolution, not statistically independent universes.

**A danger exposed by the controls.** The normal plane of a triangle alone does not determine the response of a deficit angle to curvature. On the two flat oblique controls, ideal directional data had 20 independent columns. Multiplying each ideal row by its actual deficit response to isotropic curvature left only 10 independent columns, all spanned by nuisance terms. Inverting the remaining roundoff produces nonsense. The initial angles.json retains those invalid debug values under “plane”. Discard every inferred amplitude for that branch. The separate check_angles.json reports the absolute ranks before inversion. The full angle Jacobian had rank 20 in each case, including all five magnetic directions.

## Does that full calibration work on a signal it did not fit?

Tile flat four-space with the 24 ordered simplices of each lattice cube. Unit basis vectors have pairwise inner products −0.10 or −0.20, with their sum defining the time direction. Use 100 triangular hinges around one center and complete their incident stars. Unperturbed deficits were below 2 × 10⁻¹⁵ radians. Compute the response matrix J by the normal-coordinate first variation of each squared distance, with positive curvature shortening distances,

$$\delta s_{ij}=-R(x_i,x_j,x_i,x_j)/3,\qquad
J_{hI}=-\sum_{\sigma\supset h}\partial_I\theta_{\sigma h}.$$

This is a calibration on a known flat background. The two test shapes were calibrated separately using their own geometry. Project out the 15 unwanted columns of J and solve for B. The noise condition numbers of this projected system were 1.18 and 1.14. The independent input uses the exact first-order integrated strain along each straight edge for a metric perturbation with phase k(t−z). Test a unit plus pattern, a unit cross pattern and a conformal modulation. The phase is prescribed. It does not represent a dynamical solution inferred from the Euclidean lattice.

For an edge d, the injected squared-length change is the edge integral of dᵀ h d. At the center the transverse target, in the convention above, is (k²/2) h Z with Z representing the cross product by the propagation direction. The conformal target is zero. Errors below are Frobenius norms after dividing by k²/2, expressed as percentages of unit tensor strength. The last column adds a second spatial direction as a post-plan check.

| k | Worst on lattice 1 | Worst on lattice 2 | Worst across both directions and lattices |
|---:|---:|---:|---:|
| 0.40 | 4.197% | 2.702% | 4.530% |
| 0.20 | 1.067% | 0.683% | 1.153% |
| 0.10 | 0.268% | 0.171% | 0.289% |
| 0.05 | 0.067% | 0.043% | 0.072% |

Doubling the wavelength reduced error by about four over this range. A second implementation recomputed dihedral angles by projecting the two opposite apex rays off the hinge, then differenced the two perturbed deficits at amplitudes ±10⁻⁵. It also integrated each edge using the sine antiderivative and solved for all 20 components together. The largest difference from the analytic derivative in normalized magnetic units was below 4.7 × 10⁻⁸. Both implementations share the mesh and calibration model.

## Why the global detector stopped

The two original 32k lineages 312558 and 332639 supplied four verified checkpoints each, at measurement sweeps 110,000, 140,000, 170,000 and 200,000. Each supplied the largest spatial slice and its two neighbors. The local curvature tests use the two spacetime slabs between them. Monte Carlo sweeps index samples. Physical lag must use different layers within one history.

Map the first four nonconstant scalar modes of the regular-tetrahedron stiffness and lumped mass system radially onto the unit three-sphere. The two invariant orthonormal frames of the round sphere give two sets of five trace-free symmetric tensor patterns. Their divergence vanishes by antisymmetry of the frame connection. These ten lowest harmonic coefficients encode spatial patterns. For harmonic background see [Lindblom, Taylor and Zhang](https://arxiv.org/abs/1709.08020) and [Allen](https://arxiv.org/abs/gr-qc/9411023).

For an edge of angular length θ and unit tangent components a in either frame, a strain Q produces log chord response (θ/2) cot(θ/2) aᵀ Q a. Remove arbitrary tangent shifts and one scalar per vertex. This is a conservative detector choice. It may remove physical information. The round 600-cell recovered all ten planted coefficients to 5.7 × 10⁻¹¹ absolute error, rejected coordinate and scale changes, and passed a reflected-frame check. A shuffled correspondence failed as intended.

The actual maps folded over themselves. Excluding numerically singular tetrahedra, the signed coverage estimates were zero on 23 of 24 slices. The median minority orientation was 45.8% against a 5% limit. This is a defect of the map. There is no conclusion about the topology of the input. The condition number was 21.95 at the median against a 1.5 limit. Only 7 of 16 transfers passed all alignment checks. Zero of eight triplets qualified, so no native lag or wave power was extracted.

One prewritten sensitivity cutoff was flawed. Subdividing a tetrahedron at its center adds four edges along with four new adjustable parameters. If the local four by four block is invertible, the new rows can be fitted exactly while leaving the old fit unchanged. The unnormalized projected response is then invariant with the old coordinates held fixed. Adding 320 vertices to the round control reduced response per square root of edge count to √(720/2000) = 0.60, below the 0.80 cutoff, despite conserving the total response. That cutoff should be retired for future detectors. The mapping problem survives independently.

On analysis copies, recursively undoing eligible degree-four insertions removed a median 61% of vertices. The restricted original chart preserved raw singular values to within 1.1 × 10⁻¹⁴ of the largest. Recomputing the map on the remaining cores still gave zero usable charts and median minority orientation 45.2%. Both subdivided controls returned to the round reference. This procedure changes the representation used for diagnosis only.

## The decisive next test

Hold all allowed lengths fixed. Construct two ensembles with a known small opposite transverse shear encoded in boundary connectivity, plus a volume-only control. Independently quantify the boundary strain from intrinsic distances or diffusion. Test whether coarse combinations of interior deficit angles reverse sign with the shear, vanish for the scalar control and transfer to new locations without refitting. First check that such a pair of legal boundary constructions exists. Refuse a wave interpretation if the imposed deformation can only be identified by the same estimator used to read it.

After a fixed-length calibration, look for tensor correlations across disjoint neighborhoods at multiple physical separations and wavelengths, with a control for vector contamination and a second size. Establishing massless propagation, the number of modes, a comparison with light and the normalization of tensor gravity would each require further evidence. No new chain or source was launched here.

## Reproduction

The original criteria are in PLAN.md. Follow-ups in order are SUBDIVISION_PLAN.md, CORE_PLAN.md, CURVATURE_PLAN.md, TWO_PLAN.md and ANGLE_PLAN.md. Each follow-up followed inspection of its predecessor. In CORE_PLAN.md the shorthand “H slices” refers to the 24 slices in this check. The 260k H archive was never used.

On the original Windows machine use Python with NumPy, SciPy and psutil. The scripts use the adjacent H spectral dimension resource guard and the archived ordinary3_Grown32k01/measurement data. In a separate output copy with the same directory layout run controls.py, audit.py, subdivide.py, core.py, curvature.py, two.py, summary.py, angles.py and check_angles.py in order. The scripts preserve existing results and may reject byte differences when rerun. See results.csv for all eight checkpoints, two.json for individual local fits, angles.json for the original control log and check_angles.json for the direct check. The production simulations, marks and manuscripts are untouched.
