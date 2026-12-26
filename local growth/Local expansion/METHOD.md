# Equations and checks for local expansion

26 December 2026. See [initial test](PLAN.md), [resolution follow-up](FOLLOW.md), [matching test](CORRECTION.md), [acceleration](POLYNOMIAL.md) and [second generation](REPEAT.md). Scripts write new timestamped directories. All runs here are classical. They do not evaluate complex amplitudes over histories.

## Effective action and scope

Assume a spatial reference chart with metric scaled isotropically by a(x,t)², normal proper time, zero shift, periodic boundaries and a supplied cosmological term Λ. Freeze these restrictions before variation. In a Cartesian reference frame set χ = √a and u = χ³. The three-curvature is −8 Δχ/χ⁵. Integrating half of the curvature density by parts gives +4 |∇χ|², and −3 a ȧ² becomes −4 u̇²/3. This extends the homogeneous kinetic and volume terms used in Claude's Long lead-in by keeping the intrinsic curvature of the restricted metric. The projective quantum sum, timing entropy and three propagation delays in that calculation are absent here. No delayed birth kernel or retarded gravity is derived.

On a given graph let M be the diagonal of comoving quadrature masses m_i, and define the positive operator

    (L x)_i = 4(n/B)² Σ_j w_ij (x_i − x_j) / m_i.

B = 3 is the coordinate period in the primitive diamond basis, n the current parent width. Reciprocal weights make ML symmetric. Use the reduced action

    S = ∫ dt [−(4/3) u̇ᵀM u̇ + 4 χᵀMLχ − Λ uᵀM u].

Its variation gives

    u̇ = v,      v̇_i = 3Λ u_i/4 − (Lχ)_i / χ_i²,      H_i = 2 v_i/(3 u_i).

This force has no supplied H, mean scale, end size or local attraction toward a fitted target. The flat homogeneous limit already carries a built-in growth scale. For Λ > 0 the independent solution is u(t) = u(0) cosh(bt) + v(0) sinh(bt)/b with b² = 3Λ/4. Wherever the growing coefficient is positive, H approaches 2b/3 = √(Λ/3) even without links. At Λ = 0, u is linear in the uncoupled case. Agreement in H alone provides a weak test. On a fixed graph the conserved reduced energy is the kinetic term minus both position terms in S. It is reported per unit reference volume. Remeshing changes it discretely.

A passive scalar q has p = u² q̇ and

    ṗ_i = 4(n/B)² Σ_j w_ij [(a_i + a_j)/2] (q_j − q_i) / m_i.

This is the spatial flux form from a scalar with gradient energy proportional to a. It has no backreaction. The time integrator applies symmetric half kicks, drifts u exactly at fixed v, and advances q using u at the middle of each drift. The probe starts as a travelling cosine with primitive mode (1,−1,0). Its initial frequency is 2π times the norm of the reciprocal mode over B. A separate pseudospectral solver evaluates the same continuum system in the oblique periodic frame, using 2 div(a grad q) = Δ(aq) + aΔq − qΔa. Its reference is used only for reading errors. Wave error is relative proper-volume RMS at the actual relaxed positions. A common chart and time integrator are limitations. Pilot widths 9 and 15 use 17³ comparison samples, subsequent comparisons use 21³. Controls compare 21³ to 27³ at half the time step. Samples are recorded after checks at 0, every quarter from 0.5 through 2 and whole times thereafter.

## Initial and boundary data

Start with a = 1 everywhere. Let x,y,z be phases in the primitive chart and

    f = [sin(x+.16) + .75 cos(y−.33) + .55 sin(z+.61) + .32 cos(x+y−z)]/2.62.

Main starts have H_i = .85 + .70 f, independent of Λ. Fast starts use 2 + .70 f. Rest starts have zero velocity. The positive branch is favoured by the initialization. Contracting data have no guarantee. Thresholds are independent uniform variates from .34 to 1.03 in log scale. Each quarter-time check uses the average log scale of the two parent anchors. Every newly eligible pair is released together. A nonempty release changes the graph and applies the visible filter to all sites. This entails a global schedule and knowledge that a release occurred. It is not a fully asynchronous microscopic model.

Full Einstein constraints are diagnostics. In this ansatz K^i_j = H δ^i_j, so the vacuum momentum constraint demands ∂_i H = 0. The energy constraint demands R/2 + 3H² − Λ = 0. Independent initial expansion on a flat slice violates both in general. A homogeneous rest start with positive Λ violates the latter. With a flat initial slice and the full vacuum constraints, this ansatz would already fix |H| to the target. Results starting elsewhere are solutions of the reduced variation only. Allowing shear, additional matter or different slicing could change the test. No constraint projection or damping was used.

Diagnostics use proper volume m_i u_i², effective length (Σm_i u_i² / Σm_i)^(1/3), H scatter, log a scatter, RMS R = RMS of 8 Lχ / χ⁵, RMS energy residual and RMS of twice the physical gradient of H. Spatial curvature is an intrinsic slice quantity. These diagnostics do not test every component of four-curvature. The unsigned sum of jumps measures changes at the releases, separately from drift during the intervals.

## How the web changes

Reuse the 54-child split and the frozen table of link weights fitted earlier to the identity long-wave response. Each site still has four links. Each child has 1/27 of its parent's quadrature mass. Sum of comoving masses is preserved. Every new site can evolve independently. Use the degree-31 visible transfer on u,v,q,p separately. This projects a local reversible circuit with retained records in the previous study. The records are not materialized here. A metric-dependent release decision and the optional classical correction have no such isometry proof. The runs were evaluated in double precision with a shared time grid. No new 1,050-round budget claim is made.

The classical correction copies Lχ and Lv from incoming owners. It starts from the transferred χ and v. In units with 4(n/B)² removed, call the positive new operator D and the copied source b. For each of the two fields seek Dx close to b. The first attempt takes 32 explicit steps x ← x + (b−Dx)/160. The accelerated version uses x₁ = x₀ + 2(b−Dx₀)/198, then x_{k+1} = 2[x_k + 2(b−Dx_k)/198] − x_{k−1}. Average x₀ with weight 1/33 and x_k with weight 2(33−k)/33² for k = 1 through 32. This produces the bounded residual polynomial in [the follow-up](POLYNOMIAL.md). The old spectral upper bound 198 is for D. This correction is an extra interpolation assumption, with no Λ or desired expansion rate in it. The force uses χ⁻² as well, so matching the source alone is approximate. It costs two extra source computations and 32 further neighbour exchanges per corrected field. The passive scalar transfer was left intact.

Once a generation fills, all sites are on the same fine chart. The second-generation test permutes by the two sublattice index maps, verifies reciprocal neighbour sets, force coefficients, current Laplacian and volume, and carries the relaxed offsets forward. It checks threshold eligibility at the new pitch immediately. The transition uses a globally complete level. The test checks for potential deferred openings before the handoff and keeps the one-level controller for comparisons. There is no removal move. Growth in this build means a change in both metric and the number of active sites, but the sites have variable physical volume. It is possible to grow the metric on a fixed graph.
