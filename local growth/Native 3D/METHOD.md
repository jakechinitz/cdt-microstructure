# Equations, choices and boundaries

[Readiness](RESULT.md) · [Earlier angle map](../PATCH_ANGLES.md) · [Spatial simplex action](<../Uneven growth/Cell additions/METHODS.md>) · [Earlier growth reduction](../GROWTH_BRIDGE.md) · [Earlier layer geometry](<../Uneven growth/LAYERS_METHOD.md>)

## The finite candidate

Use a periodic cubic index set, n divisible by four. Its six step orders give six tetrahedra per cube. Vertex color is coordinate sum modulo four. A face port is its missing color. Each face has a single neighbor with the same port. The orientation alternates with base-site parity plus permutation parity. This regular triangulation is a selected geometric realization. A computational tetrahedron need not represent exactly one microscopic unit of capacity.

The variables are a positive symmetric metric g and its rate v per vertex. Seven shared squared edge lengths per site are read from them by the three-axis specialization of the earlier metric-to-edge map. For a simplex with squared lengths q, use its Gram matrix G with entries (q_0i + q_0j − q_ij)/2. With N the rows −(1,1,1) and the three basis covectors, set U = N G⁻¹ Nᵀ. For each edge the dihedral cosine uses the two opposite indices and equals −U_ij / sqrt(U_ii U_jj). The deficit δ is 2π minus all incident angles. Invalid tetrahedra stop the calculation.

Use the real proper-time classical approximation with zero shift, a fixed global clock and the positive spatial angle term. Write B = g⁻¹v, V = dx³ sqrt(det g). In common action units

$$L=\sum_x V_x\left[\frac{\mathrm{tr}(B_x^2)-\mathrm{tr}(B_x)^2}{8}-\Lambda\right]+\sum_e\sqrt{q_e}\delta_e.$$

The time and vacuum quadrature is nodal. The exact spatial simplex volume sum is tracked separately. The spatial derivative with respect to q is δ/(2√q). Apply the transpose of the edge map, including dx², to obtain J, the derivative with respect to the metric. The acceleration follows from

$$F=\left[B^2-\tfrac12\mathrm{tr}(B)B+
\left(\tfrac{\mathrm{tr}(B)^2-3\mathrm{tr}(B^2)}4-2\Lambda\right)I\right]g^{-1}+4J/V,\qquad
\ddot g=gFg-\tfrac12\mathrm{tr}(gF)g.$$

Time integration is explicit fourth-order Runge–Kutta. Reversal is tested to numerical tolerance. The integrator has no exact reversibility guarantee. The gravitational normalization cancels in this classical vacuum calculation. It cannot calibrate Newton's constant. Neither the tetrahedral-to-metric reduction nor this proper-time approximation is uniquely fixed by the ontology.

## Why the first rule failed

At unit spacing and zero vacuum take a time-symmetric perturbation proportional to (−1)^(y+z). Use diagonal components (1, 1/2, 1/2), yz = −1/2, the remaining components zero. In the original head representation the linear half-edge curvature sum at a vertex reads 4h_xx − 2h_yy + 4h_yz − 2h_zz. This vanishes. The instantaneous acceleration gives a second derivative of −128/9 for this sum. The finite update therefore leaves the tangent constraint surface. This is a statement about the tested allocation of local energy. The data are a linear tangent, with no claim of exact nonlinear constraint satisfaction.

[Placement analysis](STAGGER.md) records the diagonal translation. [Full placement](PLACEMENT.md) adds a norm-preserving half-step translation of each off-diagonal component along each of its axes. The unique real Nyquist coefficient along an even axis is unchanged. The transpose translates in reverse. At constant orthogonal background the quadratic kinetic term separates the shear squares. Hence this additional shift exactly conjugates the linear evolution. It also changes the finite-amplitude coupling. The Fourier interpolation uses the whole periodic grid. It may be unsuitable as a fundamental local law. The short-wavelength behavior remains regulator dependent.

For a wave k unphase the shear entries, and put p_i = 2 sin(k_i/2). The tests compare the energy row C with (|p|² tr h − pᵀ h p)/2. They evaluate C A for the acceleration matrix A, A times the three coordinate shifts, and the momentum rows times A. These are sampled linear identities. The observable growth proxy is the largest real part of the complex square roots of the six acceleration eigenvalues. Multiple near-zero eigenvalues make it sensitive to rounding. The two reported speeds are taken from the two largest eigenvalues by magnitude. A second flat check imposes stationarity of the body diagonal to first order only. Its nonlinear continuation is outside this qualification.

## Independent control and initial data

The control takes the smooth metric limit, using spectral derivatives of periodic fields. It constructs the three-dimensional Ricci tensor from the connection. For K = v/2 and θ = tr(g⁻¹K) the proper-time equations give

$$\dot K=\Lambda g-\mathrm{Ric}^{(3)}+2Kg^{-1}K-\theta K.$$

The control checks (R + θ² − tr[(g⁻¹K)²])/2 − Λ and the covariant divergence of K minus the gradient of θ. The finite engine also uses a separate local lapse diagnostic, splitting each edge action equally between its endpoints and subtracting it from the nodal kinetic plus vacuum energy. These local checks are diagnostics in a fixed gauge. The code does not impose them after stepping.

Start with a flat transverse traceless seed A built from three waves, either on the three axes or on the three face diagonals. Both families depend on all three coordinates. Let g = ψ⁴ I and K = H g + ψ⁻² A. Determine ψ and H by imposing mean ψ = 1 and solving

$$\Delta\psi=\frac{(6H^2-2\Lambda)\psi^5-|A|^2\psi^{-7}}{8}.$$

The constant mode fixes H². A branch sign is supplied. The fixture uses length 2π, amplitude 0.15, Λ = 0 and time 0.08. Zero vacuum still allows a nonzero initial mean expansion from the seed. The manufactured tests of uniform acceleration separately use known signed solutions. No late time, no expansion fit and no tuning of Λ enter qualification.

The metric control records all three orthonormal blocks of the spacetime Riemann tensor using the time equation, spatial Gauss and mixed Codazzi expressions. Their combined difference from constant curvature is an absolute error in inverse length squared. It is not an independent four-dimensional angle measurement. A future test would need to divide by the positive reference curvature, check time acceleration independently and confirm duration, volume and spatial resolution. The tests here concern initialization, short motion and consistency only.
