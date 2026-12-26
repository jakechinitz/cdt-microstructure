# One insertion and its first movement, solved together

24 December 2026 · [Interactive section](pocket_section.html) · [Exact coordinates](birth_coordinates.csv) · [Full metric data](certified_birth.npz) · [Numerical checks](birth_certificate_checks.txt) · [Controls](birth_controls_checks.txt)

**There is a local solution of the empty, variable-length Euclidean equations on the actual 54-to-64 complex.** The whole four-dimensional metric is flat. Two original cells give up part of their space to the ten newcomers. The incoming and outgoing volumes agree. This is a solution for moving boundaries and a finer division of the same volume. Whether ten independently usable capacity registers can live there is a separate, decisive question.

The example changes the intrinsic birth geometry, cap interior and outgoing geometry together. It replaces the old three fixed-boundary saddle candidates. It does not establish a continuous path to this solution from any one of them. I used zero cosmological volume coefficient, no matter, no prescribed lower bound on a metric cell volume, and no fixed-area channel condition. These are important restrictions on the result. See [the previous frozen-birth test](SEWING_AND_MANY_PASTS.md) and the [full paper](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex), especially G, H.9a, H.10–11, I.2, Q.11b and Q.12.

## 1. What the simultaneous calculation changes

Previously I fixed the ten-cell sphere's intrinsic metric, found three stationary interiors, then tried to make the surrounding spacetime compatible with them. That imposed a prescribed shape on the joining surface. A static outgoing product failed, and the linear response needed for a repair was far outside perturbation theory.

Here the incoming crystal is unchanged. I kept the exact same oriented face table, original skew hexagonal rim, triangulation, cap incidence and ordering of the outgoing prisms. I kept the surrounding space flat. I let the interface inside the new region bend through four dimensions. Both outgoing banks move. The 14 new cage points, auxiliary face and cell centers, interior apex and their continuations are solved as one configuration.

For interior squared lengths $s_e$, the empty equations in the previous convention are
$$
F_e=\sum_{h\supset e}\delta_h\,\partial A_h/\partial s_e=0 .
$$
Here $A_h$ is a triangle area and $\delta_h$ the deficit in turns. I solved a sufficient condition for these coupled nonlinear equations. Find an orientation-preserving flat development of the entire inserted part onto the region between the receding banks. Then every interior deficit vanishes at once. This avoids assuming that corrected lengths are close to one of the three old candidates. It searches only for the flat branch. A curved vacuum may also be possible.

The search used signed four-volumes. It can fail through inversions or collapse. I therefore required strictly positive oriented determinants and checked the result after rounding the coordinates, using integer arithmetic. I separately inserted the resulting lengths into the unaltered full Regge calculation. The small determinants and condition numbers make the independent checks useful.

| Independent check | Result |
|---|---:|
| Consistent positive determinants in the changing patch | 1,200 of 1,200 |
| Four-simplices in whole calculation | 11,568 |
| Smallest four-simplex Gram eigenvalue | $4.34\times10^{-5}$ |
| Worst Gram condition number | $1.11\times10^5$ |
| Largest interior hinge deficit, turns | $1.77\times10^{-13}$ or less |
| Largest residual among all 5,624 interior edge equations | $1.46\times10^{-12}$ or less |
| Largest boundary derivative | $1.01\times10^{-13}$ or less |
| Largest outgoing spatial deficit including auxiliary edges | $4.02\times10^{-14}$ or less |
| Curvature action, area times turns | $-2.22\times10^{-13}$ |

The incoming and outgoing spatial metrics describe the same flat torus with different partitions. The change is confined to the pocket and its two immediate neighbors. The inflation of the required response in the previous calculation depended on freezing the intrinsic birth shape.

## 2. How to check the geometry without trusting the optimizer

Use unit original cage edge $d=1$ and interval height one. The 102 rows in [the coordinate table](birth_coordinates.csv) are integers. Divide by 3,000 and multiply componentwise by
$$
(\sqrt2/3,\sqrt{2/3},1/6,1).
$$
Rows 0–19 are cage points on the cap boundary, 20–39 face centers, 40–49 cell centers, and 50 the apex. Upper copies add 51 to the index, with the original face center 20 separating into 71 and 101. The six rim indices in cyclic order are 7, 6, 8, 0, 3, 2. The true rim alternates in height by $\pm1/6$. The final bank centers are at normal coordinates $\pm7/20$, inside the two old centers at $\pm1/2$.

Each of the 240 boundary tetrahedra makes one simplex with the apex and four more in the first outgoing prism. Propagate an orientation across shared facets. In integer coordinates every signed determinant has the required strict sign. Their smallest absolute value is 6,751,526,817,024. Every internal facet is used twice. The outer boundary consists of the 240 upper tetrahedra and 36 side tetrahedra only.

The top tetrahedra fill the space between two fans over the same rim. They have consistent orientations, and the boundary fans project onto a convex hexagon, with a positive separation throughout its interior. The side tetrahedra are the fixed staircase triangulation of these opening faces. The two sides meet at the initial disk and along their common rim. One can check the filling by oriented multiplicity. Away from all lower-dimensional faces the multiplicity changes only across the outer boundary, since shared facets cancel. It is zero outside and one inside. All determinants have the same oriented sign, so no pair of overlapping positive-volume pieces can cancel. Direct sums of three- and four-volumes give independent checks. The same degree argument first applies on the top three-ball. The perimeter and the banks match the two original cells, whose outer edges remain fixed.

The exact determinant and volume checks concern the piecewise-linear development. The angle and action residuals are independent floating-point checks. The input and output cells have valid original neighbor and port incidence. Congruent H.9a cages throughout the change would be a stronger condition that this example violates.

## 3. Where the space comes from

Write $V_0=8/(3\sqrt3)$ for the ordinary embedded diamond site volume of I.2. The projected area of the common face is $4/\sqrt3$. The top volume between the two fans is projected area times the center separation divided by three. The skew heights of the rim cancel.
$$
V_{\rm pocket}=\frac{4}{\sqrt3}\frac{2(7/20)}{3}=\frac7{20}V_0 .
$$

| Region | Before, in $V_0$ | After, in $V_0$ |
|---|---:|---:|
| 52 untouched cells | 52 | 52 |
| Two old neighbors | 2 | 1.65 |
| Ten newcomers | 0 | 0.35 |
| Whole spatial slice | 54 | 54 |

The ten new volumes range from 2.740% to 4.616% of an ordinary site. The two neighbors each lose 17.5% of a site. Both slices have volume $83.1384387633$ in units of $d^3$. The full four-volume is unchanged too.

For a section at embedding time $u$ in $[0,1]$, let $\lambda$ be the barycentric weight of the face center in its original face triangle. The chosen prism split puts the center last. Interpolation moves the banks apart by $2(7/20)\min(u,\lambda)$, so integration over the six triangles gives
$$
V_{\rm region}(u)/V_0=\frac7{20}[1-(1-u)^3] .
$$
This includes any portion still in the cap. It gives a four-volume of $21V_0/80$ for the local patch at unit duration, in agreement with the exact determinants. The [viewer](pocket_section.html) slices the simplex mesh directly. The formula describes this triangulation and choice of embedding time. It is not a derived cosmic growth law or a physical lapse.

## 4. What this rules out in a flat region

The extra ten cells add four to the count of loops above the original flat baseline. That same outgoing mesh has zero metric deficit at every spatial hinge. Both statements can be checked directly. The count formula used a common $\pi/3$ wedge. Once shapes move, the angular deficit must be recomputed from the actual wedges.

For a static product the time derivative at a point in a variable metric is
$$
\partial S/\partial H_v=\tfrac12\sum_{e\ni v}d_e\left(1-\sum_{c\supset e}\theta_{ce}/(2\pi)\right).
$$
It reduces to the earlier $q_v/2$ under the equal-length, equal-angle assumptions. In a moving slab vary the actual four-dimensional action. Using the old integer count after the angles change would manufacture a curvature signal in this flat check. A change of cell number alone can likewise manufacture a volume signal.

**A geometric bound independent of the search.** Suppose the ten-cell pocket is an embedded local three-ball in flat three-space whose entire exterior consists of two faces. Let their combined area be $A$, and let $P_i$ be the areas of the three perpendicular projections of the solid. Almost every line meeting the interior crosses the boundary at least twice, so $2P_i\le\int |n_i|\,dA$. Summing gives $\sum P_i\le\sqrt3 A/2$. Also $V^2\le P_1P_2P_3$. To see this, bound the solid indicator by the product of the three planar projection indicators. Integrate over one coordinate using Cauchy–Schwarz, then apply it to the other two coordinates together. The resulting bound on the volume is the square root of the product of the three projection areas. The arithmetic–geometric mean inequality gives
$$
V\le (A/(2\sqrt3))^{3/2}.
$$
Two ordinary faceted cage faces have $A=2\sqrt6$. This bound permits at most **1.093 ordinary site volumes** inside them. Ten ordinary sites would require at least $21.44d^2$ of boundary area, compared with $4.90d^2$ available. This conservative bound assumes an ordinary embedded flat region. It need not hold for a curved interior or an abstract graph with no such realization. It survives changes of triangulation within its assumptions.

In the actual solution the bank areas are $2.6420d^2$ each. The 19 internal face areas range from $0.2176d^2$ to $0.8713d^2$, compared with $\sqrt6d^2$ for a regular faceted face. Interpreting each one literally as the same fixed-area primitive channel would fail. The paper distinguishes the embedding calibration from its physical channel normalization. This is the place where a map from metric subdivisions to physical sites is required.

## 5. What survives a causal check

A flat Euclidean development is not yet a native Lorentzian amplitude. As a diagnostic, give the time coordinate a minus sign and multiply it by $6/5$. The initial and final slices are spatial. All 51 tracked local struts including the two banks are future timelike. In the 1,200 changing simplices the signed four-dimensional Gram determinants are strictly negative. There are no null edges in that patch. The resulting coordinate region can be cut by the global time coordinate.

There is a crucial qualification. Of the 240 tetrahedra on the cap boundary, only 24 are spacelike at this scaling, with 216 timelike. For these coordinates a common rescaling would have to exceed 0.40550 to make the tracked struts timelike, and be below 0.17346 to make every cap boundary tetrahedron spacelike. These ranges do not overlap. The closed cap boundary is an internal decomposition surface here. It cannot also serve as a simultaneous spatial birth slice by that prescription. The calculation neither establishes a fixed-length causal host nor rules out a different slicing. The sign check is not a derivation of a Lorentzian path measure.

## 6. What follows from the ontology and Many-Pasts

### Two distinct physical interpretations of the same solution

**Subdivision.** Suppose all measurable exterior observables, including retained records and clocks, are unchanged by the refinement. An encoding $J$ of old states into refined states must preserve inner products if the operation can be reversed on its image. For every old observable $O$ represented consistently on the refined space require
$$
J^\dagger J=I,\qquad O_{\rm fine}J=J O_{\rm old}.
$$
Then all old matrix elements agree. The return map on the image is $J^\dagger$. This is the kind of normalized encoding used in Q.11b. The geometry above supplies a candidate pair of meshes for such a comparison. It supplies no proof that their microscopic observables actually agree.

**Activation of capacity.** Suppose instead the ten cells support new independent physical records. Ten unconstrained 1,680-state registers would enlarge the joint dimension by $1680^{10}$, or about 107.14 bits of log dimension. The actual constrained dimension requires the physical gluing and lock. An initial isometry can prepare a specific subspace. A unitary reversal after arbitrary records have accumulated requires retaining those distinctions somewhere. A dormant pool, an extended sector or an explicit history register can do this in principle. The geometric space is accounted for by the two old neighbors. Nothing in that volume accounting produces ten fresh registers.

### A concrete many-pasts test

Move only the cap apex in its first integer coordinate by $-300$, 0 or $+300$ lattice units in the supplied table. All three placements pass the orientation and full metric tests. The largest difference in radial squared lengths between the two extremes is 0.17778. Every nonradial edge is identical. The action and boundary momenta vanish within the reported tolerances. In fact there is an open interval of such displacements. These are different interior coordinate choices of a flat region. They are distinct from the earlier three curved cone saddles.

This is a direct reason to specify the physical equivalence relation. If the change is a redundant description, counting every position as another independent history makes the result depend on arbitrary refinement. If interior records distinguish the choices, those records must enter the class operators. If they are legitimate distinct alternatives with coherent endpoints, interference remains. A bare action value cannot decide among these cases. Ignoring the names of cells does not resolve the continuous freedom in the apex location.

For a joined outcome, let $K_a$ denote the physically admissible class operators after identification of redundant descriptions. If the alternative leaves a record $r_a$, then
$$
B^\dagger B=\sum_{ab}\langle r_a|r_b\rangle K_a^\dagger K_b,\qquad
A^\dagger A+B^\dagger B+\sum_j C_j^\dagger C_j=I.
$$
Here $A$ covers no insertion and $C_j$ other orthogonal outcomes. Unresolved alternatives add coherently, orthogonal records remove their cross terms, and conditioning on a present record follows the global normalization. This is the content of Appendix G applied to the move. The [previous reversible construction](SEWING_AND_MANY_PASTS.md) gives an explicit completion for any contraction $B$.

There is a precise limit to a derivation from those facts. For a prepared pocket subspace isometric to an initial state space, rotate each pair $|x\rangle,J|x\rangle$ by the same angle $\alpha$ and keep the orthogonal complement fixed. This is reversible for every $\alpha$. The joined weight is $\sin^2\alpha$. Matched relational data, preserved information and the Many-Pasts record rule hold for every such angle. This proves that those premises alone do not supply the transition strength. It does not license adding a freely selected angle to a specific covariant history weight.

## 7. The resulting test for a native move

A useful rule follows in the limited sense of necessary checks.

1. Identify the shared relational data and the register support, including any history output. Specify which variables can be varied and which are fixed by the physical channels.
2. Solve the birth and subsequent motion together. A free shared length must satisfy the sum of derivatives from all incident pieces. Use the angular action of the actual metric where length variation is allowed. A discrete native model needs corresponding allowed differences.
3. Measure the change of metric volume, physical capacity and recorded distinctions separately. A plus-ten graph move alone cannot certify any one of those three.
4. Count equivalent descriptions consistently. Combine unresolved histories before taking norms, retain physical records, and check all outcome blocks together.

**The next decisive discrimination is the channel lock.** If the ten new units each require an ordinary volume and the throat retains two ordinary areas in a flat neighborhood, the geometric bound already rules this interpretation out. If they are regulator subdivisions, require a refinement map preserving the observables and the physical measure. If the cells are independently physical with variable metric sizes, derive how their channel areas and record capacity are represented at these sizes. Those are different models of this same graph. The full paper leaves the native choice open.

### Reproduction and files

From this directory run Python with bytecode disabled. The checks use NumPy, SciPy and the previous local review modules. The certificate reads the included CSV, so no optimizer or search rerun is needed.

* [birth_certificate.py](birth_certificate.py) checks the integer determinants, face incidence, total volumes, spatial hinges, areas and time bounds. [verify_birth.py](verify_birth.py) reconnects the patch to the complete earlier mesh. [Results](birth_certificate_checks.txt).
* [birth_controls.py](birth_controls.py) checks the signature, shifted apex examples, volume bound and reversible rotations. [Results](birth_controls_checks.txt).
* [birth_layout.py](birth_layout.py), [birth_solve.py](birth_solve.py) and [develop_birth.py](develop_birth.py) contain the label construction and numerical search. The search uses Numba. The retained exploratory seeds are not the certificate. The final coordinates have the skew sign dictated by the two original neighbors.
* [certified_birth.npz](certified_birth.npz) contains integer vertices, frame factors, denominator, local simplex rows, complete edge IDs and squared lengths, and all 11,568 simplex rows. [birth_view.py](birth_view.py) produced the standalone [cross-section viewer](pocket_section.html). Its section areas integrated numerically across depth agree with the volume formula to $3.1\times10^{-5}$ in $d^3$ at five test times.

All work is in the independent review directory. Existing runs and papers were left unchanged.
