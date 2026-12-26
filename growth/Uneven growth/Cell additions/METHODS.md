# Numerical construction and checks

[Results](RESULT.md) · [Prior angular evolution](../LAYERS_METHOD.md) · [Prior growth construction](../../GROWTH_BRIDGE.md)

## The local addition

[ball.py](ball.py) builds a periodic $4^3$ array with six simplices in each box. In lattice coordinates the reference metric is $h^2(I-\mathbf 1\mathbf 1^T/4)$, $h=0.25$. The oblique basis gives congruent tetrahedra with four short edges and two long ones. Replace the first tetrahedron by the complement of one facet of the 4-cross-polytope boundary. For each of 15 nonempty bit masks substitute the corresponding subset of four alternate vertices. External faces match exactly. Only four of the patch's faces connect outside. Check bipartition, distinct neighbors and connectedness before evolution.

For the physical addition give each replacement tetrahedron its parent's six lengths in corresponding color order. This is an intrinsic metric with folded geometry. For the subdivision control the four interior points instead have coordinates $c-0.2(x_i-c)$ with $c$ the old centroid. The subdivision has the same graph as the addition. It preserves the old volume and gives zero intrinsic defects to roundoff. The old mesh had 384 tetrahedra and 448 edges. Both new meshes have 398 tetrahedra and 466 edges.

For squared edge variables $q$ reconstruct each local Gram matrix by $g_{ij}=(q_{0i}+q_{0j}-q_{ij})/2$. Let $V=\sqrt{\det g}/6$, $B=g^{-1}\dot g$. Use a proper-time variational approximation in units that remove the common gravitational prefactor,
$$L=\sum_T V_T[(\mathrm{tr}(B_T^2)-(\mathrm{tr} B_T)^2)/8-3]+\sum_e\sqrt{q_e}\delta_e.$$
The spatial term is the three-dimensional intrinsic angle sum. The kinetic term assumes affine metric motion per simplex. Both are spatially assembled with a single shared squared length per edge. This is a new time-continuous approximation, not a unique consequence of the microscopic model. The force from the spatial term is $\delta_e/(2\sqrt{q_e})$. [checks.py](checks.py) evaluated the Euler–Lagrange residual by directional differences of the scalar Lagrangian and momenta independently of the assembled acceleration. Maximum absolute error was $3.1\,10^{-8}$ across the tested directions. [Values](checks.txt)

The local check assigns each tetrahedron's kinetic-plus-vacuum energy in quarters to vertices and each edge angle term in halves. Divide the difference by the corresponding vertex volume. This is one discrete lapse diagnostic. For inherited rates $\dot q=2q$, the kinetic and vacuum parts cancel, leaving the vertex curvature, whose maximum magnitude is 348.249. The angle defects are dimensionless, so the ratio of an edge angle term to a tetrahedral volume scales as $h^{-2}$. With unit Hubble rate and local pure trace expansion, the kinetic-plus-vacuum density is $3-3H^2\le3$. The positive inner-vertex value 348.249 therefore cannot be balanced just by changing a pure trace rate.

[admit.py](admit.py) groups the 18 added edges by old-to-new versus new-to-new and short versus long. Exterior motion remains fixed. [ball_run.py](ball_run.py) solves the two symmetry-reduced vertex energy conditions with two rates or minimizes weighted rate change with four rates and positive tetrahedral expansion. The latter is a candidate from several seeds, with no global optimality claim. Both starts are explicitly checked against the full vertex ledger. A preliminary run divided a tetrahedral volume by four twice. Discard ball.csv and ball_run.txt. The corrected admission uses $\sqrt{\det g}/24$ per incident vertex, with residuals below $7\,10^{-12}$ at initialization. [ball_checked.csv](ball_checked.csv) is the corrected output. After time 0.0001 the two local errors are already 7.86 and 8.59. Halving the maximum time increment shifts the two distortion stops by about 0.0001. Global energy conservation alone would have missed this problem.

## The extended addition

[wiring.py](wiring.py) uses a rectangular grid with four boxes in each transverse direction and a variable number of longitudinal layers. Each box is decomposed by all six ordered paths. Vertex color is coordinate sum modulo four, and the port across a triangle is indexed by the missing color. Within a cube two adjacent steps are interchanged. At either end a cyclic permutation and unit translation identify the next cube. An array holds four explicit neighboring IDs per tetrahedron. All graphs are checked for reciprocity, four distinct partners, bipartition and connectedness.

For final longitudinal size $n$ the first event adds $n/8$ layers. The count change is $96n/8$, divisible by 14 at all sampled sizes. The necessary number of old cells, taken from the end of the old grid, is replaced by fifteen-cell patches. Retain one original ID per patch. Match the other IDs to the new strip by orientation. Each color wiring is a bijection between opposite classes. Direct composition with its inverse confirms each new permutation. This determines the cohort mask used for the evolving degrees of freedom. No individual intermediate switch is assumed to constitute a valid spatial slice. [First operation counts](wiring.csv)

Use the fields $A=e^X,B=e^{s+P},C=e^{s-P}$ with directions $k=\dot X,u=\dot s,w=\dot P$, gradients $v=A^{-1}s_x,r=A^{-1}P_x$ as in [the previous derivation](../LAYERS_METHOD.md). Shared-face evolution uses those same two solvers. The strip is an event on the mesh, with an externally chosen admission map. No spacetime action for a discontinuous jump is included. The reference scale is $\Lambda=3$. Physical volume is the integral of $ABC$ with the appropriate transverse period squared. The rate diagnostic is $(k+2u)/3$.

* [Matched twin](matched.py) uses the setup in [extrude.py](extrude.py) at a flat instant $X=s=P=v=r=0$, $u=1$, $w=1.35\cos(4\pi x/L)$ on the old interval of length $L=3.5$. The insertion spans 0.5. It repeats the seam's $w=1.35$ and $k=1+w^2/2$ everywhere in the inserted layers. The spatial derivative of the shear vanishes on both sides of the junction. The energy and momentum equations hold on the initial slice. The old data are unchanged. The twin uses the same old grid and physical step. Changes in the old cells are measured by differencing all curvature components with the same signed orientation in the two normal frames, then taking their norm. A small residual at the first time in the finite grid is from the derivative stencil. The test was added after the first tapered and sharp cases, so it is an exploratory comparison.
* [Curved twin](extrude.py) first evolves the same old profile for 0.25. It copies the center lengths and transverse velocities by even extrapolation, sets the new interior gradients to zero, and computes $k=(3-u^2+w^2)/(2u)$ there. This does not enforce the boundary energy equation when the old derivative of $v$ is nonzero. Comparing the two solvers exposes the seam error.
* [Repeated and control runs](strips.py) integrate the old homogeneous solution from an earlier expanding state to $X=s=P=0,u=1,w=1.2,k=1.72$. An analytic homogeneous check is used to remove clock integration roundoff at the event. New shear either inherits its value, drops abruptly to zero or takes the profile $w_{\rm cut}(1-\sin^6(\pi z))$ for fractional position $z$ in the new strip. The last profile is a chosen preparation. It changes the initial state only. The new longitudinal expansion is fixed by the interior constraint. The two-event case repeats the tapered addition at time 0.375 at the opposite, still homogeneous part of the ring. At 7,168 first-event layers the final grid has 8,064 layers. Neither the duration nor probability of each event was derived.
* [Spatial angle check](direct_check.py) tests that the listed neighbors share the correct triangles, then reconstructs every shared edge length and all spatial hinge sums with repeated transverse copies evaluated by symmetry. It checks the spatial part of the solver, leaving the nodal time term and the vacuum volume approximation separate. The comparison of exact and nodal volumes is in [direct_check.csv](direct_check.csv).
* The unchanged-size refinement conserves volume. For that control only, initial bands tables used the new longitudinal increment in the transverse area conversion as well. Use [volume_check896.csv](volume_check896.csv) and [volume_check3584.csv](volume_check3584.csv) for the corrected physical volume column. The change has no effect on the fields or the actual addition runs. The second control rerun initially stopped on an existing trace. Disabling duplicate trace output completed it. The summary verifies both corrected control volumes against the no-addition histories.

## Reproduction

Use a fresh directory containing copies of the scripts here directly under a folder containing copies of layers.py and angular_flow.py from Uneven growth. The programs use Python, NumPy, SciPy and Matplotlib. Most data outputs are created exclusively. The 7,168-layer graph construction uses appreciable RAM. Smaller runs can be inspected individually. For the full outputs run in this order.

~~~text
python -B ball_run.py
python -B checks.py
python -B wiring.py
python -B strips.py 224 448 896 1792 3584 7168
python -B direct_check.py
python -B extrude.py
python -B matched.py
python -B summary.py
python -B picture.py
~~~

[Summary](comparison.csv) · [Matched runs](matched3584.csv) · [Curved opening](seam3584.csv) · [Two insertions](bands7168.csv) · [Controls](bands3584.csv) · [Selected plot](cell_addition.png)
