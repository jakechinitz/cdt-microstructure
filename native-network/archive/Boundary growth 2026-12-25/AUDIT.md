# Boundary growth | Construction and audit

This folder is a separate research model. No paper or prior simulation was modified. All statements about success concern the stated model, including its dimensional, topological and sign assumptions. The input papers are in the workspace under 01 Current Papers / Full, especially H.9a, N.10–15 and Q.11–11b. The old fixed-size benchmark is in [Level 1](<../Native network independent review 2026-12-24/capacity/sphere_time/parallel_run/stack/refresh/overlap/level1/RESULTS.md>).

## 1. Assumptions and exclusions

1. A spatial state is the boundary of a four-dimensional convex sum of line segments. This gives a three-sphere topologically. The auxiliary Euclidean coordinates specify an intrinsic piecewise-flat metric. They are additional input. They do not represent extra physical dimensions in the interpretation. The body centre is unused.
2. A quenched sequence of independent uniform unit vectors in four dimensions labels a nested family of spatial states. One more vector inserts a sheet. Removal follows the inverse. A particular history varies the prefix length. The joint rule gives multiple additions one direct filling. This choice restricts the accessible shapes very severely. There is no sampling over arbitrary webs of the same size. Equal lengths apply to generating segments. Tetrahedron volumes and triangle areas vary.
3. The spatial cells are barycentric flag tetrahedra. Each has four neighbours, one per rank, with opposite orientation and no repeated neighbour. They use ordinary shared triangular faces. Inversion matching of the ten-point cage is **not** realized. No claim that all triangle areas carry the same entropy bit or that these are the microscopic cells of the theory is made. The marked matter sector, unitary renewal, fresh history supply and constraint projector are absent.
4. The transfer is Euclidean and positive. The successful hypothesis suppresses integrated four-dimensional Regge bend, $W\propto \exp[-B_4/(8\pi G_{\rm eff})]$. Here $B_4$ is the sum of area times deficit with exterior angles on the time boundaries, and lengths are in generator units. $G_{\rm eff}=0.9975$ is an illustrative choice in those units. Identifying one generator length with the unit in which that number applies is an added calibration. This sign is an effective postulate. The earlier positive angular reward has the opposite sign. The present construction does not derive a sign change from many pasts, interference, entropy, or the finite vertex. It also does not identify a negative sign per jump with an action cost.
5. Proper time is assigned by a four-volume convention below. Periodic histories have a chosen duration and a narrow volume window. A time origin is never pinned. Recentring, the cosine family, Gaussian fits and all round-sphere comparisons occur in analysis only. The simulation cannot answer whether a universe starts, grows without conditioning, or accelerates in real time.

## 2. Spatial geometry

Let $K_m=\sum_{i=1}^m [-u_i/2,u_i/2]$ be a Minkowski sum with independent unit directions $u_i\in\mathbb R^4$. Its support in a unit direction $n$ is $\tfrac12\sum_i|n\cdot u_i|$. Generic triples give two opposite three-dimensional parallelepiped facets. For an ordered triple $I$ write $g_I=\sqrt{\det(U_I U_I^T)}$ with vectors as rows. Then

$$
V_m=2\sum_{|I|=3}g_I,\quad
N_{\rm tetra}=96 {m\choose3},\quad
B_3=\sum_e \ell_e\delta_e=4\pi m.
$$

The last identity groups edges by generator. Edges parallel to it project to the vertices of the perpendicular 3D projection. Their angular deficits sum to the total vertex curvature $4\pi$. Each new direction leaves existing facet metrics intact and inserts $2{m\choose2}$ new facets. It changes the gluing between the two translated sides.

For each facet choose one vertex and one of six orderings of its three axes. The chain of nested vertex, edge, ridge and facet defines a tetrahedron. Its four neighbours change one rank. [spatial.py](spatial.py) constructs these matches, verifies each rank is an involution and all neighbours distinct, tests connectivity and bipartiteness, sums actual dihedral deficits and measures graph distances from random sources. The total incidence at a vertex of the subdivision is one of six times its facet count, four times the facet count around an edge, 16 at a ridge centre, or 48 at a facet centre. Face pairing and the Euler test are explicit. At 50 generators only the parent mesh and flag counts were used. A closed simplicial three-manifold has no two-triangle separating cut: a cut is a mod-two boundary, and two distinct triangles cannot have the same boundary. The exclusion of these necks is therefore structural.

The prior favours round shapes. In each direction the support divided by $m$ approaches the same expectation, $2/(3\pi)$. The normalized supports have a uniform Lipschitz bound, so finite angular nets extend pointwise convergence to uniform convergence. This is the origin of spatial smoothing here. Finite-size curvature, graph distance and wave spectra test what actually follows at accessible sizes. They cannot establish dynamical selection of this prior. The Laplacian check compares the means of nonconstant eigenvalues 1–4 and 5–13 with the scalar three-sphere ratio $8/3$ from $l(l+2)$ and multiplicities $(l+1)^2$. No geometric lengths enter that graph operator. Large spectra are on six-neighbour parent facets. Four-port spectra stop at 12 generators.

[portcheck.py](portcheck.py) tests all $3^4$ constant rank-dependent choices of tip-to-midpoint face turns on five small flag graphs. No choice satisfies both required Euler characteristic and distinct-corner conditions. This fails a restricted dictionary, not all possible encodings.

## 3. A complete geometric sweep

Two endpoint bodies $K$ and $K+D$ at Euclidean coordinate separation $\tau$ determine a five-dimensional convex hull. The simulated four-dimensional slab is the lateral boundary, omitting the two end interiors. It is a piecewise-flat cobordism of the two three-spheres. Its section at fraction $s$ is $K+sD$. One can triangulate the flat cells compatibly by their flags. The Regge sum uses unsplit polytopes, avoiding artificial interior hinges of zero deficit. Each direction and its reverse use the same filling after time reflection. A change of time origin introduces no new filling.

For one new unit direction $u$ this consists of one oblique four-prism per old facet and one ridge times a triangle per separating ridge. Their Gram matrices include tangential motion. [slab.py](slab.py) builds and pairs all walls, checks both endpoint cell sets, and accumulates the hinge terms

$$
B_4=\sum_{h\,\rm interior} A_h(2\pi-\sum\theta_h)
+\sum_{h\,\rm boundary} A_h(\pi-\sum\theta_h).
$$

Boundary terms add correctly when sewing. A static interval has $V_4=\tau V_m$ and $B_4=4\pi m\tau$. For one addition,

$$
B_4/(4\pi)=\tau/2+\sum_{i\le m}\sqrt{\tau^2+[1-(u_i\cdot u)^2]/4}.
$$

The full hinge and volume sums agree with the formulas within $1.5\,10^{-12}$ and $5.7\,10^{-13}$ respectively on 36 cases at 4, 6, 9 and 12 starting segments, three generator sequences and three separations. The reflection check uses the same incidence construction with reflected coordinates. The independently computed matching comparison is in [checked4.csv](checked4.csv). The raw delta_matched column in slabs.csv missed division by the time interval. comparison4.csv is an invalid preliminary check with an incorrect cofactor sign in the normal calculation. Both are retained for traceability. The corrected files and simulation tables use the alternating signs.

## 4. Joint sweep formula

For $k$ new generators let $D$ be their zonotope at the upper end and $P=(K,0)+C$, where $C$ is the cone from zero to $(D,\tau)$. If a final facet generated by triple $I$ contains $r_I$ incoming directions, its three-volume at $s$ is $s^{r_I}g_I$. Its perpendicular speed in interpolation coordinates is $h_D(n_I)$. The exact four-volume follows by integration,

$$
V_4=\sum_{I}\frac{2g_I}{1+r_I}\sqrt{\tau^2+h_D(n_I)^2}.
$$

With $k=1$ this is the sum over inherited prisms plus $\tau(V_{m+1}-V_m)/2$. The solver bins projected lengths into 4096 bins with weighted mean square and solves monotonically for $V_4=(V_m+V_{m+k})/2$. This is a unit volume clock, not a proof of a common local geodesic proper time. Reject a jump if the target is below the value at zero thickness. Only $1\le k\le8$ are proposed. The ordered control divides the tick into $k$ subintervals, each with that substep's average volume divided by $k$. It uses the one-direction formula $k$ times.

Here is the derivation of the joint bend calculation in [joint.py](joint.py). Use Euclidean intrinsic volumes $V_j^{\rm int}$ in the normalization where a $j$-dimensional body has its ordinary volume at index $j$. In this paragraph $I_j$ denotes these intrinsic volumes, not the spatial endpoint volume.

* For the entire boundary of a convex 5-polytope, a two-face's angle deficit is the solid angle of its three-dimensional normal cone. Thus the entire bend is $4\pi I_2(P)$. Removing an end cap replaces its full angle by an exterior angle and subtracts $2\pi I_2$ of that cap. This follows by subtracting the cap's own exterior angle on each ridge.
* Adding a unit segment increases $I_2$ by $I_1$ of the orthogonal projection along that segment. This follows by extruding a parallel body and comparing powers of its offset radius. Applying it successively cancels the old-old terms, leaving

$$
\frac{B_4}{4\pi}=I_2(C)-\tfrac12 I_2(D)+
\sum_{i\le m}\left[I_1(\Pi_i C)-\tfrac12 I_1(\Pi_i D)\right].
$$

* For a standard Gaussian $X$ and a support function $h$, $I_1=\sqrt{2\pi}\,E h(X)$ and $I_2=\pi E[h(X)^2-\|\nabla h(X)\|^2]$. The second identity follows from the spherical support formula: the trace of the radius matrix is $\Delta_S h+(d-1)h$. Integrating $h$ times that trace by parts gives the stated difference after the Gaussian radial integral. Smooth approximation extends it to polytopes.
* The cone support is $\max(0,h_D(X)+\tau Z)$ with a separate standard normal $Z$. For the projected $I_1$ difference the radial integral gives the average of $(\tau^2+2h^2)/\sqrt{\tau^2+h^2}$ on the projected unit two-sphere, $h=h_{\Pi_i D}$. For the $I_2$ difference, put $b=h/\sqrt{\tau^2+h^2}$ on the unit three-sphere with $h=h_D$ and support point $w$. The integrand divided by $\pi$ is
$$
\frac{15}{4}h^2(b-2b^3/3+b^5/5)
-\frac34\|w\|^2(b-b^3/3)+\frac34\tau h(1-b^2)^{5/2}.
$$
* The code uses scrambled angular quadrature of sizes 4096 and 32768 and compares selected entries with independently scrambled quadrature four times larger. [verify_joint.py](verify_joint.py) also computes the cone term directly from pyramid angles at 3–6 incoming generators. The largest discrepancy in that separate high-resolution comparison was 0.000375 in $B_4/(4\pi)$ units. This is a numerical check, not a uniform error bound.

The special case of one direction uses the closed expression and is cross-checked against [four_geometry.py](four_geometry.py) for the initial three sequences. Simultaneous sweeps retain their own filling. The path sum does not also count their internal permutations.
