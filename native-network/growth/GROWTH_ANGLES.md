# How the tetrahedral angle sum gives the expansion law

[Results](GROWTH_BRIDGE.md) · [Direct angular sum](growth_shell.py) · [Free evolution](growth_free.py) · [Variable count calculation](growth_rate.py) · [Verification](<growth verification/verified.txt>)

## One slab

Use $c=\hbar=1$. Let $L$ be the homogeneous vacuum density and $\Lambda=8\pi G_0 L$. The gravitational log weight of Q.11 on a Euclidean metric realization is $S_E/(8\pi G_0)$ for $S_E=\sum A\delta$ including exterior angles at the ends. The volume contribution is $-L V_4$. This uses the geometric area limit of the [two-sector construction](../gravity/PATCH_RESULT.md). The angular coefficient uses the bare coupling. A macroscopic use of the same value requires a matching assumption.

Choose a periodic array of identical truncated four-dimensional pyramids with cubic bottom and top. Side lengths are $a,b$, center separation $T>0$ and half slope $s=(b-a)/(2T)$. At time $t$ the centered spatial cube has side $a+2st$. It can have $6m^3$ tetrahedra at the bottom and $6n^3$ at the top. The fine cuts on two ends need not coincide. This is a homogeneous metric ansatz and a new simplicial regulator. It differs from the primitive fixed-length CDT ensemble and from the regular four-shift patch.

The code triangulates each end cube by the six ordered paths per small cube. On each moving edge the two end grids and the two world lines form a trapezoid. Cone its boundary segments to its center, cone the triangles of each 3D side to that side's center, then cone the full 3D boundary to the body center. All simplices have positive Euclidean volume. Opposite sides have identical subdivisions up to identification. This describes auxiliary simplices of a metric, without assigning extra fundamental ticks to their centers.

The four-volume is
$$V_4=\int_0^T(a+2st)^3dt=T(a+b)(a^2+b^2)/4.$$
A moving side has outward unit normal $(-s,\pm e_i)/\sqrt{1+s^2}$. Two orthogonal spatial sides give interior dihedral angle $\pi/2+\arcsin[s^2/(1+s^2)]$. Four blocks meet there. A moving edge sweeps area $T(a+b)\sqrt{1+2s^2}/2$ and each block owns $12/4=3$ such hinges. Across a bottom or top square, two blocks meet at the open boundary. The angles per wedge are $\pi/2+\arctan s$ below and $\pi/2-\arctan s$ above. The exterior angles use $\pi$ minus both wedges. Each block owns three squares at each end. Thus
$$S_E=6(b^2-a^2)\arctan s-6T(a+b)\sqrt{1+2s^2}\arcsin\left(\frac{s^2}{1+s^2}\right).$$
The end terms are essential. Dropping them would even change the small-slope sign. At a glued cut, exterior angles from the two halves add to the internal deficit. With a fluctuating count one must carry the same sector across the glue before evaluating its expectation.

[Direct check](growth_audit.py) uses inverse Gram matrices and every dihedral angle. It distinguishes internal hinges, hinges in a single planar boundary face, intersections of side faces and intersections of sides with ends. At $(m,n,a,b,T)=(5,6,5,6,5)$ the 3,090 simplices have 9,847 distinct triangles in a fundamental block before torus identifications. The direct sum gives 3.278238901210773. The expression gives 3.278238901210679. Keeping the top subdivision at five yields 3.278238901210612, even though the coarser top tetrahedra have grown. Reversal gives the same action. At $a=b=2$, changing $m=2$ to $n=3$ gives zero within $2\,10^{-14}$.

With minimum-variance even counts, use the matrix element in PATCH_RESULT separately on each complete Euclidean hinge or open end. At 1,000 and 100,000 channels per area unit the normalized sums in the 5 to 6 example are 3.2782412842 and 3.2782389162. All endpoint combinations pass the spin polygon inequalities on all tetrahedra checked in growth_audit. Those are tests of the Euclidean register model. In what follows take the geometric limit before making the continuation or refining. At fixed nonzero channel area arbitrary subdivision is invalid. A continuum interpretation needs channel lengths much smaller than the mesh, which must be much smaller than the curvature length.

## Lapse and scale

Choose $T=i\tau$ in the assembled metric formula, with $\tau>0$. This is a real-time prescription. It does not continue individual integer counts to timelike areas. Set
$$u=(b-a)/(2\tau),\quad R=\sqrt{1-2u^2},\quad \phi=\arcsin(u^2/(1-u^2)),\quad f(u)=R\phi-2u\,\mathrm{atanh}\,u.$$
Stay in the connected small-slope branch, taking $|u|<1/\sqrt3$ so even the corner trajectories are timelike. The real action times $8\pi G_0$ is
$$J(a,b,\tau)=\tau(a+b)[6 f(u)-\Lambda(a^2+b^2)/4].$$
The projected signs follow by continuing the open end terms along with the bulk. In particular $J(b,a,\tau)=J(a,b,\tau)$. The Lorentzian phase is $\exp(iJ/(8\pi G_0))$. A physical inverse evolution uses the adjoint with the time orientation reversed.

Differentiate at fixed endpoints. The identities
$$f'=-2\,\mathrm{atanh}\,u-2u\phi/R,\qquad f-u f'=\phi/R$$
give the exact reduced lapse equation
$$24\,\phi/R=\Lambda(a^2+b^2).$$
For $\Lambda=0$ only $u=0$ solves it in this branch. For positive vacuum and sufficiently small widths both signs are available. The equation distinguishes neither direction. For equal nonzero endpoints and positive $\Lambda$ there is no stationary lapse in the flat vacuum sector.

For small cells and small steps, $f=-u^2+O(u^4)$. Hence in proper time
$$J\longrightarrow\int[-3a\dot a^2-\Lambda a^3]dt,\qquad
\left(\frac{\dot a}a\right)^2=\Lambda/3.$$
The latter follows using the lapse equation, with $\phi/R=u^2+O(u^4)$. Varying the scale also gives $2a\ddot a+\dot a^2=\Lambda a^2$. On the positive branch the flat metric has $a(t)=a_0\exp(\sqrt{\Lambda/3}\,t)$ and $\ddot a/a=(\dot a/a)^2$. These give the time-space and space-space curvature of a constant-curvature flat slicing. The spatial torus is a periodic quotient, not the global closed de Sitter solution. The homogeneous ansatz excludes anisotropy and the nonuniform constraints.

For $V=a^3$ the limiting Lagrangian including its normalization is $-\dot V^2/(24\pi G_0 V)-LV$. Legendre transformation gives
$$H_{\rm geom}=-6\pi G_0 Vp_V^2+LV.$$
This independently recovers the sign and normalization used in [the earlier volume reduction](BACKWARD_FROM_N13.md). The inverse-volume ordering term in that note requires quantization data. The classical slab calculation does not fix it.

## Two different numerical questions

**Free endpoints.** [growth_free.py](growth_free.py) sets a clock step $\Delta t=0.5/m$ and starts one block at $0.8/m$ in the stated units. The dimensionless refinement parameter $m$ in this test controls step and block widths. Only the first nontrivial endpoint is found from the lapse equation and a choice of sign. At each subsequent time use
$$\partial_b J(a_{i-1},a_i,\tau)+\partial_a J(a_i,a_{i+1},\tau)=0.$$
The code solves this scalar equation for the next endpoint. It does not use the exponential or a prescribed final width. The vacuum term stays in the equation. Once a block is twice its initial width, replace it with eight of half its current width. The subdivision leaves global volume and width unchanged. At the joint the sum of the eight derivatives brings a factor $8/2=4$. Divide the stored old endpoint momentum by four. This operation limits the loss of spatial resolution in the earlier fixed-grid calculation. It assumes compatible cut subdivisions and keeps only their scale mode.

The lapse is a separate diagnostic after the first step. Its dimensionless residual is $|24\phi/R-\Lambda(a^2+b^2)|/[3(a^2+b^2)]$ in the numeric units. The finite mesh does not solve both variations exactly. At $m=256,\Lambda=3$ the maximum residual is $4.94\,10^{-6}$. Changing the starting width from $0.4/m$ to $1.2/m$ at $m=128$ gives mean rates from 0.999998 to 0.999964. The wider-grid run needed a larger root iteration limit, raised from 100 to 400 at unchanged tolerance. The complete rerun reproduced all four original tables.

**Independent null path on the resulting metric.** In each flat block a right-moving ray has unit speed relative to the block center. If its local fractional position is $z$, its distance to the right wall is $(1-z)a$. The wall moves at $u$, so the crossing is after $(1-z)a/(1-u)$. At a crossing use the same proper-time label in the next block. Between crossings the fractional advance over $d t$ is $(1+u-2uz)dt/(a+2u\,dt)$. The reference distance $(1-e^{-Ht})/H$ is evaluated only after the trace, using the initial spatial normalization and the universal cover. This checks geometry for an axial light ray. It is not a matter or wave calculation. In particular null paths are determined by the assumed metric coupling.

**Discrete capacity levels.** [growth_rate.py](growth_rate.py) instead fixes a small spatial grid edge $d=1/m^2$ for each resolution and takes endpoints $a=jd$, $b=(j+1)d$ for $j=m,\ldots,2m-1$. Each coarse tetrahedron now has the same spatial volume $d^3/6$ at both ends. Solve the lapse equation for the elapsed proper time of each step. At $2m$ reblock into eight identical cubes at $m$ with exactly the same physical small grid. Eight doublings are an extrapolation by identical blocks, not eight simulated independent universes. These tests condition on adjacent upward count levels. They measure the time required for those changes and their stationarity, not the probability of choosing them.

At $\Lambda=3$, width-doubling rates for $m=8,32,128,512$ are 0.993389, 0.999582, 0.999974 and 0.999998. Scale residuals use the absolute joined scale derivative divided by $3\Lambda a^2(\tau_{\rm in}+\tau_{\rm out})/2$ at the joint. The worst residual lies at reblocking. It falls from 0.0176 to 0.000271 over that sequence. It would be incorrect to claim exact stationarity at finite size.

## How this relates to the earlier simulation

In [the earlier memory model](LIVE_PROOF.md) the dimensionless birth parameter was $b_{\rm old}$ per volume unit and tick. The positive growing eigenvalue is $e^{3H\Delta t}$ where, writing $z=e^{-3H\Delta t}$,
$$b_{\rm old}=\frac{1-z}{3z+z^3+3z^2/(1-z)^2}.$$
Equating this exponent to the angle result gives a definite conversion from a positive vacuum density to the old parameter. At small step,
$$b_{\rm old}\sim 9(H\Delta t)^3=\sqrt3\,\Lambda^{3/2}\Delta t^3.$$
The $3/2$ power refers to the effective rate parameter in that memory kernel. It is not the probability for the 14-site switch. Actual growth of active sites at fixed density is $\dot N=3HN$. A front that continues adding volume after its first appearance has a different event count.

The [stored comparison](growth_memory.csv) solves the old characteristic equation from its original birth input for the four main resolutions before reading the measured means. The fractional difference from the archived rates is 0.0144–0.0164 percent. This confirms the original root calculation. Assigning $\Lambda=3H^2$ from that root is a conversion, not an independent precision prediction. With all auxiliary slots initially empty the first volume ratio is $1+3b_{\rm old}$. The largest run gives 1.00002649 versus 1.03011820 for the pure growing mode. A one-mode stationary branch cannot reproduce the full transient. The old memory, overlap, noise, exchange and matter propagation have not been derived by this calculation.
