# Expansion and local curvature in the effective model

[Simulation and scope](EXPANDING_WEB.md)

## Effective postulates

Take a finite periodic diamond graph with the four unit tetrahedral bond vectors and their negatives on opposite sublattices. A comoving site has accessible volume V in units of capacity, initially positive. Write $a_i=(V_i/\Omega)^{1/3}$, with $\Omega=4096$. Assign the metric $ds^2=-dt^2+4a(t,x)^2d\boldsymbol x^2$ in coordinates with unit reference bonds. The factor two in lengths gives the wave speed one half in the initial uniform lattice and leaves room for a stable explicit integrator.

For any stored quantity Y exchange with neighbours by

$$\tilde Y_i=Y_i+\sum_{j\sim i}\frac{\mu(Y_j-Y_i)}{4\max(1,a_i,a_j)^2},\qquad 0\le\mu\le1/2.$$

This is a symmetric stochastic matrix at each step. The sums are conserved. Falling exchange reflects increasing distance in the chosen coordinates. The three-dimensional connectivity, synchronous clock and scalar form of the spatial metric are inputs. The fields V and the pending contributions are continuous coarse variables. Birth counts are integers.

The state $Y=(V,P,Z,U,W)^T$ starts with four empty memory slots. After exchange, independently draw $B_i$ from a Poisson law of mean $b\tilde V_i$ and update each site by

$$
V'=\tilde V+3B+3\tilde Z+\tilde W,\quad
P'=\tilde P+B,\quad
Z'=\tilde Z+\tilde P+B,\quad
U'=B,\quad W'=\tilde U .
$$

One birth, with no secondary births, produces the aggregate increments $m_1=3,m_2=3,m_3=7$ and $m_s=3(s-1)$ thereafter. This is the [isolated sheet response](BIRTH_FRONT_RESULT.md). Its status here as physical volume, its unlimited duration and the addition of overlapping responses are new assumptions. The unbounded reservoir and positive feedback select growth. The stochastic transition is irreversible. Recording the random sequence suffices for replay and does not make it a unitary history sum.

## How the rate is fixed

With births replaced by their conditional means the on-site matrix after exchange is

$$M=\begin{pmatrix}
1+3b&0&3&0&1\\
b&1&0&0&0\\
b&1&1&0&0\\
b&0&0&0&0\\
0&0&0&1&0
\end{pmatrix}.$$

The conditional mean of the total state is exactly M times the previous total state. Every coordinate communicates with the volume coordinate and the volume has a self-loop. For $b>0$ the matrix is primitive, with positive leading eigenvectors and a simple leading eigenvalue $\lambda>1$. Write $u=\lambda^{-1}=e^{-3H}$. Substitution of the growing eigenmode into the volume increments gives

$$1-u=b\sum_{s\ge1}m_su^s=b\left(3u+u^3+\frac{3u^2}{(1-u)^2}\right).$$

The left side decreases and the right increases strictly on $(0,1)$, so there is one solution. This is computed before the simulation. As b decreases to zero the leading relation is $(3H)^3\sim3b$. Thus $H\sim(b/9)^{1/3}$. The spatiotemporal scale is set by b and the unit tick. It is not a prediction of the observed cosmological constant.

## Why one noisy history also approaches that rate

The following argument concerns the mathematical process on any fixed finite graph in exact arithmetic. It does not require spatial homogeneity.

1. Let $v_t$ be the minimum volume. It never decreases, since every exchanged value is a convex combination and all contributions are nonnegative. Couple the Poisson draws to independent draws of mean $b v_0$ by thinning. With a fixed positive probability in every tick all sites have at least one such birth. The strong law gives an eventual linear lower bound on $v_t$ almost surely. This is an asymptotic bound and can give a very poor estimate of the transient on a large graph.
2. Conditional Poisson lower tails for any site falling below half its mean are bounded by $\exp(-bv_t/8)$. They are summable almost surely by the preceding bound, with a finite union over sites. Conditional Borel–Cantelli implies that eventually every site receives at least half its mean each tick. Hence $v_{t+1}\ge (1+3b/2)v_t$ eventually. Exchange off-diagonal row sums are then exponentially small. The same tail argument with relative tolerance $v_t^{-1/4}$ makes all relative birth errors exponentially small eventually.
3. Let $l$ be a positive left Perron vector. Measured in the norm $\max_i l^T |Y_i|$, conditional birth errors at each site are bounded by a summable relative error times the exchanged norm. Exchange itself cannot increase the maximum norm for these nonnegative states. Divide the state at tick t by $\lambda^t$. Its norm is bounded above by a finite product of $1+\epsilon_t$ times a finite starting norm. The minimum normalized positive projection $l^TY_i/\lambda^t$ is bounded below by an eventually positive product of $1-\epsilon_t$ times its positive value at some finite tick. Here $\epsilon_t$ absorbs a fixed constant multiplying the maximum relative birth error.
4. In the normalized recurrence the difference from applying $M/\lambda$ independently to each site is now absolutely summable. This follows from the uniform bound and the two summable perturbations, exchange and birth noise. The Perron projection at each site converges by summability. The complementary part tends to zero by convolution of a summable forcing with an exponentially decaying matrix power. The lower bound makes the limiting coefficient strictly positive.

Consequently, almost surely at every site for fixed finite graph,

$$V_i(t)=\lambda^t(c_i+o(1)),\qquad a_i(t)=e^{Ht}(A_i+o(1)),\qquad c_i,A_i>0.$$

Each site's log growth tends to H. The constants need not coincide. A fixed pattern of relative length variation can remain. The model does not in general homogenize comoving coordinates.

## The precise sense of the de Sitter limit

Interpolate $\log a$ with fixed smooth periodic spatial basis functions reproducing constants and a local twice continuously differentiable time interpolation reproducing affine functions. One choice is a finite smooth spatial partition of unity that interpolates the sites, with piecewise quintic Hermite time interpolation using centered first and second differences. On a fixed finite graph the preceding result gives $\log a=Ht+F(x)+o(1)$ with the corresponding differentiated remainder tending to zero through second order. Therefore the local expansion $h=\partial_t\log a$ tends to H, its derivative tends to zero and every physical spatial derivative brings a factor $1/(2a)$.

For this metric the extrinsic curvature is pure trace. In an orthonormal frame, the temporal sectional block is $-(\dot h+h^2)I$. Its mixed block contains the physical gradient of h. The spatial block in the dual bivector basis is

$$h^2 I+\frac{(\operatorname{tr}P)I-P}{4a^2},\qquad
P_{ij}=-\partial_i\partial_j\log a+\partial_i\log a\,\partial_j\log a-\tfrac12\delta_{ij}|\nabla\log a|^2.$$

These expressions follow by inserting the conformal spatial metric into the spatial Ricci formula and the Gauss and Codazzi equations. The mixed terms vanish and the temporal and spatial blocks tend to $-H^2 I$ and $+H^2 I$. This is local constant positive spacetime curvature with Lorentzian signature. It is a late-time limit of the specified effective interpolation. A periodic spatial domain is not globally the complete de Sitter manifold. Neither refinement of the microscopic graph nor convergence of any quantum measure follows from this argument.

For the numerical reconstruction I replace temporal derivatives by centered differences of log scale. The twelve same-sublattice two-step displacements determine a quadratic least-squares fit for the three spatial derivatives and six Hessian components. The design recovers quadratic polynomials exactly. Reversing all directions at the other sublattice leaves the diagnostic unchanged. In [the tensor output](live_tensor.csv) the squared pointwise error is

$$\frac{3(\dot h+h^2-H^2)^2+
\left\|(h^2-H^2)I+((\operatorname{tr}P)I-P)/(4a^2)\right\|_F^2+
|\nabla h|^2/a^2}{6H^4}.$$

This positive diagnostic sums component squares in the chosen orthonormal comoving frame. It is not an indefinite Lorentz contraction. Total is the square root of the volume-weighted mean of this quantity.

## Independent scalar propagation

Use a comoving canonical momentum $p_i=a_i^3\dot\phi_i$. The two real quadratures are combined into a complex field. The force is

$$\dot p_i=\frac38\sum_{j\sim i}\frac{a_i+a_j}{2}(\phi_j-\phi_i).$$

The tetrahedral second moment is $4I/3$ so the graph Laplacian in unit bond lengths is $6(P_{\rm walk}-I)$. The force approximates $\nabla\cdot(a\nabla\phi)/4$. Opposite bond forces cancel. I kick p by half a step at launch and by one step at subsequent ticks, then drift the field with the average of the two adjacent $a^3$ values. This propagates a test field on the recorded geometry. There is no feedback into the births.

Launch a plane wave of comoving wavenumber $k=\pi\sqrt3 n/L$ in a crystal-axis direction. The graph averaging operator acts on the wave with eigenvalue $\cos(\pi n/L)$, verified at every site. The initial field coefficient is 1 with derivative $-ik/(2a_i)$ locally. At launch define $x_0=k/(2H a_{\rm global})$. The homogeneous continuum reference uses $x=x_0 e^{-H(t-t_0)}$ with no later refitting. The wave equation becomes $x^2\phi''-2x\phi'+x^2\phi=0$. Define

$$f(x)=\cos x+x\sin x,\quad g(x)=\sin x-x\cos x,\quad
A=\frac{\sin x_0}{x_0}-i\frac{g(x_0)}{x_0^2},\quad B=-\frac{\cos x_0}{x_0}+i\frac{f(x_0)}{x_0^2}.$$

Then $Af+Bg$ is 1 at launch with derivative i in x and tends to A as x tends to zero. The final complex error is $|C_{\rm last}-A|/|A|$ for the projected mode C. The leakage compares the RMS of the field orthogonal to the launched mode with $|A|$. The measured wave agreement tests the scalar implementation and the effect of the actual inhomogeneities under this assigned propagation law. It does not establish a microscopic speed of light or the dynamics of gravitational waves.
