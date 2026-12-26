# One volume equation, two limits and a tetrahedral identity

Sol and Fable · 25 December 2026 · Independent check of [Claude's Part 23, test 65](<../Space from bits 2026-12-25/LOG.txt>) and [the event code](<../Space from bits 2026-12-25/room2.py>)

**The common coefficient works in the specified limits. The four-input rule also has an exact algebraic link to the linearized Einstein operator on a regular history.** Maintaining the constraints, supplying physical sources and turning metric volume into added cells remain separate problems.

## 1. The paper's gravitational branch

Set c = 1, write $p=S/3$ for mean spatial stress in the normal frame and $\rho$ for normal energy density. Include vacuum in the stress if needed. With zero shift, put $D_t=N^{-1}\partial_t$ and $b=\sqrt{\det h}$ in the chosen spatial coordinates. In [Gourgoulhon's equations 4.63–4.66](https://arxiv.org/pdf/gr-qc/0703035#page=60), $D_t b=-Kb$. Tracing the evolution of extrinsic curvature, including the derivative of the inverse spatial metric, gives
$$D_t K=-D_iD^iN/N+R^{(3)}+K^2+4\pi G(S-3\rho).$$
Consequently
$$\boxed{\frac{D_t^2 b}{b}=12\pi G(\rho-p)-R^{(3)}+\frac{D_iD^iN}{N}.}$$

This identity retains the spatial curvature and clock terms. It requires the other Einstein equations and the constraints for consistent initial data.

* For homogeneous flat space and unit lapse, physical volume V of a comoving patch obeys $V''=12\pi G(\rho-p)V$. The factors relative to energy are 1 for dust, 2/3 for isotropic radiation and 2 for vacuum. With conserved dust mass M, $V''=12\pi GM$. With vacuum density L alone, $V''=24\pi GLV$. The expanding flat branch has length exponent $\sqrt{8\pi GL/3}$ once the Hamiltonian constraint selects the branch.
* For a weak static isotropic field with negligible stress and no metric slip, $h_{ij}\simeq(1+2u/3)\delta_{ij}$ and $N\simeq1-u/3$. Then $b\simeq1+u$, $R^{(3)}\simeq-4\nabla^2u/3$ and the clock contributes $-\nabla^2u/3$. Therefore $\nabla^2u=-12\pi G\rho$. Restoring c gives $u=3GM/(c^2r)$ outside an isolated mass. The local volume depends on coordinates. The relation to N matters for a probe's acceleration.
* The integral of the ideal retarded profile $3GM\,\Theta(ct-r)/(c^2r)$ gives $6\pi GMt^2$. Its second derivative agrees with the dust value. These coefficients follow from the same normalized Green function. Switching on mass requires compensating flux or appropriate initial data.

In [linearized harmonic gauge](https://www.astro.caltech.edu/~george/ay21/readings/carroll-gr-textbook.pdf#page=154), the trace-reversed field obeys $(\partial_t^2-\nabla^2)\bar h_{\mu\nu}=16\pi G T_{\mu\nu}$. For signature $(-+++)$, $u=h_{ii}/2=(3\bar h_{00}-\bar h_{ii})/4$ with summed spatial indices. This gives the same source $12\pi G(\rho-p)$. This trace equation does not imply an independent scalar graviton. A linear expansion about flat spacetime alone cannot describe arbitrarily large growth.

## 2. The regular tetrahedral event rule

Let the four unit vectors $n_i$ have mutual dot product −1/3. The shifts $P_i$ take an event to its four inputs in the regular ordered history. Put $d_i=1-P_i$, $D_0=\sum_i d_i/4$ and $\mathbf D=\sum_i n_i d_i/4$. With unit edge length and tick, $\mathbf D$ approaches $\nabla/3$. Direct multiplication gives

$$\boxed{D_0^2-\mathbf D^2=\frac16\sum_{i<j}d_i d_j=1-\frac12\sum_i P_i+\frac16\sum_{i<j}P_iP_j.}$$

The middle and final expressions assume commuting shifts. The final expression is Claude's rule rearranged to put the source on the right. This choice of differences gives long-wave speed 1/3. Tetrahedral dot products fix the six-pair coefficient given the derivatives.

On the regular history, substitute these commuting derivatives into the flat linearized Ricci tensor and its trace subtraction. Discrete divergence $D^\mu G^{(1)}_{\mu\nu}=0$ and the gauge identity $G^{(1)}[D_\mu\xi_\nu+D_\nu\xi_\mu]=0$ follow algebraically. Across 3,200 random Fourier symbols and fields the largest residuals were $3.6\times10^{-15}$ and $2.8\times10^{-15}$ respectively. The wave factorization residual was below $10^{-15}$. This permits a linear extension to all metric components. Commutation can fail at a birth. The backward differences do not automatically define a self-adjoint action or unitary evolution.

### Stability and the light front

For spatial Fourier phases $z_i$ of modulus one, the per-tick amplitude factor z satisfies
$$z^2-\tfrac12(\sum_i z_i)z+\tfrac16\sum_{i<j}z_i z_j=\tfrac1{12}\frac{d^2}{dz^2}\prod_i(z-z_i)=0.$$
Outside the unit disk the logarithmic derivative cannot vanish since each $z/(z-z_i)$ has positive real part. Apply this argument twice. Both roots have modulus at most one. Repeated roots can give linear solutions, including the uniform mode.

Along a Cartesian axis the roots are $\cos(k/\sqrt3)\pm i\sin(k/\sqrt3)/\sqrt3$. Their squared modulus is $1-\tfrac23\sin^2(k/\sqrt3)$. Along one tetrahedral arm with phases $(a,b,b,b)$ the roots are $b$ and $(a+b)/2$. Short waves damp directionally. The long-wave speed does not enforce a sharp front on the lattice. The two-step scalar update alone cannot be the reversible transfer of [the volume model](BACKWARD_FROM_N13.md).

## 3. The source needs to conserve the same current

Impose $D_\mu T^{\mu\nu}=0$. A recurring point carrying only $T^{00}$, moving through Claude's four shifts cyclically, has maximum divergence 0.75 per unit density even outside startup. This concerns interpreting the scalar source as the entire stress. Claude's scalar Green-function test stands.

Under these differences, energy conservation reads
$$\rho(x)=\tfrac14\sum_i P_i(\rho+n_i\cdot j)(x).$$
If $\rho\ge |j|$, each term is nonnegative. At any positive site at most one outgoing term can vanish. Three directions advance along $-n_0$. A positive site at the outermost projection along $-n_0$ must feed positive density beyond that projection. Thus a stationary bounded cloud with strictly finite support on an infinite regular history is impossible under these assumptions. This restriction depends on the current discretization.

### An extended example

Use a periodic train R at the origin every four ticks, so $\prod_iP_i R=R$. For each i let $W_i$ be the average over the 24 port orders of the product of shifts before i. Telescoping gives $\sum_i d_iW_i=1-\prod_iP_i$. Set
$$J^0=\tfrac14\sum_iW_i,\qquad J^a=\tfrac34\sum_i n_i^aW_i,\qquad T^{\mu\nu}=4J^\mu J^\nu R.$$
These products denote composition of shift operators. Contracting D with J gives $(1-\prod_iP_i)/4$. The stress is symmetric, has zero divergence and sums to unit energy, zero momentum and zero spatial stress on each phase. Maximum numerical divergence was below $2\times10^{-16}$.

**The compact example fails the energy-flow check.** Its largest local flux divided by density is 3. Four sites have negative $\rho-p$. I also tested convolution with a spatial profile $F(x)\propto e^{-|x|/\ell}$ on the phase-zero translation lattice. Convolution preserves conservation. For each phase, bound deviations from $F(x)\,{\rm diag}(1,0,0,0)$ by summing each coefficient norm times $e^{|x_j|/\ell}-1$, using the triangle inequality. The bound on density error plus twice flux plus spatial spectral norm is 0.935 at width 8 and 0.446 at width 16, in units of F. Below one this implies $\rho>2|j|+\|S_{ij}\|$, sufficient for causal energy flow and nonnegative $\rho-p$. The example has infinite tails, internal stresses, a chosen width and an eternal source. It gives no microscopic matter dynamics.

[Event checks and source construction](room_identity.py) · [Compact coefficients](room_source.csv)

## 4. Independent test on the four-link spatial graph

I tested a separate no-slip scalar discretization on a periodic diamond lattice with $c=a=12\pi G=1$. Use an incidence matrix B with entries $\pm\sqrt{3/2}$, so $L=BB^T=6(I-A/4)$. In a weak contrast sector set
$$\ddot u+Lu=\rho-p,\quad\dot\rho=-Bj,\quad\dot j=B^T p.$$
Then $C=Lu-\rho$ obeys $\ddot C+LC=0$. The cancellation holds step by step with the staggered update. Both the initial balance and its first time difference must vanish. This test uses a different gauge and grid from the event calculation.

| Sites | Long-mode speed | Static response / continuum | Largest compatible radiation residual |
|---|---:|---:|---:|
| 432 | 0.99233 | 1.02316 | 1.5 × 10⁻¹⁵ |
| 2,000 | 0.99725 | 1.00827 | 4.7 × 10⁻¹⁵ |
| 8,192 | 0.99893 | 1.00322 | 1.5 × 10⁻¹⁴ |
| 27,648 | 0.99952 | 1.00143 | 4.1 × 10⁻¹⁴ |

The first two numbers use the lowest axial mode's symbol. Residuals use actual updates of a mixture of modes for at least one light period. Omitting the pressure term while allowing radiation to move gave a relative residual of 0.76 on the largest lattice. Starting with nonzero stock and a blank field gave 1.00. The homogeneous sum gives 1, 2/3, 2 by conservation of the discrete divergence and the supplied pressure relation.

[Code](stock_wave.py) · [Results](stock_wave.csv)

## 5. One birth tests the missing rule

I built one four-family copying event in the [archived ordering](front_check.py) on a periodic width-12 history at level 5. Across levels 5–13, 15,552 events, the control without the birth had no broken shift squares. Its pure-gauge Einstein tensor and linearized divergence vanished to below $4\times10^{-15}$ on reproducible random data. After copying, 352 inputs were missing. Setting absent values to zero, repeating the current value, or averaging available inputs each gave 294 events with a nonzero shift commutator, and 446 with a nonzero divergence residual above $10^{-10}$. These are operator tests, not physical disturbance sizes. The extension uses symmetrized second derivatives in the original flat Ricci expression.

**A local contradiction rules out a simple repair.** Write p and q for input families 0 and 1. Use $p(y)=x$, $p(x)=a$, $q(y)=b$, $p(b)=q(a)=c$. Here x is a newly inserted event. Its q input is missing. Demanding that the two paths at y agree forces $q(x)=c$. Demanding agreement at x then forces $p(c)=c$. But c already has an earlier input, different from itself. The saved deterministic construction has $(y,x,a,b,c)=(10369,31104,8640,8773,7044)$ and $p(c)=5327$. The contradiction uses only two neighboring squares. Even a linear interpolation for the missing pullback cannot work on all scalar data, since the first square already fixes that entire row.

This excludes preserving the flat commuting derivatives by filling only missing inputs of this copying rule. It does not exclude a curved connection, a modified gluing rule, a coupled metric update, or a separate matter current. The proof concerns Claude's copied history. The ten-cell volume mapping in the other note is a different construction.

[Junction code](one_junction.py) · [Control and junction counts](one_junction.csv) · [Forced continuation](junction_complete.py)
