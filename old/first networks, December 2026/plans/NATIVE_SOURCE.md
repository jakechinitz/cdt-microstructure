# The ordered web and the missing half of the binding calculation

Independent review of the local Space from bits log, tests 29–31, pairs.py, source.py and bitcheck.py. The results below apply to the specified static weak-field model. No original file was edited.

## 1. The weak-source result reproduces

I built the two native sublattices with integer coordinates, using the four bond displacements $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$ divided by $\sqrt3$ from the first sublattice. I eliminated the second sublattice by a Schur complement and solved for the relevant columns of the inverse on the 174,023 sites inside the radius-40 boundary. This dispenses with the outer padding. For two sources only a symmetric two by two response matrix remains. I solved these two coupled nonlinear equations directly. The linear field residuals were below $10^{-10}$. [Code](native_check.py) and [all nine comparisons](native_check.csv).

Let $L=I-A/4$ with zero boundary, $\phi$ the local occupied share, $q=\sqrt{1-\phi}$ the clock rate, b the bare source amount and $t_i=b_i q_i$ the actual source. The tested law is $L\phi=t$. Denote the restriction of $L^{-1}$ to the source sites by G, unrelated to Newton's constant. In particular $\phi_{\rm sites}=Gt$. If both b values scale to zero together,

$$
t_i=b_i-\tfrac12 b_i\sum_j G_{ij}b_j+O(b^3).
$$

After removing each source's isolated response, the loss in the sum of active amounts is $b_1b_2 G_{12}$ to second order. The two halves add by reciprocity. This also explains why the first-order amounts add even in a many-source experiment. No counting of overlapping sheets is needed for either statement.

With distance in unit bonds, the low-frequency eigenvalue of L is $1-|\frac14\sum e^{ik\cdot d_j}|=|k|^2/6+O(|k|^4)$ by the four tetrahedral directions. Each site represents volume $8/(3\sqrt3)$. The infinite-volume continuum coefficient of the Green function is therefore $C=4/(\sqrt3\pi)=0.735105$. Matching the same finite sphere and radial range as Claude gives 0.741581. I used that finite coefficient throughout the table. The box correction uses the continuum spherical Green function for displaced sources. The actual lattice Green matrix was computed independently.

## 2. Keep the two normalizations separate

Use the stated static convention $q^2=1-a/r$, hence $a=2G_N M/c^2$ in the [Schwarzschild comparison](https://assets.press.princeton.edu/chapters/s4-10772.pdf#page=34). The magnitude of [Newtonian pair energy](https://nebula2.deanza.edu/~lanasheridan/2A/Phys2A-Lecture34.pdf#page=21) is $G_N M_1M_2/r$. In a-units this becomes $a_1a_2/(2r)$ after multiplying by $2G_N/c^4$. Test 19 explicitly used this half. Test 30 compares against $a_1a_2/r$, the source reduction needed in the earlier orbital bookkeeping. These are different observables.

| Bare source each | Separation | Active loss / test 30 | Active loss / Newton energy | Stationary energy loss / Newton |
|---:|---:|---:|---:|---:|
| 0.05 | 4.619 | 1.024 | 2.049 | 0.979 |
| 0.05 | 9.238 | 1.034 | 2.068 | 0.989 |
| 0.05 | 15.055 | 1.038 | 2.076 | 0.993 |
| 0.005 | 4.619 | 0.987 | 1.974 | 0.982 |
| 0.005 | 9.238 | 0.995 | 1.990 | 0.991 |
| 0.005 | 15.055 | 0.999 | 1.997 | 0.994 |

Both reference columns use the same finite boundary correction. The original six corrected ratios reproduce. The remaining percent-level offset has a spatial discretization and boundary component. The table's last column uses the following additional interpretation.

## 3. One stationary energy supplies the half

Assume a quadratic field cost, normalized so a unit of bare matter has rest energy one and the leading energy response to occupied share is $-\phi/2$. Integrating the required source equation then gives

$$
\mathcal E[\phi,b]=\tfrac14\phi^T L\phi+
\sum_i b_i\frac{2+(1-\phi_i)^{3/2}}{3}.
$$

Differentiation gives exactly $\frac12(L\phi-bq)$. For positive b and shares below one the Hessian is positive definite with the fixed boundary. At the stationary solution,

$$
\mathcal E_*=\sum_i b_i-\tfrac14 b^TG b+O(b^3).
$$

Subtract the two isolated energies to remove self-interactions. The pair term is $-b_1b_2G_{12}/2$. The factor comes from the positive field cost. All three weak-source energy ratios in the table are within 2% of their finite-sphere target. This identifies a candidate energy whose equilibrium equation is the one already being simulated. It does not establish that this functional is the conserved energy of the four-dimensional vertex or that its value is the distant source strength. Neither motion nor backreaction has been solved here.

## 4. A discriminating test for the clock

If one also demands that the marginal cost of adding bare matter be exactly its local clock q, the proposed functional gives $(2+q_i^3)/3$ instead. The difference is $(q_i-1)^2(q_i+2)/3$, invisible at first order.

There is a stronger obstruction under that extra demand. At fixed geometry let $H=G^{-1}+\mathrm{diag}(b_i/(2q_i))$. Differentiating the original equilibrium equation at the sources gives

$$
\frac{\partial q_i}{\partial b_j}=-\frac{q_j}{2q_i}(H^{-1})_{ij}.
$$

For coupled sites with different clock rates this is not symmetric. No twice differentiable energy of independent bare amounts can have this q as its exact gradient on that open set. At the shortest separation I checked bare strengths 0.05 and 0.0125. The ratio of opposite derivatives was 1.0635. At 0.2 and 0.05 it was 1.2808. Centred finite differences agree with the matrix derivative to better than $10^{-7}$. [Test](source_reciprocity.py) and [data](source_reciprocity.csv).

An exact condition for a future theory is available. With the same quadratic field term and a matter term $\sum b_i q(\phi_i)$, stationarity reads $L\phi=-2bq'$. For the source and energy per added bare amount to use the same q, one needs $-2q'=q$. With q(0)=1 the unique solution is $\exp(-\phi/2)$. Alternatively a square-root clock in that matter energy would yield a source $b/q$. Both change physics beyond the weak limit. Nothing in this check selects either change. A full model could have additional variables or a different definition of the bare amount. Test 30 alone does not require the marginal-cost condition.

## 5. What is exact in the ordered bit representation?

For integer x with sum zero or one, moves alternate between incrementing a coordinate and decrementing one. For any target y, the counts of required positive and negative changes differ by precisely the difference of the two sums. One can always order the required changes alternately, starting in the permitted direction, without overshoot. Hence graph distance is exactly the sum of absolute coordinate differences. This equals the Hamming distance over the integer thresholds. The embedding in tetrahedral directions is injective since the only null direction is a simultaneous shift of all four coordinates and the allowed sums differ by at most one.

Three thresholds on different coordinates can realize every pattern by compensating with the fourth coordinate. Four distinct coordinates with thresholds of total S would need S at most 1 for all yes and S at least 4 for all no. This is impossible. Repeated-coordinate thresholds are nested and already fail to realize all pairs. Thus the maximum number of independently answered questions is three. Fifteen of the sixteen patterns are attainable with threshold sum 1.

**B3 needs a qualification.** The literal complement at fixed bit names is absent. For the two questions $x_1\ge0$ and $x_1\ge1$, the pattern (yes,no) exists. Its opposite (no,yes) cannot exist. There is instead an exact graph symmetry $x\mapsto e_1-x$ which interchanges the two sublattices and complements the answers after relabelling threshold n on axis i by $(e_1)_i+1-n$. That is a different condition from complementary words on the same named questions. The distinction matters if one imports counting results which used literal complement closure.
