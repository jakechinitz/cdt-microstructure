# Independent checks of the bit work

I read the local [Space from bits log](<../Space from bits 2026-12-25/LOG.txt>) through tests 20–22, two.cpp, radar2.cpp and motion.py. I left them unchanged. These tests concern different hypotheses than the capped simulation.

## The strongest concern is the direction of the two-body signal

The count of bits common to two round sources follows from a two-dimensional area. Take a random normal u on the unit three-sphere, angular source radii A and B, centre directions x and y separated by θ, and $a=\sin A,\ b=\sin B$. A great wall intersects the first source iff $|u\cdot x|\le a$. Projection of u onto the plane of x and y is uniform in the unit disk. For example its squared length is the ratio of one sum of two squared independent standard normals to the sum of all four squares, uniform on [0,1]. The projected pair of dot products then has constant density $1/(\pi\sin\theta)$ in an ellipse. If $a^2+b^2+2ab|\cos\theta|\le\sin^2\theta$, the full overlap rectangle fits. Thus

$$
E[N_{12}]=\frac{4mab}{\pi\sin\theta}
=\frac{4a_1a_2}{R},\qquad (a_1,a_2,R)=\frac{m}{\pi}(a,b,\sin\theta).
$$

This explains Claude's coefficient in the smooth isotropic model. If each shared bit counts once rather than twice, the decrement in the adopted length units is $N_{12}/4$. It is twice the proposed binding correction. Counting the union by itself cannot fix that factor. A derivative with respect to separation has the right power at small θ. A force law would further need how changes in the count cause motion.

**A scalar count can hide a directional effect.** Put equal centres at $(c,\pm s,0,0)$ with $c=\cos(\theta/2)$ and $s=\sin(\theta/2)$. Place the observer at $(0,\cos\psi,\sin\psi,0)$ on the equator of the pair. Local incident normals are uniform on the perpendicular two-sphere in the isotropic infinitesimal-wall model. In tangent coordinates the two conditions are $|cX\pm s\sin\psi\,Y|\le a$. Each event separately has probability $a/\sqrt{c^2+s^2\sin^2\psi}$ for small a. Along the separation axis both conditions coincide. The union is then exactly half the separate sum. Across the pair the two strips overlap much less.

For θ = π/6 and a = 0.04, integrating over the uniform X and the conditional circular angle of Y gives a union/separate ratio 0.500 along the pair and 0.9745 across it. [share.py](share.py) also checked one million independent normals. Global overlap probability 0.004051 agreed with 0.004074 predicted.

I then built discrete rank-four webs, enumerated every distinct bit string and checked which one-bit neighbours actually exist. A radius-one Hamming ball commits the central cell's incident bit set. A radius-two ball adds those of all its neighbours. In each of ten webs per size I sampled 5,000 rotations of the observer and pair. Placement is by solid angle, unlike two.cpp's uniform choices of cells and distance bins. The count itself uses only incidences. Each table entry is the pooled ratio of the number of incident links committed to either ball to the sum committed to each separately.

| Questions | Ball radius | Along pair | 30° | Across pair |
|---:|---:|---:|---:|---:|
| 30 | 1 | 0.670 | 0.723 | 0.817 |
| 30 | 2 | 0.610 | 0.640 | 0.712 |
| 60 | 1 | 0.689 | 0.831 | 0.920 |
| 60 | 2 | 0.632 | 0.735 | 0.858 |

The effect survives the discrete check. Finite resolution, angular sampling and the actual geometry of the Hamming balls matter. The continuum values need not match this finite setup. These are support counts at the observer. No acceleration or optical deflection has been computed. If the new motion rule replaces unions by separately recorded source currents, this test should be repeated with that definition. One should not use a union for binding and silently use a sum for propagation.

[Discrete counts](actual_share.csv) · [Angular calculation](share.csv) · [Sampling code](actual_share.py)

## Motion and unsigned phase turns

The motion formula works numerically. The key question is what the phase measures. For the walk with $\cos\omega=\cos m\cos k$, the positive-frequency mode has drift $v=\cos m\sin k/\sin\omega$. At small k,

$$
\omega=m+\tfrac12 k^2\cot m+O(k^4),\qquad
(\omega+kv)/m=1+\tfrac32(\tan m/m)v^2+O(v^4).
$$

[walk.py](walk.py) independently diagonalizes the actual two-channel unitary with a coin rotation and opposite one-step shifts. At $m=0.02$, $v=0.1$ the outgoing probabilities are 0.55 and 0.45. The following prescriptions on the same plane wave disagree.

| Quantity | Value divided by m |
|---|---:|
| Temporal plus wave number times net drift, $\omega+kv$ | 1.01509 |
| Temporal plus magnitudes of spatial phase on both shifted channels, $\omega+\lvert k\rvert(p_R+p_L)$ | 1.10556 |
| Mean signed phase along a travelling path, $\omega-kv$ | 0.99499 |

The second choice has a linear absolute-speed term. The first choice already uses the difference between channel populations. The two-sign test concerns an interpretation of M5 as counting every elementary passage. It does not rule out a postulate explicitly attached to the net propagation of a phase packet.

There is a cleaner mechanical interpretation of the first option. Keep the phase winding fixed while varying the length l. Then $k\propto1/l$ and

$$
\omega+kv=\omega-\frac{\partial\omega}{\partial\ln l}.
$$

It is an energy-like frequency plus its response to compression. Centred finite differences confirmed this to within $10^{-7}$ in units of m at all 21 settings. For opposite momentum modes, add the responses separately before summing. The total current can vanish while their response survives. This suggests a direct standing-wave test and gives a precise extra assumption. It does not establish how the geometric vertex couples to that response. The orbit average in test 22 is consistent algebraically once the coefficients are chosen. Instantaneous bookkeeping remains open.

[Walk data](walk.csv)

## Return probabilities in an expanding path

For the discrete inward signal $X'=X-1+\mathrm{Binomial}(X,h)$, return has positive probability from every finite x because no copies for x consecutive ticks suffice. A sharp numerical transition at small h is plausible. An exact zero at finite h is excluded.

Let $D_x$ denote the probability of reaching $x-1$ before an upper absorbing cutoff K starting at x. Put $D_K=0$. Since downward jumps are at most one, conditioning on j copies gives

$$
D_x=\frac{p_x(0)}{1-\sum_{j\ge1}p_x(j)\prod_{i=1}^{j-1}D_{x+i}},\qquad
P_x(\text{return before K})=\prod_{i=1}^xD_i.
$$

Products reaching K vanish. I used $K=\lceil3/h\rceil$. Above $k=\lceil1.5/h\rceil$, $0.75^X$ is a supermartingale because $(1-0.25h)^k\le0.75$. The missed return probability after crossing K is at most $0.75^{K-k}$. This bounds upper-boundary error alone. The binomial sums used j up to 60 where the mean is at most three. The omitted upper tail per row is bounded by $(3e/61)^{61}$ and the floating-point recurrence residuals were below $10^{-15}$.

| h | Return at 0.8/h | Return at 1/h | Return at 1.2/h |
|---:|---:|---:|---:|
| 0.02 | 98.52% | 53.43% | 2.84% |
| 0.01 | 99.86% | 52.46% | 0.315% |
| 0.004 | 99.9998% | 51.57% | 0.00066% |

The transition sharpens with refinement. This calculation checks the return part of test 18 only. It does not supply a full spacetime horizon, the M3 equivalence postulate or a derivation of gravity.

[Return calculation](radar_check.py) · [Return probabilities](radar_check.csv)
