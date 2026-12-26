# Allowing unequal rates in three directions

[Main result](GROWTH_BRIDGE.md) · [Calculation](growth_shear.py) · [Time series](growth_shear.csv) · [Output](growth_shear.txt)

The equal-width calculation cannot tell whether different directional expansion rates converge. This additional check allows three independent widths in a homogeneous rectangular block. It probes small shear without including spatial variations.

For widths $a_i,b_i$ set $u_i=(b_i-a_i)/(2\tau)$ and use cyclic triples $(i,j,k)$. The same end and side angle count as in [the common-width calculation](GROWTH_ANGLES.md) gives the real action in units of $1/(8\pi G_0)$,
$$
J=\sum_{cyc}\left[-2(b_j b_k-a_j a_k)\operatorname{atanh} u_i
+2\tau(a_i+b_i)\sqrt{1-u_j^2-u_k^2}\arcsin\frac{u_ju_k}{\sqrt{(1-u_j^2)(1-u_k^2)}}\right]
-\Lambda\int_0^\tau\prod_i(a_i+2u_i t)\,dt .
$$
For the volume integral Simpson's rule is exact on the cubic. Continuing back to Euclidean time and using widths (2,2.1,2.3) to (2.4,2,2.6) over 1.8, the signed action agrees with the explicit triangulation within $2.14\,10^{-14}$. The first diagnostic incorrectly used a full turn at the two open ends. Correcting the independent check to the half-turn prescribed by Q.11b resolved that discrepancy. The symmetric solver already used half-turns.

In the refinement limit set $a_i=a\exp(\beta_i)$ with $\sum_i\beta_i=0$. Expanding the angles first gives the kinetic part $-\sum_i a_i\dot a_j\dot a_k$. Thus
$$8\pi G_0\,\mathcal L=a^3[-3H^2+\tfrac12\sum_i\dot\beta_i^2-\Lambda].$$
The anisotropic coordinates are cyclic. Their traceless momenta are conserved, $a^3\dot\beta_i=\text{constant}$. On the expanding branch the difference between two directional expansion rates falls as inverse volume. The constraint becomes $3H^2=\Lambda+\sum_i\dot\beta_i^2/2$. For positive vacuum the extra term dilutes as $a^{-6}$, yielding the same late expansion law. A constant axis ratio can remain. A periodic universe need not forget its initial aspect ratio.

For the finite calculation use $\beta=(x,-x,0)$ at each end. Exchange of the first two axes decouples it from the scale to first order. By permutation symmetry the other diagonal traceless mode has the same response. Compute second partials $A=J_{xx},B=J_{xy},C=J_{yy}$ with the second endpoint labeled $y$, using 40 decimal digits and differences of size $10^{-12}$. The linearized stationarity equation advances the next reading by
$$x_{i+1}=-[B_{i-1}x_{i-1}+(C_{i-1}+A_i)x_i]/B_i.$$
A split divides the previous shear momentum by eight, since the eight children carry the same dimensionless shear. This differs from the width derivative. The evolution uses the same freely solved isotropic background at $\Lambda=3$.

| Refinement | Last interval rate / first interval rate at time 2 | Continuum interval ratio | Final offset from a unit static offset |
|---:|---:|---:|---:|
| 8 | 0.011018 | 0.002990 | 1.026866 |
| 32 | 0.003084 | 0.002598 | 1.001555 |
| 128 | 0.002538 | 0.002508 | 1.000097 |
| 256 | 0.002501 | 0.002493 | 1.000024 |

The interval reference is $\exp[-3(2-\Delta t)]$ since the first and last velocity estimates are each over one whole interval. The two preparations are $(x_0,x_1)=(0,\Delta t)$ and $(1,1)$ in the linear response equation. The unit normalization describes an infinitesimal perturbation. The finite grid gives a small spurious response to a static offset. This converges toward zero at the tested times. No statement about all late times at fixed resolution follows.

Run python -B growth_shear.py beside growth_shell.py, growth_rate.py and growth_free.py with mpmath available in a new directory. The main table through 128 reproduced byte for byte. The extra 256 row uses python -B -c "import growth_shear as s; s.solve(256)". This calculation tests a homogeneous anisotropy of the classical saddle. It cannot answer whether microscopic link fluctuations produce a residual shear cost or whether local pockets disappear.
