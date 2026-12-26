# From metric readings to the angular Hessian

[Summary and count rule](PATCH_RESULT.md) · [Verification output](<patch verification/verified.txt>) · [Signed area output](<patch verification/signed.txt>)

## The patch and the inverse measurement

Let $e_i$ denote a coordinate step in the four directed families of a regular event lattice. The tick is the sum of the four coordinates. The cut between two adjacent levels has four links per site, in the diamond arrangement. Put $E_i=\ell(1/3,\mathbf n_i)$ in length units with $\mathbf n_i$ unit spatial tetrahedral directions, $\mathbf n_i\cdot\mathbf n_j=-1/3$ for $i\ne j$. Then the event Gram matrix is
$$C g,\qquad C=4\ell^2/3,\qquad g=I+r\mathbf1\mathbf1^T,\qquad r_E=-1/6,\quad r_L=-1/3.$$
The calculations set $C=1$. Restore a factor $C$ in each physical area and $C^2$ in each four-volume. A unit event cube has 24 simplices given by the orders of the four increments. Each chain of five vertices has ten edges. Globally there are 15 nonempty subset directions $d$, with one squared length per direction per latest event. These diagonals are inferred measurements. The four primitive directions stay fixed. The auxiliary triangulation is an additional regulator choice.

A triangle is addressed by its latest event and two successive nonempty disjoint step sets $a,b$. There are $3^4-2\cdot2^4+1=50$ types per event. With $i=|a|,j=|b|$,
$$4 A_{ab}^2/C^2=ij(1+(i+j)r).$$
In Euclidean signature the values are $2/3,1,4/3$ with multiplicities 12,32,6. In real time the squared areas are signed Gram determinants. The 24 types with $i+j=3$ become null.

On one simplex take its ten values $y_h=4A_h^2/C^2$ and ten components of the local metric in the event basis, diagonal entries followed by upper off-diagonal entries. If $B$ has the two consecutive triangle increments as columns then $y=\det(B^Tg B)$. Its derivative is
$$dy=\operatorname{tr}(\operatorname{adj}(B^Tg B) B^T\,dg\,B).$$
For the reference chain and triangles in lexicographic vertex order, [patch_bridge.py](patch_bridge.py) gives
$$\det J=1024r(3r+1)^2(4r+1)^2,\qquad\det J_E=-128/27.$$
Consequently the ten Euclidean areas suffice locally, including at finite small departures from the reference. Solve on the nearby branch, infer the ten lengths and require the same six lengths on each shared tetrahedron. Arbitrary ten-tuples on different simplices generally fail this comparison. The remaining condition if using the particular ten-field lift below is membership in its image.

At $r_L$ the single-simplex signed-area Jacobian has rank eight. For a **common affine metric** the following ten non-null types together have determinant $1024/243$, with masks 1,2,4,8 denoting the four steps.
~~~
(1,2) (1,4) (1,8) (1,14) (2,4) (2,8) (2,13) (3,12) (4,8) (4,11)
~~~
This reads a uniform real-time block and by continuity its slowly varying leading symbol. It does not invert arbitrary varying data. See [signed_areas.py](signed_areas.py).

## A finite, local lift

Use head-indexed fields, with $z_i$ translating one step into the past and $D_i=1-z_i$. Write $h$ for the symmetric metric perturbation, for example $h=gB+B^Tg$ for a small change of the coframe. Frame changes with $gB$ antisymmetric vanish exactly at this order. A finite local frame rotation acting on the original coframe leaves its Gram matrix unchanged.

For mask vector $d$, define $F=1-\prod_{i\in d}z_i=\sum_m F_m$, with $F_m=(-1)^{m+1}\sum_{U\subseteq d,|U|=m}\prod_{i\in U}D_i$. Use polynomial derivatives with respect to the four $D_i$. Assign the change in dimensionless squared length as $\Delta s_d=R_d:h$ with
$$R_d=dd^T+\sum_{m\ge2}
\left[\frac{d(\nabla F_m)^T+(\nabla F_m)d^T}{m}
-\frac{(d\cdot D)\nabla^2 F_m}{m(m-1)}\right].$$
Euler's homogeneous-polynomial identity gives $R_dD=dF$ term by term. Thus a coordinate displacement $h=D\xi^T+\xi D^T$ produces exactly $2d\cdot(\xi_{\rm head}-\xi_{\rm tail})$ in the linearized squared length. Here $\xi$ has a lowered index. The prescription is local and permutation covariant. Singles give $h_{ii}$ and pairs give $z_jh_{ii}+z_ih_{jj}+2h_{ij}$. They invert without a division by a wave number. The other five lengths are now prescribed. [patch_exact.py](patch_exact.py) proves the polynomial identities for all 15 masks. This is one completion, with higher-derivative freedom.

For precision about the leading term, at first order in $D$,
$$R_d:h=(1-d\cdot D/2)d^T h d+d^T M d+O(D^2 h),$$
$$M_{ij}=(D_i+D_j)h_{ij}/2-(D_i h_{jj}+D_j h_{ii})/4.$$
The first factor shifts to the edge midpoint. The second term is common to all masks as a change of metric. The assembled midpoint kernel below has zero first moment and its constant part kills every common metric. These facts exclude any correction of order $q^2$ from the difference between the lift and ordinary midpoint sampling.

## Direct differentiation of the angles

Let $S=\sum_h A_h \delta_h$ on a closed or periodic Euclidean complex. The simplex identity $\sum_h A_h d\theta_h=0$ follows from closure of its facet normals. In detail, with outward unit normals $n_i$ and facet volumes $V_i$, $\sum V_i n_i=0$ implies $\sum_{i<j}V_iV_j\,d(n_i\cdot n_j)=0$ by holding the coefficients fixed at the evaluation point. The dot product is $-\cos\theta_{ij}$ and $V_iV_j\sin\theta_{ij}$ is proportional to the complementary area with the same simplex factor for each pair. Thus $dS=\sum_h\delta_h\,dA_h$. At flat background the Hessian is $-\sum_{\sigma,h}dA_h\otimes d\theta_{h\sigma}$.

For a simplex let $N$ be its five barycentric gradients as rows and $U=Ng^{-1}N^T$. Use $a=U_{ii},b=U_{jj},c=U_{ij}$ for two opposite facets and $H=B^TgB$ for their hinge. Then
$$\cos\theta=-c/\sqrt{ab},\qquad d\theta=\frac{dc-c(da/a+db/b)/2}{\sqrt{ab-c^2}},\quad
dA=\frac{\sqrt{\det H}}4\operatorname{tr}(H^{-1}dH).$$
For these unimodular simplices $\det H=\det g\,(ab-c^2)$. The square roots therefore cancel in the Hessian divided by $\sqrt{\det g}$. Convert the ten metric entries to ten squared lengths by inverting the ten edge dyads of each chain. Assemble by relative head offsets before contracting the result with the lift.

[angle_stencil.csv](angle_stencil.csv) gives the resulting rational matrix entries $K_{uv}(\Delta x)$, normalized by $\sqrt{\det g}$. The checks are on polynomial coefficients. They include transposed links at reversed offsets, exact annihilation of every vertex displacement, annihilation of constant affine metrics and vanishing of the first moment in midpoint coordinates. The 15-component constant matrix has rank five at the two reference signatures. Omitting the five extra components without a lift would leave an ambiguity.

Write $q$ as a real covector, $v=hg^{-1}q$, $q^2=q^Tg^{-1}q$ and $t=\mathrm{tr}(g^{-1}h)$. Set
$$R_1=(qv^T+vq^T-q^2h-tqq^T)/2,\qquad G_1=R_1-g\operatorname{tr}(g^{-1}R_1)/2.$$
For Fourier convention $\exp(iq\cdot x)$, the term of degree two of the normalized Hessian evaluated on a real polarization $h$ is
$$\frac12\operatorname{tr}(g^{-1}h g^{-1}G_1).$$
Here $G_1$ uses real $q$ in the two formal derivative slots, so the actual Fourier Einstein tensor is $-G_1$. The sign also follows by varying a covariant metric. The displayed expression is the second derivative, twice the quadratic Taylor coefficient. This is the Hessian of $\frac12\int\sqrt g R$, as required by the hinge convention. Every one of the $10\times10\times10$ coefficients agrees by exact arithmetic. No coupling was inferred from a fit.

## Continuation and checks

In the reference simplex, 16 of the 100 rational Hessian entries have a simple pole at $3r+1=0$. All residues cancel after assembly. [patch_continue.py](patch_continue.py) multiplies the one-simplex matrix by $(2r+1)(3r+1)(4r+1)$, proving its entries are polynomials of degree at most three. Reassembling these coefficients leaves denominators that divide a constant times $4r+1$. To compare the full leading expression multiply both sides by $(2r+1)(4r+1)^3$. The residual degree is at most four since the target has at most three inverse metrics. Exact zeros at $r=0,1,2,3,4$ suffice. Both physical reference values are also evaluated directly on the reduced expressions. This is continuation of a normalized quadratic kernel. A choice of volume phase and causal prescription remains necessary for a real-time path integral.

A second subdivision uses columns $v,v+e_0,v+e_1,v+e_2$ with $v=(1,1,1,1)^T$. The determinant has absolute value one, so the vertices generate the same lattice. At $r_L$ all positive step sums are timelike, removing the null ambiguity. The 24 chains again give the same leading tensor in the new basis. All 24 individual signed-area Jacobians are invertible, with absolute determinants $772096/9$ or $501760/9$. This changes the auxiliary paths and time spans. It checks the leading tensor independently of the singular decomposition.

[patch_angles.py](patch_angles.py) separately sums inverse-Gram arccosines for four translation classes with phases $(1,1,-1,-1)\cdot x$ modulo four. The shear is $(uw^T+wu^T)/2$ times the real phase wave, $u=(1,-1,0,0)$, $w=(0,0,1,-1)$. In 96 simplices there are 200 hinges and 960 wedges. The largest flat deficit is $4.18\,10^{-53}$ radians. At amplitude 0.01 there are 40 bent hinges, with maximum absolute angle 0.020100587. The predicted volume-normalized Hessian per block is $-2$. At amplitude $10^{-8}$ the direct symmetric difference gives $-2.0000000000000000417$. The full [hinge table](patch_hinges.csv) is for amplitude 0.01. The sign here belongs to $S$, with the opposite sign in $I_E$. No initial-value evolution, positivity, spectrum of propagating modes, or stability claim follows from this check.
