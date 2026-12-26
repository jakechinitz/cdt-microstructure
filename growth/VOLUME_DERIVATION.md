# Deriving the reversible volume operator

[Overview](REVERSIBLE_VOLUME.md) · [Checks](<../old/first networks, December 2026/Boundary growth 2026-12-25/VOLUME_CHECKS.md>) · [Full paper](<../../01 Current Papers/Full/Entropic Scalar EFT.tex>)

## 1. Separate microscopic premises from the selected gravity branch

The renewal isometry of §22, H.8 and P.9 may be tensored with the identity on geometry. It then retains records perfectly at fixed volume. This is a counterexample to deriving a positive growth rate from renewal alone. P.9 distinguishes non-geometric storage from present geometry and leaves the physical supply open. Q.11b and the summary at line 20323 of the full source explicitly leave host data to be chosen. The following route uses more of the paper.

Work with $\hbar=c=1$. Let $V=V_{\rm ref}e^{3\alpha}$ denote physical three-volume of a flat homogeneous block. The inverse of the scale entry in N.13, lines 16010–16019, together with N.11, lines 15716–15724, gives

$$
H_{\rm scale}=-\frac{16\pi G_0}{24V}p_\alpha^2=-D Vp_V^2,\qquad D=6\pi G_0,\qquad p_\alpha=3Vp_V.
$$

The sign also follows directly from $K_{\rm conf}$ at 16090–16096 since $\mathbf r\cdot\nabla_{\mathbf r} V=3V/2$ in the area variables. This is the signed canonical choice. Q.11b's Euclidean counting rule alone does not imply a positive real-time jump process. Taking absolute amplitudes would change the generator.

L denotes the homogeneous vacuum density in O.3, not a second source from retained history. Take the evolution in a common ideal time as in N.15. A homogeneous pressureless stock contributes no force at fixed clock and stock. Its total energy enters the initial constraint. The geometric generator is $H_g=-DVp_V^2+LV$, with L a supplied function of clock time. The matter and constraint questions are addressed below.

## 2. Why a linear transition matrix element?

Consider identical blocks on a nonnegative ladder n of collective packets. Choose phases so the one-packet link is real and positive, $T_+|n\rangle=f_n|n+1\rangle$, with $T_-=T_+^\dagger$. Assume the block generator is additive when subdivisions do not exchange shape information. For two blocks and total N, first take the normalized equal-amplitude sum of $|j,N-j\rangle$, $0\le j\le N$. Assume that the homogeneous states close under the generator. This is stronger than exchange symmetry. A symmetric state need not have equal amplitude on every allocation.

For any output split $(i,j)$ with $i+j=N+1$, the incoming coefficient is proportional to $f_{i-1}+f_{j-1}$ with $f_{-1}=0$. Comparing with $(N+1,0)$ gives

$$F(i)+F(j)=F(i+j),\quad F(i)=f_{i-1},\quad F(0)=0.$$

On the integers this forces $f_n=g(n+1)$. The down-step condition then holds. A sum of local diagonal energies can preserve the same states only if its local diagonal is affine in n. The off-diagonal determines no vacuum density by itself.

**Relax equal amplitudes.** Suppose the homogeneous amplitude of a split is proportional to $w_iw_j$ with the same strictly positive weights in each block. To have no leakage in either direction, both

$$A_n=f_{n-1}w_{n-1}/w_n,\qquad B_n=f_nw_{n+1}/w_n$$

must be affine in n, by the same split-comparison argument. $A_0=0$ gives $A_n=pn$. Write $B_n=qn+s$ with $s,p>0$ and $q\ge0$ for an unbounded ladder. Then

$$f_n^2=p(n+1)(qn+s).$$

For q positive this is $f_n=g\sqrt{(n+1)(n+r)}$ with $r=s/q$. The squared weights are proportional, up to a factor common at fixed total, to $(r)_n/n!$, where the numerator is a rising factorial. Equal amplitudes give r=1. Combining r identical unit modes gives this same representation for integer r. When q=0 the amplitudes have square-root growth and $w_n^2$ is proportional to $1/n!$ up to a common exponential tilt. That alternative also closes. The sign, weighting and large-n behavior cannot all be deduced just by calling the packets indistinguishable.

The canonical kinetic term picks the linear large-n family in this nearest-neighbour representation. A slowly varying phase $p_V$ on a uniform packet spacing v contributes $2f_n(\cos(vp_V)-1)\simeq-f_n v^2p_V^2$. For $V\simeq vn$ matching $-DVp_V^2$ requires $g=D/v$. This argument depends on a uniform physical-volume step and a local symbol. It need not hold for steps uniform in area or for many simultaneous jumps.

## 3. Boundary, ordering and clock

Choose the cell-centred discretization $V_n=v(n+1/2)$ for a unit mode. Its kinetic part is the conservative difference stencil for $D\partial_V(V\partial_V)$, with vanishing outward coefficient below n=0. Equivalently require zero response on constant amplitudes in the absence of vacuum energy. This is a choice of ordering and boundary. N.11 uses a larger six-variable system. Quantizing its scale reduction separately need not reproduce its full Weyl ordering.

For r unit modes grouped coherently set
$$
K_0|n\rangle=(n+r/2)|n\rangle,\quad K_+|n\rangle=\sqrt{(n+1)(n+r)}|n+1\rangle,\quad K_-=K_+^\dagger.
$$
Define $K_1=(K_++K_-)/2$, $K_2=(K_+-K_-)/(2i)$ and
$$
V=vK_0,\qquad H_g=2gK_1+dK_0,\qquad d=vL-2g .
$$

For integer r this is the restriction of r summed unit stencils. The common kinetic zero in the collective basis is then the formal vector of allocation weights, not constant coefficients for r different from one. The infinite tridiagonal generator has a natural unique self-adjoint closure for fixed real L, since the reciprocal link sum diverges. The finite matrices tested are Hermitian truncations. Their far ends reflect if occupied. A different choice at the lower end can change the first steps. The nonzero bottom volume is a regulator assumption. It is neither the first connection of two isolated cells nor a proof of a minimum physical volume.

For completeness, a square-summable deficiency solution at a nonreal spectral parameter z would obey $|\Im z|\sum_{j=0}^n|u_j|^2\le f_n|u_nu_{n+1}|$, by taking the imaginary part of the recurrence summed through n. A nonzero solution would give a positive lower bound on the left for all sufficiently large n. Dividing by $f_n$ and summing contradicts square summability because $\sum 1/f_n$ diverges. This argument is for the stated half-line stencil with its lower boundary fixed.

## 4. Exact moment equations

Direct action on the states gives $[K_0,K_\pm]=\pm K_\pm$ and $[K_+,K_-]=-2K_0$. Write $X=\langle K_0\rangle$, $Y=\langle K_1\rangle$, $Z=\langle K_2\rangle$, $U=vX$ and $E=\langle H_g\rangle$. On states with finite moments in the evolution domain,

$$
\dot X=2g Z,\quad \dot Y=-d Z,\quad \dot Z=2gX+dY,\quad
\dot E=U\dot L,\qquad S^2=X^2-Y^2-Z^2=\text{constant}.
$$

Eliminating the other moments yields
$$
U''=(4DL-v^2L^2)U+(v^2L-2D)E ,
$$
$$
\boxed{U'''=(4DL-v^2L^2)U'+[(2D-v^2L)U+v^2E]\dot L.}
$$

For a constant positive L below $4D/v^2$ the squared volume growth exponent is $\omega^2=4DL-v^2L^2$. The expanding length exponent is $\omega/3$. At zero L the mean is quadratic, while $\omega^2<0$ gives oscillatory moments. Reversing the sign of the entire kinetic term relative to a positive L destroys the growing regime. Reversing just the off-diagonal signs is a change of basis $|n\rangle\mapsto(-1)^n|n\rangle$ provided the states transform too. The large-density turnover at fixed v is regulator-dependent.

For $v^2|L|$ and $v^2|E|/U$ small compared with D, the leading third derivative is $12\pi G_0(U\dot L+2LU')$. Setting $H=U'/(3U)$ and $Q=\dot L$ reproduces the earlier $12\pi G_0 U(Q+6HL)$ directly. The derivation uses no Friedmann solution or sheet coefficient. Its gravitational normalization and negative kinetic signature come from N.11. It does not supply an independent proof of general relativity.

One may see why the same leading formula is robust in a classical spatially flat homogeneous extension. Write $x=\sqrt V$. The kinetic term is $-Dp_x^2/4$. A free unimodular shape contribution is of the form $J_{\rm sh}/x^2$. Under the dilation generated by $xp_x$, both of these terms have scaling weight minus two in x and the vacuum potential has weight plus two. Thus $V''=-2D H_g+4DLV$ still holds. This cancellation does not establish the full inhomogeneous dynamics or a quantum boundary free from dilation anomalies. Curvature gradients and radiation would change the reduction.

## 5. Initial state and fluctuations

Set the initial state to $|0\rangle$ with zero release. Then $U_0=vr/2$, $U'_0=0$, $E_0=-Dr/v$ and $S=r/2$. Let B be initial pressureless energy in the chosen comoving volume. Imposing zero mean total energy gives $B=Dr/v$. This fixes a relationship among quantities. It is not a prediction of B or r. Initial energy dispersion relative to B is $1/\sqrt r$. In particular this product preparation with a fixed classical matter energy is not a state annihilated by the full constraint. N.15 could be used to correlate auxiliary clock momentum with the geometry energy. Identifying that clock with the physical matter sector is a further task.

With L=0 the exact solution is $U/B=v^2/(2D)+Dt^2$. Time reversal gives the same mean. The state is assigned at a minimum, and a chosen record boundary selects which side to follow. P.9 by itself does not pick this preparation. With L fixed and $\omega^2>0$,
$$
U(t)=vr(1/2+m),\qquad m=\frac{4g^2}{\omega^2}\sinh^2(\omega t/2).
$$
The limit at $\omega=0$ is $m=g^2t^2$. Inserting $\psi_n=c(t)\sqrt{(r)_n/n!}\,z(t)^n$ into the evolution gives $i\dot z=g(1+z^2)+dz$ and $i\dot c/c=r(gz+d/2)$. The family is therefore preserved even under a prescribed changing L. Normalization gives a negative-binomial distribution with $m=|z|^2/(1-|z|^2)$ and
$$
\frac{\operatorname{sd}(V)}{U}=\frac{\sqrt{m(1+m)/r}}{m+1/2}.
$$
Increasing the mean count in a single mode does not make the distribution sharp. Aggregating independent equally driven modes does. This is a statement about uncertainty in a total. Spatial correlations could change its scaling entirely.

For arbitrary states the invariant is
$$
(U')^2=(4DL-v^2L^2)U^2+2(v^2L-2D)EU-v^2E^2-4D^2S^2 .
$$
On the homogeneous mean-energy branch let $M=-E/U$ and $\rho=M+L$. It follows that
$$
H^2=\frac{8\pi G_0}{3}\rho-\frac{v^2}{9}\rho^2-\frac{4D^2S^2}{9U^2}.
$$
This is a check on the integration. It is not the update law used in the numerical runs. The two extra terms depend on the regulator and state. Removing the packet step alone does not remove the state term in every limit.

## 6. Scope of many pasts

A coherent sum over allocations uses amplitudes. Independent records capable of distinguishing those allocations can destroy the interference that closes the calculation. The branch-independent export in §22 protects certain retained matter degrees of freedom. Extending it to these volume allocations is new. A permanently decohered count process is a different model. The clock in the tests is a chosen proper-time parameter. The changing vacuum source is determined by the ensemble mean scale via the archived F. Propagation with the resulting prescribed L(t) is unitary. Solving for L from a state's own expectation is a mean-field closure and is not a proof of linear unitary dynamics of a combined matter, record and geometry system.
