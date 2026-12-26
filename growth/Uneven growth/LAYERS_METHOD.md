# Equations and reproduction

[Main result](UNEQUAL_RESULT.md) · [Earlier angle action](../GROWTH_ANGLES.md) · [Earlier shear check](../GROWTH_SHEAR.md)

## Reduced geometry

Take
$$ds^2=-dt^2+A^2 dx^2+B^2dy^2+C^2dz^2,\quad
A=e^X,\quad B=e^{s+P},\quad C=e^{s-P}.$$
All fields depend on $x,t$, with $x$ periodic of length $2\pi$. The widths on a common face have one value. Normal proper time, zero shift and diagonal polarization are choices. Define
$$D=A^{-1}\partial_x,\quad k=\dot X,\quad u=\dot s,\quad w=\dot P,\quad v=Ds,\quad r=DP,\quad \Theta=k+2u.$$
The rates are $k,u+w,u-w$. In the metric limit of the angular action the spatial sectional curvatures are $-D(v\pm r)-(v\pm r)^2$ and $-v^2+r^2$. Their sum integrated over $ABC\,dx$ gives $\int B_x C_x/A\,dx$ after periodic integration by parts. The time term is the local version of the earlier three-width calculation. The action in the clock gauge, omitting a common normalization and time end terms, is
$$\int dt\,dx\, ABC[-2ku-u^2+w^2+v^2-r^2-\Lambda].$$
In particular the sign of the spatial wave term follows from the angles. Variation of lapse and shift before fixing the clock gives
$$2ku+u^2-w^2-2Dv-3v^2-r^2=\Lambda,\qquad Du=(k-u)v-wr.$$
These restrict how much independent initial variation is physical.

The evolution [layers.py](layers.py) uses the spatial Ricci equations on this constraint surface,
$$\dot k=\Lambda+2(Dv+v^2+r^2)-\Theta k,\quad
\dot u=\Lambda+Dv+2v^2-\Theta u,\quad
\dot w=Dr+2vr-\Theta w,$$
$$\dot v=Du-kv,\qquad \dot r=Dw-kr.$$
There is no constraint projection. Periodic fourth-order centered derivatives and explicit fourth-order Runge–Kutta evolve all eight fields. The timestep is limited by the fastest characteristic speed $1/A$ and the largest local rate. The controls with derivatives removed are separate local systems. The source of $-\Theta w$ is the variation of the physical volume in the kinetic term. No fitted friction is used.

## Starts

The main starts have $X=s=v=0$. Given $P,w$, take $r=P_x$, $u_x=-wr$ and $k=(\Lambda-u^2+w^2+r^2)/(2u)$. The flat-rate start uses $w=1.8\cos(2x)$ and the curved one $P=0.5\cos(3x)$, with $u=1$. In the mixed and strong cases $P=0.30\cos(2x)+0.12\cos(5x+0.4)$, $w=cP$ with $c=3.2,12$ respectively. The nine-wave phases use a fixed seed of 4319, with the antiderivative computed once on the known finite initial Fourier series. The pulse uses $w=1.6\exp[50(\cos(x-\pi)-1)]$. Only the sign-reversed control negates the three initial rates. The zero-vacuum initial condition adjusts $k$ for $\Lambda=0$.

[unequal.py](unequal.py) instead takes $s=a\cos(fx)$, $P=ps$, $X=w=0$, $v=s_x$, $r=pv$. The momentum and energy constraints reduce to $Y_s+3Y=r^2$ for $Y=u^2-1-v^2$. Use
$$Y=p^2f^2[(a^2-s^2)/3+2s/9-2/27],\quad u=\sqrt{1+v^2+Y},\quad
k=(3-u^2-2f^2s+3v^2+r^2)/(2u).$$
The unequal-volume start uses $(a,f,p)=(0.65,1,1)$. The clock and dip controls use $(0.3,4,0)$ and $(0.3,4,0.15)$. At $p=0$ one has $u^2=1+v^2$, $k=u+Dv/u$. Substitution gives the de Sitter curvature exactly even where $H=\Theta/3$ is negative. These controls deliberately probe a short interval before the normal coordinate system can focus.

## Curvature and solver controls

With $H_i=(k,u+w,u-w)$ use the six signed sectional readings $\dot H_i+H_i^2$ and the three spatial readings above plus $H_iH_j$. Subtract $\Lambda/3$ from each. The mixed readings are
$$M_\pm=D(u\pm w)+(u\pm w-k)(v\pm r).$$
The reported point error is the square root of the sum of the six squared deviations plus $2(M_+^2+M_-^2)$, divided by six inside the root. RMS squares are integrated with $ABC$ weights. At $\Lambda=3$ this is normalized to the target norm. For zero vacuum the same units give absolute deviations from zero. The positive norm depends on the observer. [invariant.py](invariant.py) changes the plus to a minus for the mixed terms and omits the square root to give the invariant contraction $(R-R_*)_{abcd}(R-R_*)^{abcd}/24$. A vanishing contraction alone cannot exclude a wave. Temporal second derivatives use the evolution equations, so constraints and independent spatial comparisons matter.

The three checks recorded in [outcomes.csv](outcomes.csv) are the maximum Hamiltonian, momentum and gradient residuals, combined by taking their maximum at all saved reports. Horizon resolution is $1/(H_*\max A\,\Delta x)$ with $H_*=1$ in the main experiments. It measures only the varying direction. The plotted positions are comoving labels. The saved strong case at 20,480 layers uses a separate step cap in [stress.py](stress.py).

## Direct spatial hinge evolution

[angular_flow.py](angular_flow.py) independently evolves positive lengths and their velocities. In this paragraph $B,C$ include the transverse coordinate increment. The segment length is $\ell=\Delta x(A_i+A_{i+1})/2$. Put $b=\Delta B/(2\ell)$, $c=\Delta C/(2\ell)$, $R=\sqrt{1+b^2+c^2}$ and $\phi=\arctan(bc/R)$. The spatial hinge sum per segment after assembling adjacent transverse copies is
$$S_3=2\Delta B\arctan c+2\Delta C\arctan b-4\ell R\phi.$$
The first terms are exterior turns at the two ends. Four moving edges, each shared by four cells, give the last term. Its derivatives with respect to $\ell,\Delta B,\Delta C$ are $-4\phi/R$, $2(\arctan c-b\phi/R)$ and $2(\arctan b-c\phi/R)$. Independent finite differences on 39 length components agreed within $10^{-10}$. The leading term is $\Delta B\Delta C/\ell$.

Use that spatial sum and a nodal kinetic term
$$-\Delta x\sum_i(A\dot B\dot C+B\dot C\dot A+C\dot A\dot B+\Lambda ABC)_i.$$
For example the A variation gives $\ddot B/B+\ddot C/C=\Lambda-\dot B\dot C/(BC)-(\partial_A\sum S_3)/(\Delta x BC)$. The three cyclic equations solve for the three accelerations locally. This solver shares initial conditions and diagnostic formulas with the main one. It uses different field variables, derivatives and evolution. It is a spatially discrete action with continuous time before numerical integration. The kinetic and volume terms are nodal approximations. The full microscopic Lorentzian history sum remains outside this check.

## Four-dimensional angle check

[stars.py](stars.py) reads saved fields and reconstructs a six-triangle star around a central base vertex in the $x,t$ plane. A triangle carries a rectangle of independently linearly interpolated widths $B,C$ above every point. Adjacent triangles agree on their common edge. Use midpoint metric intervals, $\Delta t=0.37\Delta x$, both transverse widths scaled by $\Delta x$, and the branch obtained with a small positive imaginary part on squared time intervals. A short substep in either time direction supplies nearby samples. This is a consistency test of sampled solutions, not a second simulation.

For each triangle the vertex hinge has area $BC$ and the ordinary base deficit. Each edge of squared length $s$ has two flank contributions. One has area $\bar B\sqrt{s+(\Delta C)^2/4}$ and angular contribution $2\arcsin(n\cdot\nabla C/\sqrt{4+|\nabla C|^2})$ per incident triangle, with outward base normal $n$. The other exchanges $B,C$. The corner hinge is the triangle with squared edges augmented by $[(\Delta B)^2+(\Delta C)^2]/4$. Its angle is
$$-4\arcsin\frac{\nabla B\cdot\nabla C}{\sqrt{4+|\nabla B|^2}\sqrt{4+|\nabla C|^2}}.$$
These follow by dotting the normals to the tilted rectangle walls and summing across transverse copies. The volume integrates $BC$ exactly over the base triangle. By the simplex angle identity the first variation differentiates the areas with angles held fixed, then subtracts the vacuum variation. The code varies two logarithmic widths and three outgoing squared lengths independently, normalizing the latter perturbations by $\Delta x^2$ and the action by local coordinate-cell proper volume. The sampled positions number 15 per test. A preliminary check accidentally moved a fourth edge when varying C. The equal-width symmetry check exposed this and is asserted in the corrected program.

In [stars.csv](stars.csv) the nine-wave time-edge RMS residual drops from 0.140 approximately at 64 to 0.000515 at 1,024. A flat static patch with $\Lambda=3$ instead gives width residual magnitude three. The measurement is sensitive to violations. This does not establish the quadratic fluctuation measure or a stable update for arbitrary edges.

## Reproduction

Use a fresh folder with copies of the Python scripts, view.template and view_check.js. Python needs NumPy and SciPy. Node is used only for the optional markup test. The full first run took about seven minutes on this PC. The scripts create outputs exclusively.

~~~text
python -X utf8 -B layers.py A 256 512 1024 2048 4096 8192
python -B stress.py
python -B unequal.py
python -B angular_flow.py
python -B stars.py
python -B invariant.py
python -B summary.py
python -B replay.py
node view_check.js
~~~

The first console attempt encountered an encoding error. The next preliminary attempt stopped in the contracting control. The final run uses UTF-8 and ends that control at 0.25, with all expanding tests unchanged. [Main time series](A/history.csv) · [Strong start](stress20480.csv) · [Unequal volumes](unequal.csv) · [Clock control](clock.csv) · [Mixed contraction](dip.csv) · [Independent angle evolution](angular_noisy.csv) · [Scalar check](scalar.csv).
