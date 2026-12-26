# How three pasts can meet one pocket

24 December 2026 · [Previous point review](POINT_BALANCE_REVIEW.md) · [Full theory source](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex)

**A point's bend is exactly the response to changing its local time edge in the static product geometry.** All three four-dimensional fillings sew to that geometry as complexes. None gives a stationary empty history when the pocket then sits still. The obstruction in the next layer is independent of which cap was used. On the quantum side I found a reversible way to combine the three histories by retaining the possibility of no insertion. The ontology determines how to handle the alternatives and their records. A physical transition amplitude still requires dynamics.

## 1. Starting from the ontology

I used sections 3.3, 22, 23 and appendices G.1–2, H.9a, H.10–11, N.15 and Q.11–11b of the full paper. Three distinctions govern the calculation.

* **What is shared.** A joining identifies matching relational data on an interface. The original six points remain. Each is counted once in the glued geometry. Independent copies of their data on opposite sides of a seam would describe a different network. A new physical register with no previous record still needs an available state space and a preparation, or an explicit change of sector. The equilibrium capacity lift in H.10 does not supply a missing solution of the geometric equations.
* **What is recorded.** The present may have several compatible histories. Appendix G adds class operators for unresolved alternatives. It adds probabilities for decoherent alternatives and conditions on a particular record only after all records have been normalized. A history of the same visible graph can still be distinguished by its environment or by later momentum data.
* **What determines the weight.** The second commitment gives a Euclidean angular weight on a selected class of histories. Q.11b fixes the half-turn convention and the counting and gluing prescription on its chosen host. Which native histories are allowed, their volume treatment and a real-time continuation for these trial caps remain open. Many-Pasts by itself gives no new matrix element.

These distinctions let us derive concrete tests without treating a Euclidean saddle as an observed probability.

## 2. A joined spacetime, with no freely chosen seam factor

I used the earlier equal-edge cage control and the same three stationary cone fillings A, B and C. Use unit spatial cage edge $d=1$, angles in turns, an empty Euclidean metric regulator and zero volume coefficient. Keep the outer three-geometries fixed when varying interior lengths. These are trial length geometries. The individual triangles do not generally have Q.11b's prescribed integer channel areas, and these are not the fixed-length CDT histories.

The incoming layer is a product of the 54-cell periodic crystal with an interval of height $H$. The outgoing layer is a product of the actual 64-cell inserted web with the same interval. At the common slice I identified all surviving corners, the two banks of the cut with the original disk there, and the ten new cell boundaries with the cap. The two bank centers separate on the final slice. Each cage is divided into 24 tetrahedra, each tetrahedral prism into four four-simplices. The seam uses a consistent face subdivision. The 240 cap simplices complete the complex.

| Count | Result |
|---|---:|
| Four-simplices | 11,568 |
| Triangle hinges | 26,964 |
| Edges | 8,932 |
| Interior edge equations | 5,624 |
| Spatial edges on the intermediate slice | 1,790 |
| Edges of the cap boundary | 290 |

I checked distinct simplices, double incidence of interior facets, single incidence of the external facets, shared lengths and positive definite simplex Gram matrices. These checks do not establish a native causal embedding.

For the angle convention use
$$
S=\sum_{h\ {\rm internal}} A_h(1-\sum\theta_h/2\pi)
+\sum_{h\ {\rm external}} A_h(1/2-\sum\theta_h/2\pi).
$$
The half-turn contributions combine on an ordinary sewn boundary. With fixed external geometry the interior equation at squared length $l_e^2$ is
$$
\partial_{l_e^2} S=\sum_{h\supset e}\delta_h\,\partial_{l_e^2} A_h=0 ,
$$
where $\delta_h$ is in turns. This is the length variation used in the paper's metric checks and in [Dittrich and Höhn, equations 3.1–3.4](https://arxiv.org/pdf/1108.1974#page=12). Equivalently, derivatives of the action pieces on an identified free variable must cancel, including any shared corner term. A fixed boundary variable instead carries its conjugate momentum. This distinction matters for the six old points.

In this specific complex the six seam triangles each acquire one additional full turn of incident wedges relative to ordinary boundary sewing. The net corner correction is minus the faceted hexagon area $\sqrt6$. The incoming product contributes zero, and the outgoing product adds $4H$ from its excess rings. A direct sum of all hinges gives
$$
S_{\rm joined}^{(a)}=S_{\rm cap}^{(a)}-\sqrt6+4H .
$$

| Cap | Bare cap | Whole complex at $H=1$ | Derivative per rim edge | Derivative per other pocket edge |
|---|---:|---:|---:|---:|
| A | 8.038152 | 9.588663 | −0.164651 | +0.212927 |
| B | 9.546665 | 11.097176 | −0.158630 | +0.218947 |
| C | 9.615680 | 11.166191 | −0.200994 | +0.176584 |

The last two columns are derivatives with respect to individual squared spatial lengths. For the 24 non-rim cage edges the expression is $p_a+H/12$, with $p_a=0.129593,0.135614,0.093251$, respectively. A right triangle of the swept rectangle contributes $H/4$ to the area derivative and the four-ring deficit is $1/3$ turn. At the six rim edges the outgoing deficit is $-2/3$ turn, and the derivative of the seam area is also subtracted. At unit height all 290 cap boundary equations and 20 further interior equations have a residual above $10^{-9}$, while the 50 radial cap equations still pass. The explicit expression and the direct hinge sum agree within $3\,10^{-13}$ in action. Direct finite differences check both kinds of edges. [Assembly and results](sew_spacetime_checks.txt)

## 3. The point equation follows from a time-edge variation in this control

A strut is the edge that carries one point from the intermediate slice to the final slice. Change just its length $H_v$ at the product geometry, holding all other edge lengths, including diagonals, fixed. This is a discrete local time variation, without an assumption of exact refoliation symmetry.

Each incident spatial edge of length $d_e$ sweeps a rectangle. One of its two right triangles contains the chosen strut. At the right angle its first area derivative with respect to that strut length is $d_e/2$, even with the diagonal held fixed. The two triangles on the swept hinge inherit the spatial deficit. Extra triangulation hinges have zero deficit here. The angle derivatives cancel in the action variation. Hence
$$
\left.\frac{\partial S}{\partial H_v}\right|_{\rm product}
=\frac12\sum_{e\ni v}d_e(1-\ell_e/6)
=\frac{q_v}{2}\quad(d_e=1),
\qquad q_v=2-t_v/2 .
$$
Here $\ell_e$ counts incident cages and $t_v$ counts true T corners. This derives the factor of one half in the proposed point energy. The derivative is with respect to length. For squared length divide by $2H$. A nonzero volume term, matter, a moving slice or a restriction on allowed variations changes the equation.

I varied every original cage-point strut at heights $0.5,1,1.5$. The maximum discrepancy was $1.2\,10^{-15}$. Separate central differences on a rim and a new strut gave −0.4999999998 and +0.5000000000.

| Struts | Count | Action derivative per strut |
|---|---:|---:|
| Incoming | 54 | 0 |
| Outgoing away from the face | 48 | 0 |
| Outgoing on the old seam | 6 | −1/2 |
| Outgoing at new points | 14 | +1/2 |

Summing gives $+4$, independently recovering the outgoing action slope. **No cap touches these outgoing struts.** Changing the cap can change the interface momentum. It cannot cancel an equation supported entirely inside an unchanged product layer. Even summing these three saddle contributions with constant coefficients leaves the same common outgoing dependence, unless their total vanishes. This statement concerns the static saddle equations. A path integral can include nonstationary histories.

A separate check varied just the spatial log scales on the common slice, as in the earlier review. The six old and fourteen new point derivatives respectively were $(−0.32353,+0.71229)$ for A, $(−0.06545,+0.97038)$ for B and $(−0.15296,+0.88287)$ for C. These spatial derivatives differ from the strut equations. [Strut checks](sew_lapse_checks.txt) · [Spatial point checks](sew_points_checks.txt)

## 4. Can the surrounding geometry respond?

I fixed the incoming layer, intrinsic birth geometry and chosen cap. I allowed changes of outgoing struts, prism diagonals and upper spatial edges. When a selected region ends, lengths shared with its frozen exterior stay fixed. The targets include all affected interior equations, including those of the fixed birth slice. I varied the action first and then searched for data satisfying those equations. No equation was dropped just because its associated length was held at the desired physical value.

Write $r_a$ for the full residual and $J$ for its derivative in these outgoing variables at the static configuration. The same $J$ applies to all three caps. I assembled the angle and area derivatives and tested them against an independent perturbation of the whole complex. The maximum derivative mismatch was $3.7\,10^{-10}$.

| Allowed to respond | Released squared lengths | Least remaining linear residual A / B / C |
|---|---:|---:|
| Ten pocket cells | 599 | 0.605 / 0.701 / 0.665 |
| Plus the two neighboring cells | 683 | 0.492 / 0.603 / 0.589 |
| Two neighbor layers, 18 cells total | 935 | 0.456 / 0.576 / 0.560 |
| Three neighbor layers, 36 cells total | 1,820 | 0.400 / 0.525 / 0.508 |
| All 64 outgoing cells | 3,852 | below $6\,10^{-14}$ for each |

These are Euclidean norms of squared-length derivatives in the stated units. The numerical rank cutoff was $10^{-9}$ relative. The gap between retained and discarded singular values was large. In the pocket-only test the birth rows alone and interlayer rows alone could each be canceled in the linearization. Their simultaneous cancellation failed. A direct nonlinear search in the 599 variables with 30 damped steps also failed to reach stationarity. That local search is not a general impossibility proof. [Moving pocket](sew_moving_checks.txt) · [Wider shells](sew_exterior_checks.txt)

**The full-web linear fit is outside its range of validity.** For baseline squared lengths $s$, put $P=J\,{\rm diag}(s)$ and let $z$ be fractional changes of squared lengths. Any solution of $Pz=-r_a$ obeys
$$
\|z\|_\infty\ \ge\ \frac{|y^T r_a|}{\|P^T y\|_1}
$$
for any test vector $y$ with nonzero denominator. I searched for useful vectors by reweighted solves. Evaluating the inequality gives lower bounds of **8.71, 8.16 and 9.47**, respectively, rounded down. Those are factors, not percentages. Every exact solution of this first-order problem requires a change of over eight times the starting squared length somewhere. This bound applies to the linearized equations only. The trial least-norm corrections even made some squared lengths negative. A separate search for a certificate excluding every nonnegative solution timed out, so no such claim is made. [Bounds](sew_dual_checks.txt)

The frozen birth geometry may itself be too restrictive. The data do not imply that disturbances propagate across the box in one tick. They exclude a perturbatively small repair of these particular static histories with that geometry fixed.

## 5. The reversible sum includes the possibility that the pocket never forms

Let $\mathcal H_0$ and $\mathcal H_1$ be the no-pocket and one-pocket sectors, with the same exterior and any retained capacity or record registers included. Use orthonormal coordinates for the physical measure. In a weighted basis take the corresponding weighted adjoints. The class operators $K_a$ take initial data into the joined outcome through the allowed interiors, including any boundary matching. For pure normalized branch records $|r_a\rangle$ the joined block is
$$
B=\sum_a K_a\otimes |r_a\rangle,\qquad
B^\dagger B=\sum_{ab}\langle r_a|r_b\rangle K_a^\dagger K_b.
$$
For identical records this is a coherent sum. For orthogonal records all cross terms vanish in the joined weight. Partial distinguishability is continuous. If records depend on the incoming state they belong inside the linear maps $K_a$ themselves. Equal visible connectivity does not guarantee equality of the complete branch states.

For a unitary with no other sectors the no-join block $A$ must satisfy
$$
A^\dagger A+B^\dagger B=I .
$$
Additional orthogonal outcomes contribute more positive terms. This corrects the forced-join test in my previous review. **Only a deterministic join requires $B^\dagger B=I$.** In general $B^\dagger B\le I$ is necessary. It is also sufficient for a reversible completion on the direct sum. One explicit choice is
$$
U=\begin{pmatrix}
\sqrt{I-B^\dagger B}&-B^\dagger\\
B&\sqrt{I-BB^\dagger}
\end{pmatrix}.
$$
The identity $B f(B^\dagger B)=f(BB^\dagger)B$ follows in singular-vector coordinates, so the cross terms cancel and $U^\dagger U=UU^\dagger=I$. The inverse is the adjoint of the full map. An orthogonal excitation outside the prepared range stays available in the occupied sector. Reversal cannot discard a new record arbitrarily.

If the theory supplies a Hermitian generator instead of a finite-step block, an alternative construction places a sum $K$ and its adjoint in the two off-diagonal blocks. With zero diagonal for illustration, exponentiation gives $B(t)=-i K\sin(t\sqrt{K^\dagger K})/\sqrt{K^\dagger K}$, with the continuous value at zero. This is another completion, with distinct assumptions. Neither construction fixes $K$, the lapse, the timescale or the physical inner product. Projecting to physical states would additionally require preservation of the constraint space.

### Numerical control

I reused the three finite phase probes from [point_join.py](point_join.py), with 64 retained old settings and 16,384 new strings each. The phases use the local quadratic boundary actions and a trial angular conversion. The cone geometry does not by itself justify this Lorentzian choice. The controls illustrate nonuniqueness.

| Coefficients or records for the same three trial maps | Joined weight on the tested old settings |
|---|---:|
| Equal coherent coefficients $1/\sqrt3$ | 2.868–2.872, impossible as a block |
| Equal coherent coefficients $1/3$ | 0.95590–0.95730 |
| Same magnitudes, opposite sign for C | 0.11293–0.11320 |
| Orthogonal branch records, magnitudes $1/3$ | 1/3 |

For both coherent contractions I applied the full matrix to an incoming superposition, then to a state supported in both sectors, then reversed it. The worst return error was below $1.5\,10^{-16}$. These are consistency demonstrations, not predicted probabilities. The two choices with the same magnitudes and different signs are a constructive proof that reversibility alone does not determine the interference. The $1/\sqrt3$ choice still fails even after allowing no insertion. No state-dependent renormalization was used.

## 6. Does the Euclidean weight select the sum?

As a separate check I used a symmetric two-geometry truncation. Keep one static product path for each diagonal, one insertion path per chosen cap and the time-reversed paths. Set the volume coefficient to zero, use marked boundaries, and count each trial cap once. With $\eta=\ln(2)d^2/A_{\rm ch}$, the continuous-area trial transfer has
$$
T_{00}=1,\quad T_{11}=\exp(8\eta H),\qquad
\frac{T_{10}}{\sqrt{T_{00}T_{11}}}=
\sum_a\exp\{\eta(S_a-\sqrt6)\}.
$$
The three ratios separately are 5.017, 7.754 and 7.910. Their sum is 20.682. The diagonal products are too small for a positive semidefinite one-step transfer even with only one cap. This ratio is unchanged by multiplying both sides by any positive diagonal boundary factor. A different measure over interior geometries or additional histories can change it.

This is a check on a severe truncation. The three saddles share a triangulation. A metric integral would require its own measure, saddle weights and contour. The Q.11b fixed-length counting rule does not give three independent copies of a triangulation because a different length model has three saddles. The ratio above must not be imported into the paper as a prediction. Full history sums also include excursions back to the initial geometry.

Q.11b explicitly separates one-step positivity from positivity of $T^\dagger T$. In this two-state example the latter is strictly positive. Using $-\tfrac12\log(T^\dagger T)$ as a trial generator gives a unitary in an auxiliary time. This discards the one-step sign and supplies no derivation of the physical clock or native Lorentzian dynamics. [Transfer and reversal output](sew_amplitudes_checks.txt)

## 7. What the calculation changes

**The join cannot be settled by the filling in isolation.** The outgoing strut equations already demand additional contributions. A probability conditioned on a later record cannot supply a missing term in those equations. Nor does failing the static test prove pocket suppression, since a nonstationary history may contribute to a quantum sum.

The discriminating extension is to vary the birth geometry and the next layer together, with a declared set of permitted metric or connectivity variables. For a metric trial the interface momenta must be recomputed along the deformed branches. For a strictly discrete model one needs the corresponding difference equations on the allowed histories. Test the resulting joined block with the no-join and other sectors in the same physical norm. Until the native history domain and dynamical kernel are specified, the ontology allows distinct reversible answers.

### Reproduction

All scripts are independent review additions. They run here with Python, NumPy and SciPy and bytecode disabled. No paper or simulation file is modified.

* [sew_spacetime.py](sew_spacetime.py) builds the four-complex and checks every interior edge.
* [sew_lapse.py](sew_lapse.py) checks the local time derivative. [sew_points.py](sew_points.py) checks independent point scale variations.
* [sew_moving.py](sew_moving.py) and [sew_exterior.py](sew_exterior.py) assemble the sparse derivative, try moving pockets and compare exterior shells.
* [sew_dual.py](sew_dual.py) evaluates lower bounds using the system builder in [sew_bounds.py](sew_bounds.py). The optional time-limited linear program in the latter is not required for the bounds.
* [sew_amplitudes.py](sew_amplitudes.py) checks the separate Euclidean truncation and reversible phase examples.
