# Does a complete joining carry its own clock?

24 December 2026. Independent review for Jake. [Test plan](JOIN_CLOCK_PLAN.md) · [Earlier geometric event calculation](COMPLETE_EVENT.md) · [Appendix guide](TWO_LINK_SOURCES.md) · [Claude's latest order tests](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/order%20of%20updates/ORDER_RULE.txt)

**The ten-cell beginning survives with the paper's auxiliary clock.** The first two increases in size have nonzero amplitudes with the inherited real-time generator. Even arbitrary self-adjoint dynamics beyond the known links cannot remove those early transitions. The sign of the effect of bend on leaving the seed depends on the joining strength.

A complete joining has a boundary and a place in a causal history. Giving each joining an independently adjustable proper time requires another postulate or a microscopic lapse action. The simplest attempt to give only a completed pocket a clock fails a reverse-amplitude test. A stationary zero of every face balance and a solution of the paper's clock equation are different mathematical requests.

## 1. Derivation and limit

The source references below refer to the [current full TeX](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex).

1. **What changes.** A persistent commitment belongs to a cell. Its partners determine relational space. A full geometric transition must account for every input port, every outgoing gluing, any recruited cells, the retained state and any record exported by renewal. Four-port matching fixes which alternatives compete for a bond. It gives no duration. C.8, lines 5197–5222, counts causal chains of complete record renewals. H.8 and H.9 define the reset and full vertex. Q.11a, from line 20026, explicitly places its binary reconnections on existing cells. A ten-cell recruitment has extra input data. Assigning it exactly one renewal tick is an additional assumption.
2. **Which histories coincide.** G.1–2 and P.8–9 distinguish a physical record from an enumeration. Two decompositions of the same event with the same complete map, including phases, frames and records, need only one physical weight. Two physically distinct histories ending in the same state add coherently to the extent their surviving records overlap. For one common interval the mixed second-order term is $-t^2(AB+BA)/2$. If $A$ and $B$ commute this is $-t^2 AB$. There is no extra factor two from the two time orders. A sum of local generators need not commute if their operations have a real causal order. Claude's latest notes also show that spatial separation in a graph alone is an insufficient independence test.
3. **Where balance goes.** Suppose the action has normal variations $C_p=\partial S/\partial N_p$. If physical duration parameters $n_e$ produce $\delta N_p=\sum_e B_{pe}\delta n_e$, stationarity with respect to freely varied interior durations gives $B^\dagger C=0$ with the appropriate measure. One independent column per joining gives one such balance. One shared column gives one balance. A duration fixed by boundary data supplies no independent stationarity equation. Integrating positive durations also requires a measure and contour. It cannot be replaced in general by the full-line group average. Neither the port incidence nor the existence of coherent histories supplies $B$ or its rank.
4. **A constructive test of necessity.** H.10, lines 9011–9044, gives the finite regulated constraint $C=p_\chi+H$. N.15, lines 16164–16222, supplies the positive-lapse transfer and states the many-clock problem. One can take a complete map $U(T)$ on the allowed states and compose it with a single renewal isometry in the common graph frame. Subdivision $U(T-s)U(s)=U(T)$ changes no duration and creates no record. On independent factors one can also write $U_1(t_1)\otimes U_2(t_2)$, which agrees with the shared clock at equal readings. The same gluing and equal-time data are compatible with both choices. The second construction requires independence. A decision between the clocks needs an observable or action for relative duration. H.14, lines 10217–10234, distinguishes elapsed phase from a readable clock. No material clock has been smuggled into the empty seed.

**What can be inferred about a time shared by the whole joining?** Let a join map $J(t)$ sit between fixed-size propagators with the external readings held fixed. Its contribution is
$$
A(t)=U_{20}(T-t)J(t)U_{10}(t).
$$
If moving the vertex is purely a change of description, differentiating gives
$$
i\dot J=H_{20}J-JH_{10}.
$$
This is a matching of incoming and outgoing generators. It does not set either one to zero. A genuine physical time of occurrence can affect the amplitude. In that case the occurrence times belong in the histories, with any appropriate record overlaps. A clock-dependent dressing can solve the displayed identity by construction, but the bare static join need not. A shared evolution can also be written in parametrized form with action term $p_\chi\dot\chi-N(p_\chi+H)$. Variation of this one $N$ gives the clock constraint. The choice of one multiplier is explicit.

## 2. Does moving the entire joining in time leave the same amplitude?

Test this identity on the unmarked, fixed-size generators, with joining turned off during the two segments. Keep the old swap strength $\tau=0.514$ and bend $\beta=0.26893$. These are trial couplings. An energy adjustment on the joining can change a component parallel to the output. It cannot cancel the component perpendicular to that output.

* The ten-cell sector is one dimensional. Its energy is $-10\beta$. The bare target is joined class 1. Under $H_{20}$ it sends weight to classes 2 and 3 with total squared off-axis norm $36\tau^2$. Even an arbitrary scalar phase on the join cannot remove that.
* Allow an arbitrary coherent output in the eight unmarked classes covered by all 64 surrounding-swap configurations. Write $A$ for the block of $H_{20}$ inside these classes and $L$ for its block to the other eleven. Any output $j$ staying inside the family under a shift of the event time must have $Lj=LAj=0$. Over the rationals $L$ has rank 6 and the stacked matrix has rank 8. No nonzero output remains. In fact the first test leaves only classes 18 and 19. Class 18 feeds class 5, and class 19 feeds class 6. The second test removes both, even if the diagonal is changed. This uses the full old swap library for propagation.
* Across all 19 classes $H_{20}-(-10\beta)I$ is invertible at the tested strengths. This last check concerns a static map with no energy shift.

Thus the complete six-swap dressing alone cannot make the occurrence time freely movable in this model. A physical ordering is consistent with this result. It does not prove the existence of an independent lapse. A marked boundary, a larger state, altered kinetics, time-dependent maps or a genuine spatial generator can change the test. [Exact output](join_slide_results.txt)

## 3. Testing a separate balance on each attached pocket

I kept the earlier shared-face incidence convention to change the clock assumption in isolation. In the saved three-layer model let $q_p=2-t_p/2$ with $t_p$ the number of tips. A point equation consists of a diagonal $-\beta q_p/2$, swap differences with weight $\tau/12$ per incidence of a cut face, and signed joining differences $-h/18$ per placement and turn on the face. A reverse placement has three shares on the seam. The seed has 60 outgoing placements/turns all to the same class. Its reverse has two possible ten-cell sides. The raw measure is $1/|\mathrm{Aut}|$.

The trial independent variation is constant across all 20 points of an attached ten-cell side, including the six it shares with the exterior. It holds the remaining points fixed. I found the sides by cutting two bonds, checked the six common points and matched every reverse placement. I imposed the uniform row plus each attached-side row, to allow an exterior variation too. I also tested the 14 exclusive points, the seam alone and both. This is an outgoing slice test with a join recognizable in the current geometry. A persistent historical mark after a swap destroys the recognizable cut would require extra state. The uniform control includes every point once.

The 174 constrained representatives comprise 1 at size 10, 19 at 20 and 154 at 30. An additional 983 size-30 and 5,220 size-40 amplitudes are free. Their symmetry factors enter the projection. Every rank and seed-elimination call uses integer arithmetic. Projection norms are numerical cross-checks. With $h=0.2$ and bend on, the following are squared norms retained from a unit seed after projecting on the nullspace.

| Stationary variations | Rows | Exact rank | Retained seed norm squared |
|---|---:|---:|---:|
| Uniform | 174 | 174 | 0.46296% |
| Uniform and each attached side | 336 | 329 | 0.01705% |
| Uniform and each interior | 336 | 329 | 0.00630% |
| Uniform and each seam | 336 | 329 | 0.00543% |
| Uniform, attached sides and seams | 498 | 482 | 0.00429% |
| Every possible face as in the earlier test | 10,020 | 3,648 | exactly zero |

The nonzero cases have nonzero amplitude on the immediate joined class, since the seed row forces $\psi_1=(1+\beta/(2h))\psi_0$. They also survive at $h=1$ and $-0.2$. For the attached side at $h=0.2$ the bend-off projection retains 0.56258%. The normalized size-40 shares are 53.26% with bend and 42.97% without it. Reversing the sign gives 72.94%. These projected shares cannot establish a direction of growth.

**Close the test.** Keep either the first 20 or first 174 representatives and delete differences to excluded states, adjusting the diagonals consistently. The uniform stationary operator has exact rank 20 or 174 with bend on at all three strengths. With bend off it has rank 19 or 173. Even the uniform equation has no nonzero stationary solution at zero clock momentum in these closed examples with bend. This diagnoses sensitivity to the boundary. A finite closed truncation does not prove what happens on the infinite web. [Stationary calculations](join_clock_results.txt) · [Earlier face certificate](face_clock_exact_results.txt)

**A more basic failure of the outgoing prescription.** Sum just the attached-side rows to form $K$ in the orthonormal web basis. It has no seed row. At the joined class the seam is in both possible ten-cell sides, so $K_{10}=2g$, while $K_{01}=0$, using indices 0 and 1 and $g=\sqrt{40}h$. This cannot be a self-adjoint clock generator. For the uniform generator $H$, $[H,K]_{00}=2g^2=80h^2$, exactly 3.2 at $h=0.2$. Even counting the join only once leaves the missing incoming amplitude. Simple adjoint averaging still fails commutation on the seed in the tested graphs. If the two clocks have a prescribed causal order, they need not commute. Reversibility still requires the reverse channel. An independently variable complete event would need to specify its incoming action, including how a candidate site is selected in superposition, and its outgoing action together.

## 4. What survives with an actual clock

For H.10, expanding in eigenvectors of $H$ yields the physical norm of a group-averaged test seed
$$
2\pi\sum_\lambda |\widehat f(-\lambda)|^2
\|\Pi_\lambda|0\rangle\|^2.
$$
Any clock packet with nonzero Fourier weight on the seed's spectrum gives a nonzero norm. For a finite spectrum one can choose a smooth packet flat over that spectrum, giving the exact seed at clock reading zero after normalization. Fixing $p_\chi=0$ in advance would keep only $\lambda=0$. That extra restriction explains how a completely consistent clock history can be missed. This argument presupposes the auxiliary clock. It supplies no derivation of an observable clock made of the first ten cells.

I used unit lapse, reference energy zero and the signed trial Hamiltonian in the weighted basis. The evolution is $e^{-itH}$ in dimensionless model time. $H$ is the uniformly summed difference rule above, conjugated by the square root of the symmetry measure. I checked its weighted reverse counts exactly. One complete update can be composed with a faithful graph-frame renewal isometry, as in N.15, if its domains exist. I did not simulate an explicit environment or a source of new capacity. The trial assumes the scalar web alternatives are coherent. Distinguishing which-site records, different couplings or new microscopic moves would change the calculation.

Closed 174-state examples at $t=1$, retaining all internal swaps and removing exterior differences:

| Joining strength | Bend | 10 cells | 20 cells | 30 cells |
|---:|---|---:|---:|---:|
| 0.2 | on | 32.65% | 65.33% | 2.02% |
| 0.2 | off | 31.66% | 66.79% | 1.54% |
| 1 | on | 83.94% | 14.90% | 1.16% |
| 1 | off | 74.48% | 23.82% | 1.70% |

Maximum return error after backward evolution across all controls was below $3.0\times10^{-13}$. The 20-state cutoff with bend on and $h=0.2$ keeps 96.60% at size ten at this same time. The 174-state run with swaps off keeps 93.32%. Late percentages are very sensitive to the generator and the cutoff. [Time evolution and controls](join_time_results.txt)

## 5. What later webs cannot change

Keep the full known rows, including the diagonal contributions of links to the exterior. The seed has only one distinct target. The outgoing and reverse raw rates are $20h$ and $2h$. At the next join, six placements lead to a class with three reverse cuts, and 114 to classes with two. The orthonormal squared couplings are therefore
$$
g^2=40h^2,\qquad
\sum_{j\text{ at }30}|H_{j1}|^2=(6\cdot3+114\cdot2)h^2/3=82h^2 .
$$
In the inherited real model this gives the leading probabilities
$$
P_{>10}=40h^2t^2+O(t^4),\qquad
P_{30}=820h^4t^4+O(t^6).
$$
The first transfer occurs because a nonzero joining matrix element was supplied. Neither leading term is a bend reward. These power series apply to finite real continuations. The bounds below also cover arbitrary self-adjoint exteriors with the same interface.

The first bend-sensitive term in departure from ten cells follows from
$$
P_{10}=1-g^2t^2+
\frac{g^2t^4}{12}\left[\Delta^2+4g^2+
\sum_{k\ne0,1}|H_{k1}|^2\right]+O(t^6),\quad
\Delta=12\tau-22h-4\beta.
$$
In particular $H_{00}=-10\beta-20h$ and $H_{11}=-14\beta+12\tau-42h$. Bend changes the energy gap. For positive $h,\beta$, it enhances early departure relative to bend off precisely when $12\tau-22h>2\beta$ at this order. The crossover at the inherited strengths is $h=0.25591545\ldots$. At equality higher terms decide. The crossover is conditional on the swap library, diagonal convention and assumed couplings. A new turn or different swap count at class 1 can move it. [Series check](join_slide_results.txt)

### Finite-time certificate

I also bounded the result without choosing the unknown exterior Hamiltonian. Fix the complete 174 known rows and their adjoint columns. Allow any self-adjoint continuation on the other webs with those couplings and no new links to the known sector. In particular the other 983 size-30 states are outside the 174, as are all size-40 states. The following intervals are rounded outwards. Time and strength are model units.

| $h$ | $t$ | Probability above 10, bend on | Bend off | Lower bound on 30, bend on |
|---:|---:|---:|---:|---:|
| 0.2 | 0.05 | 0.398368–0.398369% | 0.398150–0.398151% | 0.000726% |
| 0.2 | 0.20 | 6.0082–6.0116% | 5.9613–5.9651% | 0.0528% |
| 1 | 0.05 | 8.9604–8.9686% | 9.0242–9.0320% | 0.1497% |

The opposite signs at the same small time survive arbitrary changes strictly beyond the interface. A departure from the smallest possible state has only one direction available. This does not show a preferred arrow or continued expansion from a larger web.

To check the certificate, write $A$ for the known block shifted by $H_{00}I$, $L$ for coupling out, $v$ for the seed. Let $r(s)=\|L e^{-isA}v\|$. The unitary variation-of-constants formula bounds the state error by $\int_0^t r(s)ds$. The seed return amplitude requires a trip out and back. Expanding once at each end bounds its error by
$$
\int_{x,y\ge0,\ x+y\le t}r(x)r(y)\,dx\,dy .
$$
The unknown intermediate propagator has norm one. This bound uses no norm of the exterior generator. Here $Lv=LAv=0$. The certificate bounds $r$ by the sum of terms $\|LA^kv\|s^k/k!$ for $2\le k\le6$ plus $\|L\|\|A^7v\|s^7/7!$. It bounds $\|L\|^2$ by the maximum absolute row sum of the weighted $L^\dagger L$ in raw coordinates. For the interior propagation it uses degree 32 with remainder $\|A^{33}v\|t^{33}/33!$. The triangle integrals are elementary factorials. All of these checks use rational arithmetic, integer square-root bounds and outward rounding in [the certificate](join_certificate.py). [Exact interval output](join_certificate_results.txt) · [Independent floating comparison with looser bounds](join_bound_results.txt)

## 6. Implication for the next model

A joining can be a coherent physical transition with a time of occurrence on a causal chain. The independent local constraint requires its own derivation. In particular, if a clock first appears when a pocket is complete, a reversible description must specify what the incoming branch carries and what becomes of that clock on removal. This problem already appears at the first matrix element, before any large web is needed.

The useful microscopic target is the ratio of the amplitude for recruitment and its inverse to the amplitude for an existing-capacity switch, including the associated diagonal term and clock normalization. A first falsification test is whether a proposed boundary map reproduces the correct incoming and outgoing adjoint and cadence with no distinguishable order record. The sign result makes calibrating this ratio by demanding growth circular. No measured G was used to decide the sign or select a clock. The saved arc-based swap list is a finite input. Claude's newer order tests found additional homology-preserving candidates. I have not assumed they are all topologically legal or inserted them into the saved rule.

### Reproduction

Run from this review folder with Python, assertions enabled and the earlier helpers present. The saved begin and layer3 tables are inputs. No original simulations, papers or prior review files were edited.

| Script | Purpose |
|---|---|
| [join_clock.py](join_clock.py) | Cut recovery, stationary rows, exact elimination and projection |
| [join_time.py](join_time.py) | Hermiticity, time evolution, commutator and reversal |
| [join_slide.py](join_slide.py) | Timing identity, leakage ranks and small-time expansion |
| [join_bound.py](join_bound.py) | Floating exterior check |
| [join_certificate.py](join_certificate.py) | Rational bounds on the influence of later webs |

Use the free seed pivot test for the stationary equations. An entry pivot by itself does not imply a vanishing entry when the seed is free. The seed equation fixes the nonzero ratio quoted above.
