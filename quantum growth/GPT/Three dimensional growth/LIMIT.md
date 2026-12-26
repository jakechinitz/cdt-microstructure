# A large-start limit for the nearby-rank Hamiltonian

26 December 2026. Analytical result for the reduced model. [Numerical checks](RESULT.md) · [Pre-calculation prediction](SEED_PLAN.md)

## Statement

Take any finite simple regular graph of B stacks and degree z, including the six-neighbour three-dimensional tori. Let k_i be the nonnegative extra height above a base unit and V=B+Σ k_i. Set the kinetic scale g=1 and h=1/(1+z/2). Write T_i for a unilateral raising shift. Put

    a_i(k)=h[k_i+1 + (1/2) Σ_{j~i} min(k_i+1,k_j)]
    C = Σ_i T_i a_i       A=C+C†       J=i(C−C†)
    H = −2r V − A         1/√2 < r < 1 .

This is the previous nearby-rank operator in real time. No restriction to a common height or to a uniform vector at fixed volume is made. Put L=2V−A. Take initial data ψ(0)=exp(iπV) f(0), Y0=⟨V⟩ at time zero. Assume

    ⟨f(0), L f(0)⟩ / Y0  →  0 .

This is a substantial assumption about the start, including phase alignment. The mean height must be large, since L≥B. A broad real, positive envelope times the displayed parity sign has zero initial volume current. The sign places it on the negative volume kinetic branch.

Then, for each fixed finite time interval, the mean volume divided by Y0 converges uniformly on that interval to

    F(t) = 1 + [cosh(2√(1−r²) t) − 1] / (1+r).

The same limit holds for the volume itself in probability if its initial relative spread vanishes. The expected sum of absolute neighbour differences divided by mean volume goes to zero on the same intervals. These are stability and propagation statements for a prepared state. They do not establish attraction from an arbitrary rough state. The estimates are uniform in the number of stacks at fixed degree. Constants may grow with the time interval and with r near the endpoints.

The limiting fractional rate of volume at late time is 2√(1−r²). If physical three-volume is proportional to V, an inferred linear scale grows at one third that rate. Here the large-density limit precedes late time. No interchange with the infinite-time limit at fixed density is proved. A fixed physical conversion of these units, a spatial metric and gravitational field equations require separate evidence.

## 1. An energy that detects departures from common motion

Use subscript 0 for operators with a_i replaced by k_i+1. This subscript does not denote initial time. Summing all upward and downward weights gives

    D0=2V−B
    Φ=D0−D=h Σ_{ij edges} (1+|k_i−k_j|−½ 1[k_i≠k_j]).

Indeed the two sides of a contact supply 2 min(k_i,k_j) plus half when the heights differ, in units h. Therefore, for any vector u,

    ⟨L⟩_u = Σ_k (B+Φ(k))|u(k)|²
               + Σ_{k,i} a_i(k)|u(k+e_i)−u(k)|² .

The hopping defect E=C0−C is nonnegative entrywise with coefficients (h/2)Σ_{j~i}(k_i+1−k_j)_+. The row sum of E+E† is Φ. Thus |⟨J−J0⟩_u|≤⟨Φ⟩_u by twice the product bound. Also L0≤L/h in quadratic forms.

A concrete family has independent envelopes proportional to exp[−(k_i−K)²/(4σ²)] on the nonnegative integers, where σ=K^(1/3). Then Y0 is asymptotic to B(K+1) and ⟨L⟩/Y0=O(1/K+σ/K+1/σ²). The two sources of error are the neighbour differences and the squared gradients. Any σ growing to infinity with σ/K→0 works for this preparation. A sharp number state, even if every height is identical, does not satisfy the gradient condition.

## 2. A commutator estimate for the kink at equal height

We need the form bounds, with constants depending only on degree,

    |⟨i[J0,L]⟩_u| + |⟨i[J0,J−J0]⟩_u| ≤ c_z ⟨L⟩_u .       (*)

The point is to control the nonsmooth minimum in the true hopping. Replacing it by its smooth value without an error estimate would assume the desired result.

For L0 the commutator is −2L0+2B I, by the single-stack raising algebra. The remaining terms split over adjacent pairs. Freeze all spectator coordinates. In the two active coordinates x,y extend u by zero onto the whole integer lattice. The unweighted shift notation below refers to bilateral shifts on this enlarged lattice. The generator

    K0=T_x(x+1)+T_y(y+1)−adjoint

has zero matrix elements across either coordinate boundary. Thus compressing its commutator with an extension of a defect gives the exact quadrant commutator. Up to constants and factors i, the defect W is

    W=T_x(d+1)_+ + T_y(1−d)_+  ±  adjoint,    d=x−y .

Its coefficients grow at most as 1+|d| and have bounded first differences. Put m=1+(x+y)/2. Split K0=mP+R with P=T_x+T_y−T_x†−T_y†. The coefficients of R also grow at most as 1+|d| and have bounded first differences. In [R,W] the products of two undifferenced coefficients cancel because the shifts commute. Each remaining coefficient is O(1+|d|). The same bound holds for [m,W]P. Their forms are controlled by the weighted norm with weight 1+|d|.

It remains to bound m[P,W]. The commutator [P,W] has bounded coefficients and fixed finite range. Inside the quadrant we can replace the left factor m by a factor √m on each side, with bounded form error, since |m(x)−√(m(x)m(x+s))| is bounded for every shift s in the stencil. Let v=√m u, extended by zero. Its two unweighted squared gradient norms are bounded by a constant times

    Σ[(x+1)|Δ_x u|²+(y+1)|Δ_y u|²+(1+|d|)|u|²] .

For example m≤x+1+|d|/2. In the excess term use |Δ_x u|²≤2(|u|²+|T_x†u|²). The derivatives of √m are bounded, and the zero-extension cost on the axes is covered by 1+|d|.

Here is the remaining unweighted bound. Write U=T_x T_y. Then P=(T_x+T_y)(1−U†). Since W commutes with U,

    [P,W]=Q(1−U†),     Q=[T_x+T_y,W].

Q has bounded coefficients. Its row sum vanishes outside a fixed strip |d|≤c. Indeed W acting on the formal constant function produces a function of d affine on each far side, and the row sum of Q is its centered second difference. Subtract the diagonal row sum b(d) from Q. The remaining zero-row-sum stencil is a finite sum of bounded coefficients times shift differences. In the form ⟨v,(Q−b)(1−U†)v⟩, commute each shift difference through (1−U†) and move that last factor to the left. The coefficients depend only on d. Cauchy–Schwarz bounds the result by a constant times the sum of squared gradients of v.

For b(d)(1−U†) Fourier transform along (1,1), using coordinates (d,y). At each angle θ the form is bounded by

    const |1−exp(iθ)| Σ_{|d|≤c}|v_θ(d)|²
    ≤ const |1−exp(iθ)| ‖v_θ‖ ‖Δ_d v_θ‖ .

The one-dimensional estimate follows by telescoping |v_θ(d)|² from minus infinity. Apply twice the product bound and integrate. The result is controlled by ‖(1−U†)v‖²+‖Δ_x v‖², hence by the two squared gradients. This proves the pair bound. Summing over pairs uses each coordinate at most z times. The potential and gradient controls in section 1 now give (*).

These manipulations can first be read on finitely supported vectors. For fixed finite B the finite-range operators have at most linear coefficients. Finite vectors are analytic vectors by the bound on the support after n applications and the resulting product of linear norm bounds. The symmetric generator has a unique self-adjoint closure. Finite polynomial volume moments propagate for finite times by commuting a bounded truncation of V^m through each nearest-shell edge and using the bound on its discrete difference times the edge coefficient. This gives a Gronwall bound uniform in the truncation for each m. For data with all moments finite this justifies differentiation by graph-norm approximation. The stated finite-first-moment result also follows by density in the V^(1/2) form norm and the first-moment bound.

## 3. Follow the common phase without imposing a common height

Write ψ(t)=exp(ip(t)V) f(t), p(0)=π. Choose p solely as a change of frame satisfying

    p'=2 cos p + 2r.

The exact generator in that frame is

    Hrot = cos p L + sin p J
         = cos p Kp + sin p J0,     Kp=L+tan p (J−J0).

This transformation is reversible on the full state space. It removes only the common linear volume term. The phase decreases to arccos(−r), so |tan p|≤√(1−r²)/r<1. By section 1, Kp lies between (1−|tan p|)L and (1+|tan p|)L. The explicit time derivative of Kp is bounded in form by a constant times L. In its Heisenberg derivative the term cos p Kp commutes with it. The remaining commutator with J0 is controlled by (*). Gronwall therefore gives

    sup_{0≤t≤T} ⟨L⟩_f(t) ≤ C(T,r,z) ⟨L⟩_f(0).

This step is why the result needs the high-density preparation and the stated range of r. The condition on r is sufficient for this estimate. Failure of the estimate would not demonstrate a physical transition.

## 4. Volume and fluctuations

The exact current equation in this frame is

    Y' = sin p (2Y−⟨L⟩) + cos p ⟨J⟩,      Y=⟨V⟩.

By subtracting u(k) from u(k+e_i) inside each imaginary current and using Cauchy–Schwarz, |⟨J⟩|≤2√(Y⟨L⟩), since Σ_i a_i(k)≤V. Also |Y'|≤2Y. Hence on any fixed interval

    Y/Y0 = exp(∫ 2 sin p dt) + O_T(√(⟨L⟩_initial/Y0)+⟨L⟩_initial/Y0).

Solving the scalar phase equation gives the stated F. For example put θ=π−p. Then θ'=2(cos θ−r), and F=(1−r)/(cos θ−r). F(0)=1, F'(0)=0 and F''(0)=4(1−r). The latter is the acceleration of the limiting curve, not automatically a limit of second derivatives. It was separately checked for the product packets.

For concentration, apply the current identity to a smooth bounded test function φ of s=V/(Y0 F(t)) with compactly supported derivative. Every edge has the same test-function increment φ'(s)/(Y0 F)+O_T(Y0^−2). The summed error is O_T(Y/Y0²). The imaginary-current contribution is O_T(√(Y⟨L⟩)/Y0). For the real part use 2 Re(u' conjugate(u))=|u|²+|u'|²−|u'−u|². Moving the test derivative by one site costs O_T(Y/Y0²). The terms from the gradient and 2V−D cost O_T(⟨L⟩/Y0). What remains is 2 sin p ⟨s φ'(s)⟩, exactly canceled by the explicit time derivative since F'/F=2 sin p. The initial concentration thus propagates in probability. Finally Φ controls the sum of neighbour differences, proving the spatial estimate.

This establishes a conditional expanding limit of the reduced operator. It leaves open the production of these initial packets, growth for arbitrarily late time at fixed starting size, the underlying complete-vertex coupling, and a four-dimensional de Sitter metric.
