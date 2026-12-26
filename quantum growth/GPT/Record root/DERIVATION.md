# What can a blank record determine?

Companion to [the results](RESULT.md). All statements about dynamics here concern the reduced stack operator. Time below means τ = gt. Energies are divided by g.

## 1. Boundary data and records

Source locations in the full paper, Entropic Scalar EFT.tex, in the copy read for this work

| Location | Relevant distinction |
|---|---|
| §3.3, lines 397–444, G.7, 6454–6466 | History probabilities depend on boundary data. Cosmological preparation remains open. |
| H.8, 6976–7027, H.14, 10261–10288 | The complete reset exports the old register. The schedule and destination matter for interference. |
| N.13, 16004–16060 | Spectral constraint in a homogeneous metric description. It contains both frequency signs. No identification of the stack generator with that constraint has been established here. |
| P opening, 17865–17882, P.4, 18075–18093, P.9, 18762–18798 | Recoverable past records and possible exports are different. Minimal elements may be multiple. No phase prescription follows from the minimal-record domain. |
| Q.11a, 20066–20087, Q.11b, 20228–20272 | Common-frame information leakage matters. Euclidean counting requires a further map to a real-time boundary vector. |

Take a fixed simple connected z-regular graph of B regions. Write k_i ≥ 0 for stack extras, n = Σk_i, V = B+n, h = 1/(1+z/2). Use

    C|k⟩ = Σ_i a_i(k)|k+e_i⟩
    a_i(k) = h [k_i+1 + ½ Σ_{j~i} min(k_i+1,k_j)]
    A = C+C†,   J = i(C−C†),   H = qV−A,   q = −2r
    Y = ⟨V⟩,   Y′ = ⟨J⟩,   E = ⟨H⟩.

A common blank past factor permits every vector exp(ipV)f ⊗ |blank⟩. For real f, both p=0 and π give zero instantaneous volume current, identical configuration probabilities and opposite ⟨A⟩. The Hamiltonian is held fixed. This is an underdetermination result whenever both preparations are allowed on the minimal domain. A superselection rule for total size or perfectly distinguishable records of adjacent sizes would instead give ⟨C⟩=0 in the reduced state.

Put U=(−1)^V, L=2V−A. The alternating packet condition of the [earlier limit](../Three%20dimensional%20growth/LIMIT.md) is

    δ = ⟨ULU⟩/Y = 2 + ⟨A⟩/Y → 0
    E/Y = 2(1−r)−δ.

At fixed r<1 the preparation requires extensive positive energy. Conserved bounded E from a tiny initial packet cannot give this condition at arbitrarily large Y. For incoherent neighbouring sizes δ=2. For any state the triangle inequality on hopping edges gives 2|⟨C⟩|≤⟨D⟩ where D is the row sum of A. Thus

    Y′² + (qY−E)² ≤ ⟨D⟩² ≤ (2Y−B)².

Using equality as a cosmological equation would require a separate saturation argument.

## 2. Equal counts and opening cost

The exact row sum on the infinite graph is

    D = 2V−B−Φ
    Φ = h Σ_{ij edges} (1+|k_i−k_j|−½ 1[k_i≠k_j]).

Even the optimal phases give δY≥⟨B+Φ⟩. For equal probabilities among marked compositions of n, a pair satisfies

    Pr(min(k_i,k_j)≥s | n) = binom(n−2s+B−1,B−1) / binom(n+B−1,B−1)

with zero numerator when 2s>n. Summing over s≥1 gives n/(2B)+O_B(1), from the sum of (1−2s/n)^(B−1) with uniformly O_B(1/n) error per term. Thus the typical mean absolute gap is n/B+O_B(1). Even superposing such shells with arbitrary phases gives liminf δ≥hz/2 as Y→∞, equal to 0.75 at degree six. This tests a marked flat count. Actual causal histories could weight spatial arrangements differently.

The [port construction](../Port%20returns/RESULT.md) gives hMM†=T+A, T=hB+2n=2V−h(1+z)B. With f=Uψ, total opening cost is

    R = ⟨T−A⟩_f = δY−h(1+z)B
      = Σ_{k,i} a_i(k)|f(k+e_i)−f(k)|² + Σ_k (T−D)(k)|f(k)|².

Here T−D=Φ−hzB/2≥0. Zero requires constant f by connectivity, impossible for a unit vector. At a finite cap the diagonal retains all ports, with f=0 outside. This rules out exact cancellation there too. Both the ordinary minimization and the generalized one with denominator ⟨T⟩ yield a unique positive f up to phase by irreducibility of the shifted negative matrix, conjugating by T^(−1/2) in the latter case.

Broad high packets in the earlier limit give inf R/⟨T⟩=0. Any sequence approaching it must have Y→∞. Otherwise a bounded-Y subsequence has uniformly small norm tails outside large finite shells, giving a strongly convergent subsequence of unit vectors. Then R→0, and lower semicontinuity of the square sum gives a forbidden unit kernel vector. Consequently δ→0 along the per-port sequence. This selects no finite scale. The total-cost finite-cap trend is numerical. Identifying either cost with the amount of recorded past would be an extra physical rule.

## 3. Positive amplitudes

As a check replace the hopping by a_i=k_i+1, omitting contact dependence. Then [C†,C]=2V−B exactly without an upper cutoff. Direct differentiation gives

    Y″ = 2⟨[C†,C]⟩−q⟨A⟩ = (4−q²)Y+qE−2B.
    w = 2√(1−r²)
    Y/Y₀ = 1 + [1+(qE−2B)/(w²Y₀)] (cosh(wτ)−1)    for Y′(0)=0.

As Y₀/B→∞, initial ⟨A⟩/Y₀→±2 gives coefficients 1/(1−r) for positive and 1/(1+r) for alternating amplitudes. The contact model has further commutators. The previous alternating limit controls its trajectory, while the positive phase can cross cos p=0 outside that proof. The finite positive-sign test uses the actual contact model.

## 4. Conditional energy selection with two directions

Fix B and 1/√2<r<1. For a sequence of normalized initial vectors with Y₀→∞ assume

    ‖(k_i/Y₀−1/B)ψ‖ → 0 for all i
    ‖(T_i−T_j)ψ‖ → 0 for neighbours
    ‖Hψ‖/Y₀ → 0.

Here T_i raises stack i by one, unrelated to the port diagonal T. These are strong initial smoothness, relative phase coherence and RMS energy assumptions. The last depends on a choice of energy zero. Exact Hψ=0 would give stationary evolution.

Extend by zero to the bilateral integer lattice. The first assumption implies vanishing boundary mass, V/Y₀→1 in RMS and both raising and lowering coefficients divided by Y₀ approaching 1/B in RMS on the packet. This follows from the Lipschitz minimum, setting the lowering coefficient to zero at k_i=0. By connectivity all shifts agree on ψ to vanishing norm error. Their adjoints agree too by commuting bilateral unitaries. For S=T_1,

    Cψ/Y₀ = Sψ+o(1),    C†ψ/Y₀ = S†ψ+o(1)
    ‖(S+S†+2r)ψ‖ → 0.

Multiply by S. The roots of the resulting polynomial are z_±=exp(∓ip_*), p_*=arccos(−r). Put

    ψ_± = (S−z_∓ I)ψ / (z_±−z_∓).

They sum exactly to ψ, have physical support and satisfy ‖(S−z_±)ψ_±‖→0. Unitarity and distinct eigenvalues give asymptotic orthogonality. Each component retains height concentration since a shift changes one height by one, and relative shift coherence since shifts commute. Along any subsequence with nonvanishing component weight, normalize that component. Then ⟨C⟩/Y₀→z_±, so Y′(0)/Y₀→±w.

Remove the phase by f_±=exp(∓ip_*V)ψ_± after normalization. This gives ⟨L⟩_f/Y₀→0. The proof in sections 2–4 of the [previous limit](../Three%20dimensional%20growth/LIMIT.md) now uses a constant phase p=±p_* since p′=2cos p+2r=0. In that frame K_p=L+tan p (J−J₀) is comparable to L because |tan p|<1. The same commutator estimate gives ⟨L⟩_f(τ)=o(Y₀) on each fixed time interval. The current and bounded-test-function estimates then give both mean convergence and concentration in probability

    V(τ)/Y₀ → exp(±wτ) on the corresponding normalized component.

Real initial data give conjugate components of equal asymptotic squared norm 1/2. For τ≠0 the two limiting volumes are distinct. Restricting to disjoint neighbourhoods and using Cauchy–Schwarz makes the interference vanish for bounded functions of scaled volume. The initial scaled second moment is bounded and remains bounded at fixed time by the moment estimate in the previous proof. Thus the mean tends to cosh(wτ). With a uniformly bounded scaled fourth moment the second moments converge too and the coefficient of variation tends to |tanh(wτ)|. These statements take high density before late time.

For example, two conjugate phase modulations of the earlier wide product Gaussian satisfy the hypotheses in equal superposition. Their shift errors vanish with inverse packet width and the coefficient errors vanish with relative width. This proves the conditions are compatible. It does not derive such packets from a blank record, prove the numerical filter has this limit, or identify the alternatives with durable recorded branches.

## 5. What can be learned from a first export?

Suppose a nondestructive configuration copy sends |k⟩|blank⟩ to |k⟩|b_k⟩. Tracing out the geometry gives the record state Σ_k |ψ(k)|² |b_k⟩⟨b_k|. Conjugate inputs give identical records at preparation, even with a distinct tag for every k. The geometry density matrix element ρ_kl acquires the factor ⟨b_l|b_k⟩. Thus perfectly distinguishable total sizes erase adjacent-shell coherence even though they give no initial direction information. This conclusion extends to any pointer measurement diagonal in configuration. A phase-sensitive export or transfer of the entire coherent state is a different channel.

After unitary evolution, the two initial conjugates can have different configuration probabilities. For equal priors and two normalized test inputs with classical distributions p and q, guessing the more likely input at each readout gives success 1/2 + Σ|p−q|/4. Any tag depending only on k is bounded by the full configuration result by the triangle inequality. This is a discrimination experiment between two prepared inputs. It does not assign a prior classical direction to an interfering superposition.

For the disturbance experiment let P project onto V>98, Q=I−P and W=exp(−iH/2). At the middle of the interval the coherent vector is u=Wψ. Copying one orthogonal bit and ignoring it yields final volume probabilities ‖Π_v WPu‖²+‖Π_v WQu‖² in place of ‖Π_v Wu‖². Their difference is precisely the omitted interference with sign reversed. The complete state including this record evolves isometrically. One half the sum of absolute histogram changes measures disturbance. A later erasure or coherent reuse of the bit changes that calculation. No extra measurement is performed in the primary growth runs.
