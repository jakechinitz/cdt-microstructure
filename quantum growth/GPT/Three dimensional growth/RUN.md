# Independent checks and reproduction

[Result](RESULT.md) · [Large-start proof](LIMIT.md)

## Bare evolution

The 27-site lattice is Z₃³. The 14-site lattice is Z₂ × Z₇, with axial steps (1,1),(1,2),(1,3) and their negatives. It is a quotient because these steps commute and generate the group. Its uncoloured graph is bipartite with just the opposite equal-index site omitted on each side. The hopping and measured observables are invariant under simultaneous permutations of the seven labels and swapping the two parts. The larger box uses translations and the full cubic symmetry group.

I count each marked configuration once. An orbit vector is the sum over the orbit divided by the square root of its size. For each representative all single additions are included with target entries weighted by √(source size/target size). The reverse is the transpose. This is exact from the invariant initial state. I checked the orbit counts independently by Burnside averaging the fixed-pattern generating functions ∏cycles(1−x^length)^−1. The sum of orbit multiplicities agrees with the number of weak compositions in every shell. I also checked all interior row sums in the marked measure and the initial upward amplitude √B/4. Symmetry reduction here gives no assumption about symmetry factors of four-dimensional histories.

Time evolution uses the Chebyshev expansion of the matrix exponential on a row-bound interval. The removed scalar phase is common. Smaller cases were checked against SciPy expm_multiply. At the largest primary time-series cutoffs the observed norm and energy deviations were below 1.1×10⁻¹³ and 3.2×10⁻¹⁴. The coefficient of initial extra volume is B t²/16, verified in both boxes. Time series have spacing 0.125 and 0.25 in g=1 units for 14 and 27 respectively. The 1% cutoff test compares the last two extrema at the two largest cutoffs to the excursion amplitude.

The equal-strength comparison is analytic. Replacing all insertions by k+1 and retaining all reverses gives a uniform amplitude on each total shell from a bare start, since the two sums into an individual configuration depend only on the total. Thus the column equal_gap uses the orbit multiplicities. The exact unbounded mean extras in this control are B[2 sinh(wt/2)/w]² with w²=4−q². The actual nearby-rank runs have [14-site bin data](skew18_cut18_-1.98_bins.csv) and [27-site bin data](box3_10_cut10_-1.98_bins.csv). These bins are sparsely populated and do not establish large-volume smoothing.

## Bounds without assuming a hard wall in the actual dynamics

Let P denote all shells through N, H_N=PHP and R=(1−P)HP. Only the top shell can escape. In marked coordinates the maximum sum of outgoing weights at that shell is at most N+B/4 and incoming weights on shell N+1 sum to at most N+1. These follow directly from min(k_i+1,k_j)≤k_j for additions and min(k_i,k_j)≤k_i for removals. Thus ‖R‖²≤C²=(N+B/4)(N+1). Compression cannot increase the norm.

Let p(s) be the probability on shell N in the truncated evolution from the base. Duhamel's identity bounds the omitted state norm by C∫√p. For the return amplitude insert the identity a second time on the other leg. The exact leg outside P has norm bounded by the same integral (at negative time the shell probability is unchanged). This gives

    |a(t)−a_N(t)| ≤ C² ∫_{s,u≥0, s+u≤t} √(p(s)p(u)) ds du.

[bound.py](bound.py) first uses the simpler bound C²∫(t−s)p(s)ds. [early.py](early.py) partitions time into 48 intervals of width d, integrates the shell probability on each, and bounds the integral of C√p in interval i by b_i=C√(d∫_i p). It then sums b_i b_j over rectangles i+j≤47, covering the triangle. The reported probability bounds square the clipped amplitude interval. See [14-site bounds](pieces14.csv) and [27-site bounds](pieces27.csv).

For the refined integral a 28-node Gauss rule is exact on the squared norm of the degree-27 time Taylor polynomial about each subinterval centre. For the centered Hamiltonian of norm ≤s, the uniform vector remainder is at most (s d/2)^28/28!. The actual values at quadrature nodes use the Chebyshev recurrence and the shell Gram matrix. The Bessel tail uses |J_j(x)|≤(|x|/2)^j/j!. The code includes both analytical allowances and a 10^−11 numerical cushion on the probability. These are numerical bounds with ordinary floating-point evaluation, not interval-arithmetic certificates.

For the later 27-site recovery, [echo.py](echo.py) takes the two highest normalized Ritz vectors f₀,f₁ in the truncated space. In the full space their residuals squared are at most the measured squared interior residuals plus C² times their top-shell probabilities. Evolve u=cos(a) f₀+sin(a) f₁ with signs aligned to the base. The trial evolution just phases the two vectors. At T=2π/(E₀−E₁) they rephase. Integrated squared residual is T times their weighted squared residuals since the rotating cross term integrates to zero. Cauchy–Schwarz therefore bounds the return distance of u to its initial ray by δ=T√(cos²(a)r₀²+sin²(a)r₁²). In ray angle the base can turn by at most twice its initial angle to u plus 2 asin(min(1,δ/2)). Each a supplies a valid bound. The best tested one gives return probability ≥0.13972 at 4.72179. See [echo.csv](echo.csv). A finite spectral decomposition is a diagnostic, not an assertion of an infinite eigenstate.

## Initial acceleration and populated checks

In the parity-transformed basis H=A−2rV and Y''=2⟨[C†,C]⟩−2r⟨A⟩, where C raises one height. For a product vector the diagonal part of the commutator uses the difference of squared upward and downward coefficients. The ordered two-site term for k,l going to k+1,l−1 is

    (h/2) [ 1(l>k) a_i^+(k) + 1(l≤k+1) a_j^−(l) ] .

The coefficients in this expression are evaluated before the move with the actual neighbouring heights. Both indicators contribute for l=k+1. This boundary term was caught by the independent direct test. With independent starting envelopes the other z−1 neighbours can be averaged exactly because each term is linear in their contributions. The square on the diagonal includes its conditional variance. [accel.py](accel.py) checks the result against direct application of the raising and lowering matrices on two, four and seven sites, the last with degree six. The Gaussian sum is cut at approximately ten widths. This is an initial-state identity only. Time evolution does not assume factorization. [verify.py](verify.py) checks the scalar solution and scans integer K. [seed.py](seed.py) uses the exact pair amplitudes up to the cutoff, and checks a small case by direct sparse exponentiation. At r=0.85 some later times in [seed.csv](seed.csv) have significant probability near the cutoff. The main comparison stops at 1.5 for this reason.

## Reproduce

Use a new empty directory with copies of these Python files. The runs used Python 3.13, NumPy, SciPy, Numba and Matplotlib with single-threaded BLAS. The largest builds require working memory beyond the compressed file sizes. Existing outputs are preserved by exclusive creation.

    python -B space.py 3 10
    python -B space.py 3 11
    python -B skew.py 18
    python -B walk.py box3_10 7,8,9,10 -1.98,-1.70 8 0.25
    python -B walk.py skew18 10,12,14,16,18 -1.98,-1.70 8 0.125
    python -B bound.py
    python -B modes.py
    python -B echo.py
    python -B early.py
    python -B seed.py
    python -B accel.py
    python -B verify.py
    python -B figure.py

[14-site time series](skew18_cut18_-1.98.csv) · [27-site time series](box3_10_cut10_-1.98.csv) · [Modes](modes.csv) · [Acceleration](acceleration.csv) · [Initial scan](startscan.csv)
