# Can the interior sustain expansion?

Claude's Continuing layers/quant.py appeared during the front calculation. It starts from B=20, uses g=0.05, price q per unit, and a prescribed hopping g√((B+n)(n+1)) between total counts n and n+1. This is a different state space from a single continuing sheet. Here is an independent construction showing exactly when that hopping follows from local moves.

**Conditional yes.** Allow every one of B marked original relationships to support an ordered line of persistent extra units. Count one original plus one per added unit as volume in this reduced model. There is no end to how many additions can occur on a given line. Lines are independent. An added unit introduces one additional possible insertion gap. The present state is a vector (k₁,…,k_B) of nonnegative occupancies, with total n. Different orders of reaching the same vector all interfere. The model omits lateral bonds, a tetrahedral volume calculation, new matter and birth-front costs. It tests the counting step in isolation.

## The distinction between one move and one endpoint

At a line with k extra units there are k+1 gaps. Placing another identical unit in any of those gaps gives the same final line of length k+1 if there is no surviving marker. Give each allowed elementary insertion amplitude g and each removal the conjugate. Three different choices of what counts as a contribution then give per-line matrix elements

| Prescription | Strength from k to k+1 |
|---|---:|
| One distinct final relation graph, as in the finite subset operator | g |
| Square-root normalization control | g√(k+1) |
| k+1 separate elementary contributions with aligned phases | g(k+1) |

The last option still changes one unit per step. It changes the total matrix element between the two configuration states. Coherent addition is required for distinct contributions with one endpoint. That principle alone does not tell us whether the gap labels are physically distinct histories, gauge copies, or associated with different phases. At k=1 this is already a factor of two in amplitude and four in short-time transition probability. If the positions leave physical records, the Hilbert space itself must be enlarged.

The earlier marked strip calculation had the same single-line ambiguity. The new check constructs the many-line graph and tests whether the uniform count sectors are actually preserved.

## Exact reduction in the aligned case

For any composition at count n the outgoing sum of insertion strengths is g(B+n). For any composition at count n+1 the reverse sum is g(n+1). The row and column sums are each constant between these two levels. The normalized uniform sums form an invariant subspace, including a diagonal q(B+n). Its exact off-diagonal magnitude is the geometric mean of the two sums, g√((B+n)(n+1)). This argument needs the uniformity or some other closure condition. Averages alone give just a projection.

Counting each resulting vector once instead gives a projected strength g B √((n+1)/(B+n)). It is bounded by gB. The number of nonempty lines that can lose a unit varies by shape. The uniform count subspace then leaks. In the explicit four-line graph with total cutoff 32, at time 1, g=1 and q=0, the probability outside that subspace is 28.47% for one-per-result, 11.87% for square-root and below numerical resolution for aligned gaps. The graph has 58,905 states. [Direct evolution and cutoff check](data/bulk_results.csv)

## No rate supplied

An independent numerical solution of B separate local generators factorizes exactly from empty because the lines do not interact. This avoids both a total-count hopping input and a truncation to uniform states. With B=20, g=0.05, q=0 at time 30, [the results](data/claude.csv) are

| Per-line rule | Mean count including seeds | Standard deviation |
|---|---:|---:|
| One per result | 52.994 | 3.819 |
| Square-root | 65.000 | 6.708 |
| Aligned gaps | 110.677 | 22.401 |

Increasing the per-line cutoff from 128 to 256 changes those means by less than 1.3 × 10⁻⁹. At q=0 the one-per-result mean grows at most linearly by the bound on the current, the square-root law gives B(1+g²τ²), and the aligned rule gives B cosh²(gτ).

For aligned gaps, write K₀=k+1/2, K₊|k⟩=(k+1)|k+1⟩ with K₋ its adjoint. They obey [K₋,K₊]=2K₀ and [K₀,K₊]=K₊. The single-line Hamiltonian is −g(K₊+K₋)+qK₀ plus a constant. Taking two time derivatives of K₀ and using energy conservation gives

    ⟨V⟩ = B [1 + (2g sinh(wτ/2)/w)²],     w²=4g²−q².

The threshold is quadratic and above threshold sinh becomes an oscillating sine after cancellation of i. Independent per-line evolution reproduced this formula with both signs of q, including the threshold and oscillatory regimes. For q=±0.05 the mean is 96.749. Growth is strongest at q=0. The count increase is powered by the assigned transition multiplicity, and this test does not explain a positive dark energy driving expansion.

For a slowly varying count phase, a linear hopping gives the desired magnitude scaling of the quadratic response. The expansion of −2J cos(p) also contains −2J at p=0. A signed kinetic Laplacian with compensating diagonal would be a different generator. No such term was added here.

## Next decisive geometry check

Use a persistent line with one added unit and fixed external neighbours. Insert the next unit before and after the first. Identify the two sources, final boundaries and any record by the paper's actual physical equivalence. Check the intermediate four-dimensional fillings and relative action. The alternatives are one identified contribution, two indistinguishable contributions with a measured phase difference, or distinct final sectors. The answer decides whether the aligned rule has microscopic support. After that, test whether neighbouring lines couple in a genuine three-dimensional web and whether their multiplicity survives. Agreement of a reduced count with a growth curve alone cannot decide either point.
