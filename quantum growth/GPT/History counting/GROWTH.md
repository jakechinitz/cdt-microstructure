# Shape-dependent amplitudes and the Euclidean check

[Counting result](RESULT.md) · [Numerical comparisons](variation.csv) · [Neighbour test](rough.csv) · [Spectrum](euclidean.csv)

## What the price means

I previously described q=0 as zero dark energy when interpreting the reduced many-line calculation. That identification was unsupported. The earlier calculation measured the effect of a total diagonal price. Claude's proposed detuning works algebraically on the negative branch. Identifying it with the paper's physical vacuum energy needs a microscopic calibration and a clock.

The test holds fixed the reversible rule H = q V − A on lines with nonnegative extra populations k_i. There are B original units, V = B + Σ k_i. A is the weighted adjacency and each edge changes V by one. With k+1 aligned equal contributions on a line, its matrix element is g(k+1). The uniform sums reduce exactly to the count hopping g√((B+n)(n+1)) for n=V−B. At large n the leading symbol is V(q−2g cos p). Near p=π+u and q=−2g+ε it is

    H ≈ ε V − g V u² + O(g V u⁴) + terms subleading in V.

This has the negative volume kinetic sign. In the homogeneous count model, the asymptotic rate of the mean volume for |q|<2g is w=√(4g²−q²)=√(4gε−ε²). The corresponding rate of a length inferred from mean volume is w/3. The approximation w≈2√(gε) holds only near ε=0. The exact mean starting at B is B[1+(2g sinh(wt/2)/w)²]. At q=−2g the exponential rate vanishes, while the mean still grows quadratically as B(1+g²t²). At q=0 the volume rate is largest. Symmetry under q→−q of the population from this basis state does not fix the kinetic sign or the physical branch.

## No threshold stated only as a percentage

Twenty initial units, each with its own count, start at zero extras. I varied the effective **amplitude per insertion position** by a fraction d. A removal uses exactly the same edge weight as its reverse. These are tests of the effective generator once histories have been combined. No measured ragged-layer rate was put in. A fractional change of matrix element is a proxy for varying numbers and phases of local moves, with no claim that fractional histories exist.

1. Fixed variation. Half the lines have g(1+d) and half g(1−d). Use the exact independent line solutions. At q=0 every line grows exponentially for d<1, and the fastest eventually dominate. The shape becomes uneven. At general q each line has its own threshold.
2. Alternation. A line has amplitude g(k+1)[1+d(−1)^k] from k to k+1. At the same total count different allocations have different row sums. The strong and weak links alternate forever. I diagonalized the local generator at cutoffs 320 and 640 and factored the independent lines.
3. Neighbours. Couple ten pairs of lines. A move adding to height k with neighbour l has amplitude g(k+1)(1+d) for k<l and g(k+1)(1−d) otherwise. This gives extra weight to filling a low place. I evolved the full two-line matrix without imposing uniform count states. Each pair's total extra population is cut at 112 and 208. A longer near-edge check uses 144 and 240.

Here are mean total units at gt=2. Only the uniform case and the fixed-line control assume uniform coefficients along each line.

| Variation | Fixed at q=0 | Alternating at q=0 | Neighbours at q=0 | Neighbours at q/g=−1.98 |
|---:|---:|---:|---:|---:|
| 0 | 283.08 | 283.08 | 283.08 | 102.15 |
| 1% | 283.30 | 280.77 | 276.25 | 99.99 |
| 5% | 288.56 | 205.90 | 245.54 | 92.25 |
| 10% | 305.22 | 116.09 | 195.34 | 84.09 |
| 25% | 431.39 | 39.56 | 76.74 | 64.63 |
| 50% | 1037.39 | 21.09 | 26.43 | 39.47 |

The largest relative cutoff difference at gt=2 is 0.213% in the first neighbour scan and under 0.000001% in the near-edge scan. Maximum absolute probability normalization error across the saved finite calculations is 1.5 × 10⁻¹³. Later rows in the CSV include times with stronger cutoff effects. The neighbour table measures finite-time populations. It does not establish an asymptotic exponential rate.

### A counterexample for arbitrarily small variation

For alternation on one infinite line let N=k+1. Split the hopping into strong even-to-odd links S and weak odd-to-even links W. Each part separately consists of disjoint pairs. On a normalized state,

    ‖Sψ‖ ≥ g(1+d)(‖Nψ‖−1)
    ‖Wψ‖ ≤ g(1−d)‖Nψ‖
    ‖Hψ‖ ≥ (2gd−|q|)‖Nψ‖ − g(1+d).

On finite cutoffs with the highest k odd no strong pair is cut. These estimates thus hold uniformly along an increasing sequence of cutoffs. The infinite half-line operator is unambiguous on the closure of finite vectors for d<1 by the divergent sum of reciprocal hoppings. Equivalently the usual defect-vector recurrence gives a boundary current whose nonzero limit would require a divergent sum of |ψ_k ψ_(k+1)|. The estimate extends by graph closure when 2gd>|q|. Energy norm is conserved. At q=0 from a bare line, mean N is bounded by (1+d)/d at all times, for every d>0. A mean rate per place remaining positive does not suffice. This exclusion does not apply near q/g=−1.98 for the d values in the table.

## A bound directly relevant to irregular shapes

Let D(S) be the sum of absolute off-diagonal strengths out of a state S, including both directions. With Y=⟨V⟩ and energy E, the complex sum of oriented adjacent products of state amplitudes, weighted by twice the positive hopping, has real part qY−E and imaginary part of magnitude |Y'|. The triangle inequality and 2|ab|≤|a|²+|b|² give

    (Y')² + (qY−E)² ≤ ⟨D⟩².

Hence if ⟨D⟩/Y tends to a constant c along a growing branch, its asymptotic fractional rate cannot exceed √(c²−q²). A necessary condition for sustained positive exponential growth is c>|q|. This uses the simple diagonal qV. Additional shape potentials replace qY by the mean total diagonal. No inference about sufficiency follows.

For the neighbour test, define R=Σ_pairs max(1,|k−l|). Counting the four edges at a pair, with the absent negative-height moves carrying zero strength, gives D=2gV−gB−2gdR away from the numerical cutoff. A cutoff can only decrease D. At q=−2g+ε and E=qB,

    2gd ⟨R⟩ ≤ gB + ε(Y−B).

If Y grows without bound, the limiting upper bound on relative roughness is ε/(2gd). In the run with d=0.10 and q/g=−1.98, ⟨R⟩/Y fell from 0.333 at gt=2 to 0.129 at gt=4. The conditional late bound is 0.10. At gt=4 the two cutoffs give mean units per pair 25.491 and 25.510. This is encouraging for the imposed local preference. A finite ratio over two times is insufficient evidence for asymptotic smoothing. The real web still needs a measurement of this correlation.

## Euclidean tension

For a single homogeneous line, |⟨A⟩|≤2g⟨N⟩−g. Broad packets far up the line, with constant or alternating phase and width diverging more slowly than their center, approach the energy slopes q−2g and q+2g. This gives these precise distinctions.

- H is bounded below for q≥2g. For q<2g its energy goes to −∞ along a sequence of states, so exp(−βH) is unbounded for every β>0. The condition |q|≥2g would include the wrong sign for this convention.
- For q≤−2g the opposite generator −H is bounded below. In the exponentially growing band neither sign is bounded below. Reversing the sign changes the proposed continuation.
- Strict q>2g gives trace convergence for the ordinary positive-temperature sign by comparison with the linear number operator. At q=2g the semigroup is bounded but its trace diverges. For example choose normalized flat packets on disjoint intervals [m,2m] with geometrically increasing m. Their kinetic edge terms give uniformly bounded energy. Convexity gives a uniform positive lower bound for each of their heat-kernel diagonal entries.
- Even an unbounded heat operator can have some finite matrix elements for short times. For one bare line the vacuum return is exp(−qβ/2)/[cos(wβ/2)+(q/w)sin(wβ/2)] up to its first pole, by the same raising and lowering algebra as the real-time solution. Its pole is βg=π/2 at q=0 and about 1.00335 at q/g=−1.98. The short-time calculation and finite spectra are in tests.py and euclidean.csv. These are diagnostics for the reduced Hamiltonian.

Q.11b is a selected Euclidean sum with its own volume prescription, symmetry factors and normalization. At fixed total volume an overall volume factor cancels from normalized relative weights. The paper explicitly leaves the relation to the signed count generator open. The spectral obstruction rules out using this unbounded real-time operator directly as a globally bounded heat transfer in the growing band. It does not prove the paper's fixed-volume sum diverges.
