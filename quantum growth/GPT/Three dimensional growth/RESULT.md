# Which connected starts expand?

26 December 2026 · [Large-start derivation](LIMIT.md) · [Numerical checks](RUN.md) · [Initial test plan](PLAN.md) · [Second prediction](SEED_PLAN.md)

**The reduced operator admits an expanding large-density limit. The sparsest connected state instead shows a strong return.** The expanding result assumes a broad, nearly even quantum state with the correct relative phases. I have no derivation of that initial state from the complete vertex.

![Two different tests of the same rule](starts.png)

## One rule throughout

The [port study](../Port%20returns/RESULT.md) supplied the candidate. In units g=1, a stack of k extras with z neighbours has raising amplitude

    [k+1 + ½ Σ_neighbours min(k+1,k_neighbour)] / (1+z/2).

The reverse has the identical amplitude. H=qV−A where A contains the positive hoppings, V counts one base unit plus the extras for every region and q=−1.98 in the main test. The value q is a benchmark total diagonal coefficient. It has no established identification with the cosmological constant. The negative kinetic branch, fixed port budget, half split, common histories, overlap convention and duration remain model assumptions.

The full Hamiltonian acts on all stacks together. Its exponential includes changes at multiple sites and all intermediate heights in the cutoff. The generator has single-event entries. There is no separately defined simultaneous multi-cell vertex. The cubic grid is a given set of relationships between stacks. The internal event count and active rank contacts can change. Full four-dimensional fillings and the emergence of this grid are outside the calculation.

## Starting with just the base units

The periodic 3×3×3 grid has 27 sites. I also used a smaller, skew periodic quotient of the same cubic lattice with 14 sites. Both have six distinct neighbours per site. The 14-site quotient has short extra loops and high symmetry. Neither box represents a macroscopic three-dimensional universe.

| Base sites | Maximum extras | First sampled peak of mean volume | Following low | Status |
|---|---:|---:|---:|---|
| 14 | 14 | 15.978 | 14.089 | |
| 14 | 16 | 15.984 | 14.092 | |
| 14 | 18 | 15.986 | 14.095 | Reversal passes the predeclared cutoff check |
| 27 | 9 | 30.389 | 27.299 | |
| 27 | 10 | 30.516 | 27.244 | Size of reversal unresolved |

The largest 27-site basis I constructed covers 1,203,322,288 marked configurations in 966,976 exact symmetry classes. I used it for the spectral check, and ran the time series through ten extras. This distinction matters because the largest basis still cannot hold a complete extra layer. On 14 sites the peak has standard deviation 2.19 and mean 1.84 sites with extras. In the secondary q=−1.70 scan the results still depend materially on the cutoff, so I did not classify the reversal there.

**The 14-site return is robust to arbitrary higher shells of this operator.** A bound on the omitted part of the unitary evolution puts the probability of the bare graph below 28.0% at time 2.375 and above 93.2% at 4.875, subject to ordinary numerical precision. This controls one probability. Rare large states can affect the unbounded mean volume more. Two modes carry 92.1% of the initial spectral weight at the final cutoff. Their energy separation predicts a phase recurrence at 4.732. The same prediction was already 4.732 with only twelve extras allowed. This early return does not require reaching a new complete layer.

On 27 sites the bare-state probability is at most 9.6% at time 2.25 and at least 13.9% at time 4.722 by a separate bound. This only establishes a partial recovery. The large return seen at cutoff ten is not certified at that magnitude. These data provide no evidence of sustained growth from the bare start in the tested interval. They do not exclude later escape.

## Starting from a populated state at rest

Claude's updated Nearby ranks work, recorded after the first plan, described expansion from much larger prepared states on seven mutually connected lines. The original simulation started at the bottom of the number spectrum. I took that difference seriously and derived an independent limit on the full stack graph.

Let r=−q/(2g), and τ=gt. For 1/√2<r<1 the [derivation](LIMIT.md) gives, for each fixed finite time interval as the initial units per stack increase,

    ⟨V(τ)⟩/⟨V(0)⟩ → 1 + [cosh(2√(1−r²) τ) − 1]/(1+r).

The initial quantum state has small relative neighbouring height gaps and a smoothly varying amplitude envelope after the alternating sign (−1)^V is removed. Real envelopes give zero starting volume current. An exact height eigenstate does not meet the condition. The proof controls the error caused by the minimum in the actual hopping and allows independent variations of all heights. It also controls the relative roughness and volume fluctuations for initially concentrated packets. The formula describes the growth of a prepared smooth region. It does not show that arbitrary irregular initial data become smooth.

At late times in that limiting curve, the volume grows exponentially with rate 2g√(1−r²). A three-dimensional length inferred by taking the cube root would have rate 2g√(1−r²)/3. At r=0.99 this gives 0.0940g. The time-dependent expansion rate starts at zero. There was no expansion profile in the steps. The large-density limit precedes the late-time limit. A permanent exponential phase for a single finite-density state has not been established.

### Independent checks

I used uncorrelated Gaussian height amplitudes centred on K extras per stack, with probability width K^(1/3). These packets were chosen to test the large-density argument. They are not a unique ontology prediction.

For these initial states the exact fractional acceleration at time zero can be computed from a double commutator, including the two-site terms. This yields the same local expression on any simple six-neighbour regular graph, including the 27-site grid. There is no time extrapolation in this test.

| Centre K | Initial volume acceleration / volume, g=1 and r=0.99 |
|---:|---:|
| 17 | −0.07398 |
| 41 | −0.02668 |
| 83 | −0.00261 |
| 128 | +0.00779 |
| 1,024 | +0.03177 |
| 65,536 | +0.03948 |
| Limit | +0.04000 |

The first positive integer in the scan was 92, and 18 at r=0.97. These are preparation-dependent sign changes for the initial acceleration. They are neither universal minimum sizes nor guarantees of later expansion.

For an independent finite-time check I propagated every configuration of two stacks through a high cutoff. At r=0.85 and τ=1.5 the mean volume ratios for K=4, 12, 24, 48 were 1.596, 1.715, 1.758, 1.786, approaching the prediction 1.828. At K=48 the last two cutoffs differ by 0.00037. At r=0.99 and τ=2 the K=48 result was 1.066 against a limit of 1.082. These are two-stack checks of a theorem on regular graphs. I did not evolve a fully populated 27-site grid to late time.

## Implication for de Sitter

The same volume law works on a cycle and on a cubic grid. It cannot establish spatial dimension. The calculation supplies a conditional flat-slicing expansion candidate, given a large phase-aligned seed, the assumed real-time generator, and a volume and clock interpretation. It does not show a de Sitter metric emerging from a history sum, propagation with the required light cone, or parity with CDT.

**Next independent decision.** Determine whether a state prepared by the allowed history sum actually has the phase alignment and low relative gradients used in the proof. The diagnostic is ⟨2V−A⟩/⟨V⟩ after removing the alternating sign, with g=1. A large state specified only by its volume can fail this condition completely. A preparation test can measure it without prescribing a desired expansion curve.
