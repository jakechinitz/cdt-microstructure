# A false positive for the volume test

The ordered question family can mimic a round volume profile under averaging, while its full graph metric fails an exact spherical test. This is independent of any assignment of interior angles to cubes.

## Four events suffice

Use the ordered family in [BRIDGE.md](BRIDGE.md), with m divisible by three. The sign strings are exactly the strings with at most four sign changes. Evaluation of a quartic gives the upper bound. Choosing a simple root in each desired gap realizes every such word. Consider the all-zero word O and three words A, B, C, each with a single different third of the bits set to one. Each lies at normalized angle π/3 from O. Every pair among A, B and C is at 2π/3.

On a unit sphere A, B and C would be unit vectors with mutual dot products −1/2. Their sum would have squared norm zero. Yet the dot product of O with their sum would be 3/2. This contradiction holds in every dimension and at arbitrarily large m. Continuity excludes uniform vanishing distortion. It is an obstruction for this family, not the isotropic ensemble of [DISTANCE.md](DISTANCE.md).

## Why averaging obscures the obstruction

At a constant-sign beginning the limiting normalized shell density is $6p(1-p)$, agreeing with the fixed-pole calculation of the refined cuts. With beginnings and endpoints **both** uniform among events, almost every word has four change positions at large m. These are uniformly chosen sets of four gaps, with an independent starting sign. Two such words have eight distinct changes between them with probability tending to one. Their disagreement occupies four or five of the nine spacings between ordered random cuts. The nine normalized spacings are uniform on their simplex in the limit. The fraction of disagreement is therefore the equal mixture of Beta(4,5) and Beta(5,4), or Beta(4,4). Its density is $140p^3(1-p)^3$. The relative L2 error to the normalized sine-cubed prediction is **6.56%** in the limit, inside a 10% tolerance. At finite sizes it can be much smaller.

## Testing the other sampler

I implemented the rank-five three-term sign test used by Claude's hist7.cpp independently in [mutate.py](mutate.py). A proposal flips one five-subset and all its antisymmetric copies when the sign axiom survives. A sweep is one proposal per five-subset on average. I used three seeds each for two starting classes at 12, 16, 20 and 24 questions, measured at 0, 10 and 60 sweeps. I checked exact chamber count throughout the sampled checkpoints. The experiment is a short diagnostic. No assumption of uniform final sampling or mixing between starting classes is justified.

In each of three subsamples per observation, I drew up to 384 distinct events uniformly. A round unit four-sphere would make $K_{ij}=\cos(\pi d_{ij}/m)$ a positive semidefinite Gram matrix of rank at most five. I took the largest five eigenvalues, clipped them at zero and normalized the resulting vectors. RMS error of the reconstructed pairwise angular distances is reported as a fraction of diameter. It is an in-sample reconstruction and may overstate quality. The table also gives the discarded Frobenius norm relative to K and the mean shell-profile error from 48 sampled beginnings per subsample. The distance calculation uses bit disagreement. The independent graph proof applies directly to realizable arrangements. No vector realizability was assumed after the mutations.

| 24 questions | Shell error | Pairwise distance error | Discarded matrix norm |
|---|---:|---:|---:|
| Ordered, initial | 1.51% | 5.00% | 28.76% |
| Ordered, 60 sweeps | 1.24% | 5.09% | 29.65% |
| Isotropic, initial | 2.01% | 3.80% | 23.28% |
| Isotropic, 60 sweeps | 1.82% | 3.81% | 23.31% |

The better mean shell fit does not identify the better metric. A gap survives this short test. Individual sample distances in a discretization need not be exactly spherical. What matters is how the distortion scales with size and how well the chains forget their starts. This experiment does not decide the limiting mutation ensemble. [All checkpoints](mutation.csv).
