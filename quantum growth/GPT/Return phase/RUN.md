# Verification and reproduction

26 December 2026 · [Interpretation](RESULT.md)

## Local return

[returns.py](returns.py) checks the Q.11 bond algebra, enumerates [all V=12 states](fixed12.csv), constructs neighbourhoods of depths 1, 2 and 3 in the full height graph and saves the [phase table](phase.csv). The small-depth Δ=32 checks compare the dense matrix exponential and eigenspectrum to the independent reduction below. The bare local diagonal is zero before adding a common volume energy. The virtual states are extra model assumptions.

For G=M M†, each normalized eigenvector of G with eigenvalue s has an invariant two-state sector after adjoining its normalized image under M†, except for the decoupled null space. Its eigenvalues are

    E± = (Δ ± √(Δ²+4hΔs))/2 .

The weights of the slow and fast parts on the original vector are E+/(E+−E−) and −E−/(E+−E−). Summing the corresponding phases gives the bare return exactly. Assigning E− in the original eigenbasis gives the dressed block with the positive-overlap identification of the slow sector. This avoids cancellation in the small energy. At fixed neighbourhood and increasing gap, E− tends to −hs. In phase.csv, finiteTime is minus the phase divided by time at gt=0.001. instantaneous is the bare Hamiltonian diagonal reconstructed from the two spectral weights. The short-time and large-gap limits need not commute.

The largest error of a central off-diagonal matrix element from its limiting value at the last gap was below 0.000091g across the saved depths. The depth-one to depth-three shift in any of the four minimal central energies at that gap was below 0.000000001g. Matrix exponentiation and reversal checks on the small stars passed at 1e−11. Endpoints near the neighbourhood boundary have truncated incidence. The large-gap result is local at a specified finite volume. At fixed gap, increasing the number of channels indefinitely can invalidate the reduction. The gap scan holds h fixed by changing the coupling as √(hΔ).

**Additional symmetry check.** In the one-copy sector of an isolated unmarked Q.11 bond, an operator conserving total occupation and invariant under endpoint exchange commutes with X. It cannot take the symmetric vacuum to the antisymmetric excitation, since ⟨−|O|+⟩ = −⟨−|O|+⟩. The ordinary exchange X and the identity both obey this restriction. Equal height alone does not imply this symmetry of the whole web. A directed reference, a second odd operator or a larger intermediate geometry could allow an excursion. The example coupling Z in returns.py is odd and explicitly uses an endpoint convention. In particular there is no extra return channel from the isolated symmetric exchange term alone. An unconstrained scalar potential is a separate possibility.

## Real time

[races.py](races.py) propagates all ordered height pairs with a Chebyshev expansion of exp(−itH), matrix row bounds for the rescaling and Bessel coefficients. It checks a small cutoff against SciPy expm_multiply for both diagonals. There is no projection onto symmetric states and no measurement before observation. n=k+l is cut off while the diagonal is taken from the infinite operator. The off-diagonal part remains Hermitian. Runs with six extra units on one line start from a number eigenstate, not an outgoing semiclassical packet.

* [Initial cutoff comparison](races.csv) uses 160 and 300. [Larger check](extended.csv) uses 416, and 240 for the longer equal-start test. The largest norm and energy errors over these saved rows are 1.17×10⁻¹² and 8.40×10⁻¹².
* At gt=3 with a six-unit lead, comparing 300 to 416 changes either mean by less than 0.00003 units and either probability of being level or ahead by less than 0.000001. For the equal start at gt=5, comparing 240 with 416 changes either mean by less than 0.0014 units. The largest mass in the last ten extra-unit shells of the 416 runs at the reported endpoints was below 1.3×10⁻⁸.
* [bins.py](bins.py) repeats the equal start with cutoffs 200 and 312. In [matched.csv](matched.csv) the conditioned imbalance at 20 units and gt=5 changes by less than 4×10⁻⁸. The main results use 312 for conditioned bins. The unconditional imbalance in the other tables is the ratio of two means. The field p_reached_or_above is the instantaneous probability of l≥k. It is not a cumulative crossing statistic.
* The moving-shape comparison was suggested by the 26 December log in Space from bits 2026-12-25 and the independent calculation in Free webs 2026-12-26/Moving shapes. This experiment uses the actual two-valued link rule, no random strengths. The diagnostic q/g=−1.98 was inherited from the earlier tests.

## Reproduction

Copy the scripts to a fresh research directory. Saved outputs use exclusive creation. Python with NumPy, SciPy and Matplotlib suffices. The recorded runs used single-threaded BLAS. Run in this order.

    python -B returns.py
    python -B races.py
    python -B extended.py
    python -B bins.py
    python -B plot.py

[Extended evolution script](extended.py) · [Plot script](plot.py) · [Figure](comparison.png)
