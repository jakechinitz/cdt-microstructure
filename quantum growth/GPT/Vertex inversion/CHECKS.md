# Checks behind the link calculation

[Main result](RESULT.md) · [Test plan](PLAN.md)

## What the paper fixes

Line numbers refer to the full Entropic Scalar EFT.tex source on 26 December 2026.

* Section 3.3, lines 397–424, specifies alternatives and the role of records. Q.11b, lines 20248–20277, counts relabelling classes with the chosen sewing and measure. There is no second drawing order for one fixed incidence.
* H.8, lines 6976–7029, gives full replacement. For a normalized preparation R, its adjoint satisfies R*(O)=Tr(ρ* O)I. The isometry exports the old register and prepares the new one with its fresh purification. The squared amplitudes sum to one. No norm increase follows from an extra incoming port. Separate graph dynamics can still couple to an operator.
* Q.8, lines 19299–19348, gives one stationary operator direction for equilibrium replacement, permits an arbitrary geometric rigging map in its factorized construction and retains a possible geometry-dependent finite capacity contribution. H.10 and the summary at 19738–19744 leave the geometric factor underdetermined.
* Q.11, lines 19765–19862, gives 1680 states, the equivariant encoding Fock(4) times a 105-state residual, a maximally mixed four-mode marginal and a coherent one-copy bond with spectrum 0,1,1,2. The occupations are encoded modes. They do not duplicate the original seven-label data. On the one-copy subspace H_e=I−X_e. Restricting X_e to the symmetric vacuum gives one. The net change rule additionally identifies directed active links in a history patch with exchange channels in a common frame. The paper directly defines its bond vacuum on spatial graphs. That identification is part of the new coupling.
* Q.11a, lines 20066–20113, explicitly transports the common frame and specifies a symmetric divergence operator for the selected metric count variables. Its exact extension to a height graph would need a measure, ordering, potential and metric map. The alternate diagonal in this experiment tests one consequence. It is not a derivation of that whole operator.

## Does a closed loop already pay enough?

Section 24, lines 2617–2632, uses shared seven-valued labels on a spatial host. As a separate estimate I put its hard-injectivity local weight on the undirected side graph of the four-event patch. The gap closes a square. The tip makes a four-site open chain. This projection discards the directed split links and treats unused ports as a bath. Its boundary differs from the full four-dimensional metric comparison. A faithful replacement calculation cannot simply multiply these two models.

Let A_ijkl vanish on repetitions and otherwise equal exp(−η K²), where K²=48−[(Σm)²−Σm²]/3, m=−3…3. Orientations contribute the same multiplicity. At η=0.0298668443935 the 1680-state enumeration gives mean K²=50.222915 and entropy 7.4198000. Let h be a unit-norm boundary message and M_ij=Σ_kl A_ijkl h_k h_l. Then

    Z_square / Z_path = Tr(M⁴) / (hᵀ M⁴ h).

For h uniform this includes the normalized base measure for each label. For a self-consistent tree exterior h is the positive unit eigenvector of M(h), so the ratio is 1+Σ_{j>1}(λ_j/λ_1)^4. I checked both contractions by explicit label sums. At zero closure strength with exclusion still enforced this gives exactly 1+6/6⁴. With the physical closure weight the uniform and tree ratios are 1.00507942 and 1.00476142. If the latter were used directly alongside the previous Euclidean score, the product would be 0.99531933. With pure geometric phases a ratio above one instead has a small positive sign. The row called side_loop feeds this last conditional factor into the two-line Hamiltonian. Neither use is fixed by the paper. See [loop.csv](loop.csv).

## Why a tempting square root fails

An exploratory postulate allowed a step if two of its active incoming virtual half-ports could transfer one occupation. Sum the squared transfer operators over ordered pairs. In a basis vector with N occupied out of m ports the eigenvalue is N(m−N). Its support is the binary test 0<N<m. Given permutation symmetry, simultaneous occupation inversion, rejection of uniform occupations, admission of a mixed pair and persistence of eligibility after adding another input, the test is unique. I enumerated all 256 complementary symmetric tables through four ports.

The local maximally mixed marginal gives p_m=1−2^(1−m). A tip has the split plus one incoming side, while a gap has the split plus two. Thus p_tip=1/2 and p_gap=3/4. The accepted norms have ratio √(3/2), remarkably close to the old illustrative 1.2222. The target was known first. Crucially this is a ratio of norms into different capacity states. The two normalized accepted states have overlap √(2/3) on nested reference ports. Coherent return to the same vacuum has matrix element p, not √p.

I solved the three-geometry star with one shared reference on three one-copy bonds, 24 states. The raw move couples the centre to each leaf through the corresponding support projector and its adjoint. At times from 0 to 2π with bare strength one it can put 92.91% outside the reference sector. It still reverses to within 7×10⁻¹⁶ in vector components. Projecting the Hamiltonian to the reference sector beforehand gives couplings 0.5 and 0.75 with leakage below 2×10⁻¹⁵. That projection is another assumption. A hard gate has p_1=0 and cannot seed a layer on a single split arrow. Requiring a symmetric deterministic test to accept either single input, and remain eligible under extension, forces acceptance everywhere. [Contact results](contact.csv).

The absolute scale matters. For a pair with tip a and gap b≥a per insertion position, D=(a+b)(V−1)−(b−a)max(1,|k−l|). For the initial bare pair with H_diag=qV and |q|>a+b, energy gives the all-time bound

    ⟨V⟩ ≤ 2 + 2a / (|q|−a−b).

At |q|=1.98 in bare units even the optimistic square-root model is bounded by 5.476 and the projected model by 3.370. In general a passive filter with b≤1 must have a+b≥1.98 for unbounded mean here. For positive exponential growth the strict inequality is necessary, so b/a<1/0.98. This conclusion concerns this fixed price and the reduced symmetric pair only. A replacement that changes the price or supplies extra exchange strength evades it.

The pair called closed_rescaled uses (0.8,1.2) instead of (0.5,0.75). Its Hamiltonian coincides with the link rule for c=2 and z=1 at matched g=1. It reaches 19.91 mean units at gt=4. This equivalence is limited to the two numbers in that pair. The filter fails the seed check, whereas the exchange rule permits a seed. The rescaling is explicit. [Pair results](pair_240.csv).

## Checks on the four-stack test

The exchange postulate and four-stack experiment were developed after the initial filter tests. They are exploratory. I kept the benchmark price and the common kinetic normalization explicit. No fit was made to steady expansion.

A useful short-time check on the cycle starts with two additions. For uniform hopping, all ten configurations at V=6 have equal leading amplitudes. Under the link rule the first addition has strength g/2. For the second, repeating that site has strength g, its adjacent site g, and its opposite site g/2. Two different intermediate states contribute when the sites differ. In the absence of distinguishing records the four adjacent outcomes therefore have twice the leading amplitude of each of the other six. The leading conditional unevenness becomes 56/132 compared with 32/60. This result does not depend on either diagonal.

The equal-strength count subspace stays uniform because the sum of predecessor weights is n for n extras, and the sum of successor weights is n+B. The reference conditional unevenness is therefore an exact combinatorial average, independent of the volume cutoff. For the unbounded reference each stack has a geometric distribution with mean extras m. The difference of two independent stacks has mean absolute value 2m(m+1)/(2m+1), giving the control 2m/(2m+1) for the ratio of means on the cycle.

The cycle computations use normalized orbits under rotations and reflection. Every microscopic edge contributes, divided by the square root of the two orbit sizes. Symmetry is a computational reduction of the marked-stack Hamiltonian. It does not fix an unmarked gravitational path-integral measure. At 52 extras the reduced matrix has 49,427 states. The largest reported norm and energy errors for the two link cases there were below 2×10⁻¹³ and 2×10⁻¹². At gt=2 the fixed-price link mean was 7.90979 and 7.91015 at cutoffs 32 and 52. Its conditional unevenness at V=12 was 0.432206 and 0.432212. The alternate diagonal gave 0.665386 and 0.665386. The control has appreciable cutoff error at 32, so the main result uses the exact infinite control. [Matched outcomes](matched.csv).

The next discriminating quantity is the phase slope of the diagonal return amplitude. For example compare (2,2,2,2) and (8,0,0,0), both V=12. Their R values are 4 and 18. After subtracting any independent shape potential, the fixed price predicts zero diagonal difference. The divergence choice predicts +14h=+7g for the concentrated state. For real time, ⟨s|exp(−itH)|s⟩=1−itH_ss+O(t²). Merely counting exits probes a different coefficient. A calculation from the independent microscopic history prescription would have to set the clock and implement the same boundary and reference state for both returns.

## Reproduction

Use a fresh sibling directory with copies of these Python scripts. Output files use exclusive creation to preserve saved results. Keep the existing ../Valley test directory in place for links.py. Use NumPy, SciPy and Matplotlib with one BLAS thread. The recorded runs used Python 3.13. Run in this order.

    python -B loop.py
    python -B contact.py
    python -B growth.py
    python -B links.py
    python -B ring.py
    python -B matched.py
    python -B show.py

[Local transfer](loop.py) · [Contact matrices](contact.py) · [Pair evolution](growth.py) · [Actual link counts](links.py) · [Cycle evolution](ring.py) · [Matched observables](matched.py) · [Figure](show.py)
