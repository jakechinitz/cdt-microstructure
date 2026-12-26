# From links to the regional equation

26 December 2026. Units throughout the effective single-region formulas absorb the reference volume and use 8πG₀ = 1. The ordering, reference lattice and choice of unit lapse are inputs. The effective volume spacing δ and the width-sector action unit ε below are numerical parameters in two different tests. Neither has been calibrated to the paper's physical scales.

## 1. The spatial stencil follows by elimination

At each B vertex of a reference diamond web the four neighbouring A values are x_i, x_(i+e1), x_(i+e2), x_(i+e3). Suppose there is an equal quadratic cost on each link. Minimizing over the B value b gives

    b = (x₁+x₂+x₃+x₄)/4
    min_b Σ_r (x_r−b)² = (1/4) Σ_{r<s} (x_r−x_s)².

Summing these stars counts every undirected FCC bond once. The six positive directions are e_i and e_i−e_j for i<j. With prefactor 2(m/B)² the result is xᵀLx in the previous regional code, including its 1/2, for m regions across a coordinate period B. [Independent checks](algebra_20261226_143532_460521/result.json) compared both the action and the force on four random fields. Relative errors were below 3 × 10⁻¹⁶. Integrating a Gaussian B variable gives the same quadratic term and a constant determinant for fixed weights. Time derivatives for B, changing weights or changing state counts can change this conclusion.

This fixes the neighbour pattern exactly on a regular reference graph. It does not choose x, the overall coupling, or the gravitational sign. Substitution x = V^(1/6) and the spatial coefficient +4 in the action come from the chosen conformally flat gravitational branch. A fluctuating graph has not been proved to coarse-grain to this precise fixed reference stencil.

## 2. The sign comes from the selected metric branch

In the full theory source, N.10, lines 15683–15723, the measured cut areas determine g. For the volume V = √det g one has dV/dg = V g⁻¹/2. In this coordinate the paper's inverse kinetic tensor contracts to

    D[dV,dV] = [tr((V I/2)²) − (1/2) tr(V I/2)²] / V = −3V/8.

Here the second trace is squared after taking the trace. Multiplying by 16πG₀ gives −3V/4 in our units. Twenty random positive metric checks gave worst relative error 1.56 × 10⁻¹⁵. On the unit-lapse isotropic branch this leaves

    H = Σ_i [Λ V_i − (3/4)V_i P_i²] − 4 χᵀLχ,    χ_i = V_i^(1/6).

Writing h = −P/2 gives Vdot = 3hV and hdot = Λ/2 − 3h²/2 − (2/3)V^(−5/6)Lχ. This is exactly the continuous law discretized in the previous counts.py. At the operator level, reduction before quantization and projection after quantization need not agree. The full paper retains a Hamiltonian constraint. Independent initial rates with flat spatial metric are generally off that constraint and the vacuum momentum constraint in the isotropic truncation.

The relevant distinction is explicit in Q.11a, lines 20026–20113. Normalized shifts on a symmetric pattern sector have unit amplitude. The nonlinear conductances then use the selected action and measure. Q.11a also distinguishes aligned, coherently renewed capacity from exported graph labels. H.10 near lines 9131–9139 leaves the geometric configuration space to a further premise. Many pasts tell us to combine amplitudes in the same final physical state. They do not identify a graph Hamiltonian uniquely.

## 3. An exactly soluble model of indistinguishable insertions

Take a marked K₄,₄ patch and select the four bonds between two B and two A vertices. Replace those bonds by a chain through n units. Each unit consists of two new A and two new B vertices. Adjacent pairs of layers are joined by all four cross-links. The old patch supplies the ends. All vertices keep four distinct neighbours. The [implementation](quantum.py) tested 231 gap insertions for n from 0 to 20. After ordering the anonymous layers, inserting in any gap gives the identical target. Removal is the inverse on this family. This is a thin repeated strip, with the wrong macroscopic dimension. Its use is to test what a count law could establish.

Postulate a local transition term g for every gap including its reverse, equal phases, no retained position record and a common marked frame. Then ⟨n+1|H|n⟩ = g(n+1). This coherent sum assumes the terms are physically distinct contributions in the generator. If the histories are gauge copies counted once, if amplitudes are normalized differently, or if the position goes to a distinguishable record, the sum changes. Equal final graphs by themselves do not fix the multiplicity. Add the signed difference-operator diagonal −g(2n+1), which annihilates a locally constant count amplitude, and a volume phase Λδ(n+1/2). The half offset is an ordering convention. The fixed cap contributes only a constant to the volume potential.

Define K₀|n⟩ = (n+1/2)|n⟩, K₊|n⟩ = (n+1)|n+1⟩, K₋ = K₊† and β = Λδ−2g. Then

    H = β K₀ + g(K₊+K₋)
    [K₋,K₊] = 2K₀
    K₀″ = (4g²−β²) K₀ + β H.

The last identity is an operator identity in Heisenberg time. Since H is constant it determines K₀(t) as a linear combination of its initial value, derivative and H. Applying this combination to the initial vector yields both the mean and the variance without a large-n truncation at late times. For the infinite chain a nonzero square-summable solution to H*ψ = ±iψ would have to satisfy Σ_{j≤n}|ψ_j|² ≤ |g|(n+1)|ψ_n ψ_(n+1)| by summing imaginary parts up to n. Dividing by n+1 and summing is impossible, since the left sum diverges and the right is finite. This gives zero deficiency indices. The finite checks also preserve norm. Short-time evolution by an independent matrix exponential at time 0.35 agreed with the moment formulas to within 4 × 10⁻¹³. The initial 768-state cutoff for δ = 1/16 left a discrepancy of 1.38 × 10⁻⁶. Increasing it to 1,536 resolved the boundary error.

For the volume V = δ(n+1/2), the large-count, slowly varying phase symbol is

    H(V,P) = ΛV + (2g/δ)V[cos(δP)−1].

To recover the paper's leading term requires gδ = 3/4. The factor of V comes from coherent gap counting. The value and sign of gδ come from section 2. On this choice,

    (4g²−β²)/9 = Λ/3 − Λ²δ²/9.

Where this is positive and the growing mode has nonzero coefficient, its positive square root is the asymptotic log rate of the cube root of the mean count. Zero Λ gives polynomial growth, and reversing the sign of the signed kinetic term at positive Λ gives an oscillatory mode. Both signs respect the connectivity and unitarity requirements. This directly disproves a derivation of the sign from those requirements alone.

At δ = 1/8 and Λ = 3, the expanding packet had relative count scatter 0.316 at time 6. A sharp minimum-count start gave approximately 1.00. The same late mean rate can coexist with very different fluctuations. A mean expanding volume does not distinguish a thin strip from three-dimensional space.

## 4. Conditional many-region limit

Use one such count coordinate per material region and the star energy from section 1. Take the slowly varying phase limit with V large compared to δ. The resulting Hamilton equations are

    Vdot = −3V sin(δP)/(2δ)
    Pdot = −Λ + 3[1−cos(δP)]/(2δ²) + (4/3)V^(−5/6)Lχ.

At δ → 0 these give section 2. In [coupled.py](coupled.py) the force is formed by eliminating four-link stars at every evaluation. For 6³ regions initialized at V=1 with the old nonuniform P, the time-three length ratios were 17.415, 18.722, 19.060 and 19.145 for δ = 1/4, 1/8, 1/16 and 1/32. The limiting run gave 19.173. The corresponding rate for δ = 1/32 was 0.999481. This tests the classical symbol. There is no numerical evolution of a fully entangled state of 216 regions here. Neither a collection of strips nor that symbol has been identified with the actual growing diamond boxes.

## 5. Why quantizing an entire layer fails in this construction

For the implemented blocks a = k/k₀, V = a³. A canonical variable change gives −p_a²/(12a). Use a symmetric midpoint difference Hamiltonian on integer widths k≥1 with effective action unit ε, iε ψdot = Hψ. The off-diagonal magnitude is

    g_k = ε² k₀³ / [12(k+1/2)].

The diagonal contains the signed difference term and Λa³. This is a natural test choice. Other orderings, branch couplings, long jumps and time variables require separate arguments.

For any real diagonal observable f, the current across k,k+1 is bounded by 2 g_k |ψ_k ψ_(k+1)| / ε. With f=k², (2k+1) cancels the denominator. Cauchy–Schwarz gives d⟨a²⟩/dt ≤ ε k₀/3. With f=k³, the divided difference is 3(k+1/2)+1/[4(k+1/2)]. Using 2|xy| ≤ |x|²+|y|² gives

    d⟨a³⟩/dt ≤ (ε/2) ⟨k⟩ + ε/36
               ≤ (ε k₀/2) √⟨a²⟩ + ε/36.

With S = ⟨a²⟩ at time zero and A = ε k₀/3, integration gives

    ⟨V(t)⟩ ≤ ⟨V(0)⟩ + (S+At)^(3/2) − S^(3/2) + εt/36.

This excludes sustained exponential volume growth at any fixed resolution for this operator. Diagonal potentials, including neighbour-dependent diagonal curvature, do not change that bound. If other regions are present, Cauchy–Schwarz applies to their conditional state vectors. The bound does not exclude a long finite classical window as k₀ increases. It does not exclude general microscopic Hamiltonians.

I tested normalized packets of width 0.12 in a with phase −2h(a³−1)/ε, h=0.85 and ε=0.5. The [width runs](width_20261226_143706_471078/) used cutoffs of 6k₀ and 9k₀. Length ratios at t=3 changed by at most 1.1 × 10⁻¹⁴ with the larger cutoff. The obstruction comes from the step representing an ever larger physical volume, not the finite upper boundary. The next microscopic test should allow fixed-volume changes inside a partial layer and should check the coupling of those intermediate states to long waves.
