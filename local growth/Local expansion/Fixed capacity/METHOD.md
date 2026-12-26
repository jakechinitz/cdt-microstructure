# Integer expansion model

The starting point is the earlier Local expansion classical reduced action. There is one new interpretation of its scale variable and an explicit construction for affected four-link blocks. These choices are hypotheses. They do not supply a microscopic derivation of the effective action, a causal four-dimensional filling, the stock of unconnected capacity or a quantum amplitude.

## What drives a count change

Each of m³ periodic material regions has an integer k ≥ 1. It contains a diamond block of width w = 2k and N = 2w³ sites. The volume of a site stays fixed throughout a run. All regions start with k = k₀. One can change the unit in different resolution runs. A block's length scale a = k/k₀ is read from the integer. The total dimensionless length is the cube root of the ratio of current to initial total counts. Force evaluation never reads a continuous scale history.

Set V = a³, χ = V^(1/6). With equal reference regions the previous reduced Lagrangian, up to common normalization, is

    Σ[−Vdot²/(3V) − ΛV] + 4 χᵀLχ.

The momentum is P = −2 Vdot/(3V) = −2h. The Hamiltonian is Σ V(Λ−3P²/4) − 4 χᵀLχ. Hamilton's equations in the continuous approximation give

    adot = h a
    hdot = Λ/2 − 3h²/2 − (2/3) χ⁻⁵ Lχ.

L is the positive regional Laplacian with primitive directions e_i and e_i−e_j for i<j, both signs, weight (m/3)²/2. Their second moment gives the inverse oblique metric 2I−11ᵀ/2. This approximation couples whole regions, including diagonal neighbours. It does not derive the force from individual ports. It is also possible to evolve a momentum with the count frozen. That control is why the reported growth rates use only counts.

At each step compute g = hdot. Add dt k [h + dt(g+h²)/2] to the signed timing accumulator and perform the nearest integer number of width changes. Subtract the issued integer. Carry the remainder, at most half a quantum, into the next decision only. Update h using the average of g and the force at the new integer and predicted rate h+dt g. Integer rounding is an extra rule. The timing variable holds pending change. It contributes zero physical volume, gradient or probe inertia. Signed decreases are allowed in the code, with a stop at the lower bound. None occurred in these expanding cases. The continuous and blocked controls are explicitly separate branches.

The expanding solution is expected. Without the neighbour term hdot = Λ/2−3h²/2, so the positive fixed point is √(Λ/3) for Λ>0. This is a classical discretization test of whether the count, graph and waves realize that dynamics. It cannot establish a new prediction for Λ. The original nonuniform initial data still violate the full vacuum constraints of a purely isotropic metric. The matter-like wave has no backreaction.

## How adjacent blocks fit

The B site at integer triplet b normally goes to four A sites at b and b+e_i. On each upper face shift the B representative at (w−1, even, even) in cyclic coordinates to (−1, even, even). No representative satisfies two shift conditions. In each 2×2 transverse tile there are now three forward and three reverse crossings. The three forward origins are the nonzero corners 10,01,11. The reverse origins are three ports on the shifted B. The latter's fourth port already reaches A00 on its own side.

For two neighbouring blocks, map the smaller face's tile centres into the larger face by integer floor in each axis. It is injective. Join matched tiles exactly as on a flat face. Cap any surplus on the large side. On an upper face the unmatched forward B sites 10,01,11 go to A01,A10,A00 in order, all distinct, each changing both transverse coordinates. On a lower face the shifted B reaches A10,A01,A11 in addition to A00. Every A port is filled once. Upper caps from different directions cannot duplicate an endpoint, since different pairs of coordinates change. This rule needs only the two widths at a face. The whole web never waits for all regions to finish a generation.

For w≥4, paths through unshifted B sites connect the A sites within a block. A triplet with no upper coordinates can descend to zero one coordinate at a time. With one upper coordinate descend that coordinate first. With two upper coordinates and the third odd below the upper edge, descending an upper coordinate works. If the third is even, move it by one to an odd value below the upper edge first. From all three upper coordinates, descending one reaches the two-upper case. Every shifted B has its internal attachment. At w=2 the internal lower and upper groups can be separate. Across a matched face the upper group links to both groups of a width-two destination, or to the connected interior of a larger one. Thus all upper groups and larger interiors communicate, and every lower group receives an attachment. Periodic boxes have at least two regions per direction. [Graph checks](tiles_20261226_141619_279301/graphs.json) cover 5 uniform cases, all 256 binary 2×2×2 masks of widths two and four, and 32 irregular cases. The numerical graph is rebuilt in arrays. A width change can rearrange a whole face and the probe state of a whole block. No fixed bound on real communication time per update has been shown.

## Independent transport checks

[Transport](transport.py) uses explicitly built sites and edges with equal weights. Apply three unit twists around the periodic box. Choose the three site-coordinate corrections minimizing the sum of squared edge differences with each twist fixed. The conjugate-gradient solve is a diagnostic. It does not feed back. Sum the outer products of the corrected Cartesian edge differences once per bond and multiply by two to obtain K. The chart defines the windings only. An ordinary flat diamond of width n gives K = nI exactly. The long-wave length estimator is det(K)^(1/3), motivated by K = √det(g) g⁻¹ for a three-dimensional box. The stored tensor eigenvalues are divided by (sites/2)^(1/3) for reporting. This normalization cancels when reconstructing K. The comparison becomes det(stored tensor)^(1/3) versus one. The length measurement is in the zero-frequency limit. The second diagnostic averages unweighted graph distances to all sites from 16 random origins per snapshot. It uses different origins across slices.

[Moving wave](moving.py) evolves all sites, on both sublattices. Each has unit inertia, and each of four links has the same fixed force coefficient 4(2mk₀/3)² throughout. The wave starts at primitive mode (1,−1,0), frequency 4π/3. Every 0.01 it takes a symmetric kick-drift-kick step and then updates the graph if needed. On changed blocks the new fields are quadratic least-squares fits to the nearest 28 old periodic chart samples. Momentum is diluted by old count over new count and corrected by a blockwise constant to preserve its sum. The fit is a classical remap. It assumes a chart and sample access. It has no information-preservation proof or microscopic port-round budget. No amplitude, length or energy is adjusted to the benchmark.

The reference is the earlier 21³ continuous reduced-model solution sampled by cubic interpolation at current site coordinates. Each physical site has equal weight in the relative field RMS. The [uniform control](isolate.py) instead integrates a single Fourier mode analytically for each piecewise constant count interval, keeping the comoving canonical momentum across jumps. Its smooth counterpart uses 10,000 midpoint intervals over one time unit and a(t) = [cosh(1.5t)+0.85 sinh(1.5t)]^(2/3). The [regional solver](regional.py) takes one wave sample per material region with scale determined by the same integers. Its resolution series does not simulate the internal sites of those blocks.

## Reproduction

Use Python 3.13 and the pinned packages in Adaptive diamond/requirements.txt. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1. Keep the archive tree together. Run from Local expansion/Fixed capacity. Scores and the chart read the archived measurements. Other launches create timestamped directories. The included wave.npz is a comparison field only.

```
python -B scores.py
python -B chart.py
python -B tiles.py
python -B counts.py
python -B transport.py
python -B moving.py
python -B regional.py
python -B isolate.py
python -B resolution.py
python -B jumps.py
```
