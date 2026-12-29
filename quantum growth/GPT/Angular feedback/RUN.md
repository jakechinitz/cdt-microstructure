# Assumptions, derivations and reproduction

[Results](RESULT.md). All code and tables are in this directory. Run the files in order from a fresh sibling of this directory containing copies of its Python scripts. The sibling Three dimensional growth and Integrated geometry source and data directories supply the existing lattice, pair and mesh benchmarks. Use Python with SciPy, NumPy, Numba and Matplotlib. Outputs are created exclusively. The largest search uses hundreds of MB of temporary memory.

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -B angles.py
python -B orbit.py
python -B binary.py
python -B shell.py
python -B bundle.py
python -B leak.py
python -B catalogue.py 7 8 9 10
python -B meshdata.py
python -B sizes.py
python -B checks.py
python -B chart.py
```

### Angular reduction

The source is the full theory's hinge phase argument, lines 7735–7759. Its area-times-angle coefficient is 1/(8πL_*²). Use the metric area limit and one static product interval with step length and proper duration in length units both L_*. This clock conversion is assumed. The action supplies a positive phase, so the term in the generator with exp(−iHτ) has the opposite sign. The separate fixed-size Euclidean screen uses exp(+S/(8π)). A continuation or action for changing meshes does not follow from this product calculation.

In a product spacetime the curved hinges are the rectangles swept out by spatial edges. Splitting them into triangles preserves the sum. The two spatial ends have vanishing extrinsic curvature. With regular spatial tetrahedra each edge contributes 2π minus its total dihedral angle. Each tetrahedron supplies six angles θ=acos(1/3). A closed triangulated 3-manifold with N points and T tetrahedra has 2T faces and N+T edges by Euler. Thus in the stated units

    S=2πN+cT,   c=2π−6θ = −1.10257… .

At equal N and T the spatial weight is identical even when shapes differ. In particular counting meshes can change the distribution of T. Weighting by angles can move that distribution. [angles.py](angles.py) directly triangulates each prism into four 4-simplices, evaluates triangle areas and the angles from the inverse Gram matrix, and includes π exterior angles at the ends. Twelve cases reproduce the formula and have vanishing curvature with the original flat coordinate lengths. [Direct checks](prism.csv). [The same formula applied to the earlier two fillings](prior_geometry.csv) uses their actual N,T. Those snapshot tables supply no transition metric.

### Regional tests

[orbit.py](orbit.py) and [binary.py](binary.py) implement the [binary gate](BINARY.md). Start with a torus of 27 cubes. Empty cubes use six tetrahedra. Occupied cubes cone their twelve boundary triangles to a point offset (.41,.53,.61) from the lower corner, avoiding a flat coordinate degeneracy. Adjacent occupied cubes have one two-to-three flip across their common face. Distinct faces consume different tetrahedra. The new edge joins the two interior points and is unique. The counts are N=27+n, T=162+6n+E, with n occupied sites and E occupied neighbouring pairs. The action sees E. Hopping is the single-addition nearby-rank rule projected to 0 and 1. The parity basis has positive hopping (2+d)/8 for d occupied neighbours. Both input vectors are invariant under the 1,296 lattice symmetries. These symmetry classes are computational compression of marked states. This is a different measure from counting unlabelled meshes in the sphere experiment.

For a representative with orbit size M_i, sum all amplitudes to orbit j and multiply by √(M_i/M_j). The count-matched control replaces E by 3n(n−1)/26. The orbit dimensions and binomial sums are checked separately. Independently evolving all marked states through three extras gives a joint probability histogram error of 1.18×10⁻¹⁴. The full forward/backward norm error was 3.06×10⁻¹⁵. [Histogram](hist.csv).

[Populated projection](POPULATED.md). Reserve an unflipped tetrahedron in each occupied cube and put all subsequent additions inside by stellar subdivision. Then T=162+3n+3b+E. There is no continuing shape response when all sites are occupied. [shell.py](shell.py) and [bundle.py](bundle.py) project before evolving. At each total n, take conditional amplitudes proportional to exp(−Σ_i(k_i−n/B)²/(4σ²)), σ=48^(1/3) times the width factor. Neighbouring widths are spaced by √2. Compute Gram matrices from the nth coefficient of the Bth power of the one-site overlap polynomial. For hopping replace one factor by a raised overlap and another by a neighbouring overlap weighted by the minimum of the two supported ranks. The remaining B−2 factors are unchanged. This computes the matrix element summed over all sites by symmetry. Integer recentring of all Gaussians cancels at fixed total. Numerical tails are cut at 12 widths and relative Gram eigenvalues below 1e−10 are dropped. Orthogonalized nearest-total blocks are propagated by a Chebyshev recurrence with norm and energy checks. [Pair controls](projected_pair.csv) · [Bundle design](BUNDLE.md).

The missing direction has an exact diagnostic at the product start. Divide the action of the unmodified H on the product by the initial amplitude, and subtract its mean. The result is a sum of centred one-site functions and doubly centred edge functions e(x,y) under the initial independent law. Each edge function has zero mean conditional on either endpoint. Different edges are therefore orthogonal, even with an endpoint in common. Projecting onto permutation-invariant functions replaces the graph by the complete graph with fractional edge weight z/(B−1). The lost squared norm is Bz/2 times Var(e) times [1−z/(B−1)]. The denominator is the total generator variance. [leak.py](leak.py) evaluates the one-site sums through 100 extras for the K=48 seed and verifies the identity on a directly enumerated small cycle. [Leakage](leak.csv). This statement concerns the original generator and the initial tangent. It is not a time-integrated probability.

### Independent spatial register

[catalogue.py](catalogue.py) performs exhaustive breadth-first closure from a stacked sphere per N. Canonical keys use incident edge-order histograms followed by orders to already chosen vertices, branching over all ties and selecting a fixed extremal tetrahedron bitset. Legal two-to-three moves require an absent opposite edge. The inverse requires an order-three edge and absent opposite face. These bistellar replacements preserve the starting manifold. [meshdata.py](meshdata.py) checks reverse adjacency and connectedness throughout, counts every face and computes all-pair dual distances. Independent legality, vertex-link and random relabelling checks use all classes up to 150, then 150 random representatives per larger catalogue. No guarantee is made about disconnected components. Raw directed moves can repeat endpoints. They are not multiplicities in the measure. [Data by tetrahedron count](bins.csv). Powers 0 and 1 are the primary uniform and angular cases. Powers −1 and 16 are exploratory sign and duration controls.

[sizes.py](sizes.py) combines the catalogues using all one-to-four subdivisions. It verifies every class containing a removable order-four vertex appears as a target, and the inverse uses the transposed graph. One undirected edge is retained per distinct pair of endpoints. The ansatz H=−adjacency−S/(8π) is a new quantum rule. There is no q or separately tuned diagonal. The matched control takes the uniform class mean at each N. Check conservation and reversal in [evolution.csv](evolution.csv) and [equilibrium.csv](equilibrium.csv).

An early canonical-key indexing error stopped at the allocation assertion before saving any catalogue. The corrected version indexes each complete tetrahedron. An initial JIT compilation issue and the use of signed instead of absolute row sums for the negative-adjacency spectral enclosure stopped the first two size attempts. The corrected code uses absolute row sums. The empty or partial joins.csv, joins_checked.csv, growth.csv and pressure.csv are excluded. Regional kinetics had positive entries and were unaffected. All previous papers and simulation directories were left untouched.
