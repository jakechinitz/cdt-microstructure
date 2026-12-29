# Sampling and validation

## Ensemble

The four ladders use the archived signed meshes and winding data listed in Free shortest loop/loop.py. Each has five walkers, initially copies of one start. Each walker has its own mutable web. A slot determines the sampling law at that moment. A walker keeps its identity after an exchange and moves between slots. Independent random streams are per ladder. The target is the same paired-face, equal-edge extension as Grouped contacts. Its unrestrained log weight, with the earlier symmetry convention, is

    ln π = n ln 4 − 0.8 M − 0.02 (M − 1024)² + constant.

n counts vertices, M counts four-simplices. The last two terms control total volume. Pairs of spatial owners, local cone tests, product topology, free shortest winding and net wall period ten remain in force. A sweep counts 1,024 original proposals. Each pair of sweeps also has a grouped contact proposal. Computational sweeps have no interpretation as cosmic time.

## Observable and exchange

On the dual graph, sum oriented spatial tetrahedron crossings from one reference simplex modulo ten. Check that the integer cycle residuals have gcd ten. Let p be the fractions of four-simplices having each of the resulting ten residues. Use

    A = |Σⱼ pⱼ exp(2πij/10)|.

A is independent of the origin and reversal. It measures one component of volume variation. No physical equal-duration clock calibration or target spacetime profile is implied.

Slot j samples π(x) exp(−Bⱼ(x)). B₂ vanishes. The remaining Bⱼ are the quadratics in PLAN.md. The unrestrained slot is always index 2. No biased samples enter its direct results. The restraint parameters are algorithm choices. Finite runs still depend on initialization.

The original kernel is assumed reversible under the existing proposal ratios. Write S for a sweep and G for a grouped proposal. For a ten-sweep update use (S G S)⁵. A palindrome of reversible operators is self-adjoint in the base measure even if S and G fail to commute. This reorders grouped proposals relative to the baseline and permits a single outer correction. A proposed change x to y in slot j is accepted with probability

    min(1, exp(Bⱼ(x) − Bⱼ(y))).

A rejection restores the old snapshot. The original weight is included in the inner transition. The free slot therefore always accepts the proposed block, including any self-loops. After each round alternate disjoint pairs (0,1), (2,3) with (1,2), (3,4). For adjacent slots i and j holding x and y, the exchange log ratio is

    Bᵢ(x) + Bⱼ(y) − Bᵢ(y) − Bⱼ(x).

The physical terms cancel exactly. Each operation preserves the product of the five slot laws. A whole exchange schedule need only preserve stationarity. Neither these identities nor a high swap rate establish convergence.

## Checks and measurements

The finite test uses three abstract geometries with probabilities 0.1, 0.3, 0.6 and five slots, hence 243 joint states. The test and a wrong-sign control are in audit.py. The replay uses the old grouped schedule solely for regression. The pilot uses the intended schedule. Every trial logs the initial and proposed amplitude, walker, uniform draw, ratio and decision. Every accepted or rejected exchange is logged. The independent reader reconstructs the assignments, all recorded decisions and the Fourier observable from the ten counts. It reconstructs the free-slot counts from saved meshes every 20 sweeps. Additional checks cover independent winding lengths on selected frames, and endpoints for cone, incidence, orientation, winding and neck partition.

The inherited CSV field accepted is a placeholder zero. The legacy .csv counters after noninteger and the .geom stage counts include proposals in other slots and abandoned trials. Use .local, .swaps and .frames for replica statistics. Direct geometry uses the post-exchange free slot. Sweeps 1,510 through 3,000 at ten-sweep intervals supply 150 readings per ladder. The spatial neck cut uses 75 late frames, with 74 for the even split diagnostic. Constant series do not count as independent samples. Per-second efficiency uses measured ladder times including all five slots. The earlier comparison at common 100-sweep spacing is intentionally shown with its short, noisy tails.

Slot trips count complete end-to-end-and-back travels of each walker, starting at the first visited end. Shape trips are defined similarly using the two amplitude bands in PLAN.md. The change at the free slot is decomposed into its signed change before exchange and the extra change at exchange. The reported absolute fraction is the sum of absolute swap increments divided by the sum of absolute increments of both kinds. It is not a variance decomposition.

For the cross-check use only the four restrained slots of each ladder. Equal counts from each slot give self-consistent normalization estimates zⱼ proportional to Σₓ exp(−Bⱼ(x)) w(x), with w(x) proportional to 1/Σₖ [exp(−Bₖ(x))/zₖ]. Normalize w and average A with it. The weight-only effective count does not correct for autocorrelation. Agreement with the direct estimate tests consistency within a ladder and can occur even when walkers have explored little.

## Reproduction

Use a fresh sibling working directory with the scripts and exchange.h, preserving the archive's relative dependency layout. Use Zig on Windows and Python with NumPy, SciPy, Matplotlib and Clarabel. Outputs are exclusive.

    python -B driver.py path/to/zig.exe test
    python -B audit.py test
    python -B driver.py main
    python -B audit.py
    python -B compare.py
    python -B movement.py
    python -B plot.py

All prior papers and experiments are unchanged.
