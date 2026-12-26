# Reproduction

Use Python 3.13 with NumPy, SciPy and Matplotlib. The scripts and the cache folder are sufficient. Work in a fresh directory containing just these scripts and that folder, since several scripts protect existing outputs by exclusive creation. No external clone is required. The cache contains the two small primary tables and local copies of the previous geometry code, originally adapted from Claude's One cell at a time. All coordinates used for the direct geometry checks fit the background generator's range. The archive omits regenerable sparse matrices and an empty draft CSV left by a console encoding error.

    $env:OPENBLAS_NUM_THREADS='1'
    $env:OMP_NUM_THREADS='1'
    python -B motif.py
    python -B validate.py
    python -B fronts.py 2 33
    python -B fronts.py 3 21
    python -B fronts.py 4 15
    python -B evolution.py data
    python -B verify.py
    python -B branches.py
    python -B evaluate.py
    python -B bulk.py

The slowest geometry check is the 35-event cone. The largest graph contains 317,627 configurations. The sparse generator is specified by the cutoff and dimension. Each trajectory records mean count, count standard deviation, excess live links and their standard deviation, total open front including the pile direction, maximum rank averaged over states, mean interior and stacked counts, cutoff probability, empty probability, probability of zero links, norm-squared error and last Krylov residual. Rates in the figure are centered differences of log mean excess with spacing 0.025. The two plot endpoints were selected after comparing cutoffs. A second implementation enumerating small states as explicit sets and applying a sparse matrix exponential matched the mean counts and live links within 2.5 × 10⁻¹⁴ for the 96-state and 241-state tests.

For the independent bulk comparison alone create an empty data directory in a fresh folder and run bulk.py. The local formulas are used as verification after constructing the matrices. To inspect the main results without recomputing anything, start with RESULT.md, NOTES.md and BULK.md.
