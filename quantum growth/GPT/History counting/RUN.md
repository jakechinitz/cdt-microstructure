# Reproduce the history audit

Use Python 3.13, NumPy, SciPy, NetworkX and Matplotlib. The archive is self contained for the computations. The source references in RESULT.md are to 01 Current Papers/Full/Entropic Scalar EFT.tex. No external repo checkout is needed. The copied slide.py, endb.py, cost2.py, corner.py and multi.py come from the earlier Partial layers build based on Claude's geometry routines. The local multi.py adds a route override before the same position fit, clock and length calculations.

Work in a fresh directory with the Python scripts only. Several outputs require exclusive creation. For the quick geometry replay, copy all eight JSON certificates into that directory and skip fill.py. The original certificates are preserved. In PowerShell use

    $env:OPENBLAS_NUM_THREADS='1'
    $env:OMP_NUM_THREADS='1'
    python -B paths.py
    python -B histories.py short
    python -B histories.py wider
    python -B fill.py 12_1_0.9_1.85_0 12_2_1.25_1.99_0
    python -B fill.py 12_1_1.15_1.95_0 12_2_1.15_1.95_0
    python -B fill.py 12_1_1.15_1.95_1 12_2_1.15_1.95_1
    python -B fill.py 122_10_1.15_1.95_0 122_20_1.15_1.95_0
    python -B audit_pair.py
    python -B variation.py
    python -B rough.py
    python -B tests.py

Read a certificate name as populations, slot numbers (0 for no change), replacement radius, geometric candidate length cutoff, and objective seed. Slot 1 inserts nearest and slot 2 farthest. The JSON contains P before local repair and Q after repair. Different library versions or solver choices may return different valid complexes. Identical or repeated solutions from different objectives or radii are not extra physical multiplicities.

The integer solver searches a finite list of nearby 4-simplices, constrained by orientation, wall capacity, edge coverage and signature. It favours retaining old pieces at seed zero, with a different randomly weighted objective for seed one. A small candidate list failed for some original trials, including both 0.7 radius replacements with cutoff 1.85. Two searches at radius 1.1 and cutoff 2.2 timed out. None counts as a proof of impossibility. The audit script reconstructs both port webs directly, compares each saved solution against its original boundary and compares the physical edge lengths and clock readings between routes.

The helper paths.py also tests isolated chains without direction labels. The complete two-anchor test has the same path invariant. The simple wide-sheet control uses one fixed side marker. It is a test of distinguishability, not a reconstruction of a complete wide sheet. The numerical phase fraction in phases.csv is an amplitude ratio for an assumed real-time phase and the chosen candidate pairing. It is not a transition probability.

The reduced line tests are separate from the geometry certificates. Time in variation.csv and rough.csv is gt. The columns d and q_over_g give the fractional modulation and total price in units of g. edge_per_unit monitors the probability of occupying the highest eight populations of a single line or pair. The fixed case is evaluated analytically. The reported pair spreads are converted to twenty units using independent pairs.
