# Reproduction

Unpack the archive in a short directory and keep its structure. Use Python 3.13 with NumPy, SciPy, SymPy and Matplotlib. Run from Sewing/Choices/Fixed volume/Landing. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1. JAX is unnecessary. The inherited modules read the existing width and placement library from the parent folder.

The following commands use the saved edge results for the history calculations. All outputs have timestamped names.

    python -B rerun.py
    python -B -c "from rerun import *; compare(folder/datetime.now().strftime('history_%Y%m%d_%H%M%S'),['near'],[136,204,272,340,408])"
    python -B timing.py
    python -B transfer.py
    python -B control.py
    python -B picture.py

To rebuild the underlying blocks before running these commands, use the following.

    python -B evaluate.py 0 1 -3 -6
    python -B evaluate.py 2 3 4 5 6 7 8 9
    python -B determinant.py 0 1 -3 -6
    python -B determinant.py 2 3 4 5 6 7 8 9
    python -B width.py 7 8
    python -B large.py 4 10 12

The pilot run ending 101448 includes the previous tick-only score and two unconstrained pilots. The main loader only selects runs containing the bounded completion. The subsequent main runs end 101521 and 101537. All near files hold results of the convex closest-shape calculation. The compact builder duplicates the primitive history construction with packed vertex storage. The largest width uses appreciable memory. Run the large calculation alone on a memory-limited machine. Floating-point optimizer results can vary slightly across versions.

The measured raw sum includes entire interior hinge stars away from regular ends. Interior times run from 4 up to but excluding L. The width test uses longer or shorter ordinary collars for memory. Measured total four-volumes stored for these width-only examples include those collars. Only the ten 34-layer blocks enter the main history experiment. The two time directions of a completed block have the same score.
