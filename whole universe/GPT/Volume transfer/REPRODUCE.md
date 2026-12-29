# Reproduction

From the archive use a fresh sibling working folder with the new Python scripts and transfer.h, spatial.h and bench.h. Retain the relative layout of the dependency folders. Use Python, NumPy, Matplotlib and the Zig C toolchain on Windows. New logs are created exclusively. Run from the new working folder.

    python -B build.py path/to/zig.exe
    python -B trials.py trace
    python -B check.py
    python -B launch_t.py cal
    python -B trials.py short
    python -B trials.py long
    python -B star.py path/to/zig.exe test calS
    python -B check_star.py
    python -B profile.py path/to/zig.exe build
    python -B profile.py short
    python -B parse_profile.py
    python -B results.py
    python -B split.py
    python -B availability.py
    python -B plot.py

The trace files are the augmented time-edge audits. The original qa files with fewer columns are historical and unnecessary for the final analysis. Use trials.py for the time-edge timing runs and profile.py for the vertex timing runs. The latter writes two records on one line. Its launcher prints zero parsed M rows with the single-record reader. The dedicated parse_profile.py and results.py decode the original output and verify 32 trial rows per arm, the last mesh and the angular logs.

The metric rows M contain the trial index, mode, attempt budget, elapsed time, initial and final harmonic amplitudes, squared histogram distance, total simplices and vertices, eight proposal counters and the ten four-volume counts. The P rows contain the trial index and ten spatial wall counts. The accepted column in outcomes.csv counts new transfer operations only. It is zero by convention in the reference arms.
