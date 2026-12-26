# Reproducing the partial-layer test

The local environment used Python 3.13.2, NumPy 2.4.6, SciPy 1.17.1 and Matplotlib. Use one OpenBLAS and OMP thread per process. No network or Git clone is needed. Copy the Python files into a fresh directory for a clean rerun. Scripts protect many existing outputs by opening them exclusively. Use a fresh folder each time.

The geometry is based on local snapshots of Claude's Whole slide/slide.py, One cell at a time/endb.py and cost2.py and Crossing layers/multi.py. Here endb and multi import the local slide module. Only multi adds the optional missing_corner argument, used for testing the side events before their corner. Supplied crossing and pile costs of 1.98 and 6.15 come from Crossing layers/outputs.txt. They have no uniqueness certificate.

Run the following from the new working directory in PowerShell.

    $env:OPENBLAS_NUM_THREADS='1'
    $env:OMP_NUM_THREADS='1'
    python -B enumerate_webs.py main
    python -B enumerate_webs.py wide
    python -B cuts.py
    python -B volume.py regular
    python -B volume.py wide
    python -B strip.py
    python -B corner.py
    python -B evolve.py 4
    python -B evolve.py
    python -B checks.py
    $check = (Get-ChildItem -Directory checks_*).Name
    $quantum = (Get-ChildItem -Directory quantum_8_*).Name
    python -B bridge.py $check
    python -B figures.py $quantum $check

For the quick version, also copy main.csv, wide.csv, volume_regular.csv, volume_wide.csv and strip.csv from the package. Start at evolve.py 4. The four-place run is the first face of the cube. The eight-place run uses every subset. The short four-place diagnostic originally ran before the wide table finished. Its geometry does not use the wide table.

The archived figures and report link to the original timestamped folders. Each rerun generates new folder names. The main edge CSV stores only the addition direction. Read its transpose for removals. Mask bit order is Python itertools.product(range(2),repeat=3). The files slices_*.csv list mean excess volume on 15 half-tick cuts followed by their standard deviations. The evolution parameter is the first column. The authoritative arrow table is cut_profiles.csv. An interrupted preliminary cuts.csv remains in the original workspace and is excluded from the archive.
