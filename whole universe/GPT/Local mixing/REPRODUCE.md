# How to check the results

In the archive use the Local mixing folder. To verify the certificates without simulation, run these commands there. Python 3.13 standard library suffices. The first command checks the initial 18 snapshots. The third checks the extension.

~~~powershell
python -B verify_clocks.py
python -B proof.py u512_thin_16000_0_8000 u512_warm_16000_0_8000
python -B -c "import csv, verify_clocks as v; print([v.verify(r['stem']) for r in csv.DictReader(open('long_certified.csv'))])"
~~~

To reproduce from scratch, extract separately, copy only the Local mixing .py, .c and .h files to a fresh sibling directory and work in it. Keep the other source and input directories as supplied. Existing data are preserved by exclusive creation in many scripts. Use Zig 0.13, NumPy, SciPy, Matplotlib and Clarabel 0.11.1. The clock solver also checks the isolated temporary package location used on the research PC. Do not disable assertions.

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -B build.py zig probe run
.\probe.exe seed 60 ref
python -B census.py
python -B independent.py
python -B launch_mix.py 512 6000 0 3
python -B assess.py 512 6000 0
python -B launch_mix.py 512 16000 1 3
python -B assess.py 512 16000 1
python -B launch_mix.py 512 16000 0 3
python -B assess.py 512 16000 0
python -B strict.py clock512_6000_0.csv clock512_16000_1.csv clock512_16000_0.csv
python -B clock_attack.py u512_thin_16000_0_8000 u512_warm_16000_0_8000
python -B curved.py u512_thin_16000_0_8000 u512_warm_16000_0_8000
python -B verify_clocks.py
python -B compare.py
python -B launch_mix.py 512 32000 0 3
python -B extension.py
~~~

Floating solvers can return different candidates on different machines. The supplied integer certificates are the reproducible test of existence. The optional finite chord search uses chords.py with the two stems given to curved.py. Raw .moves rows are the type (0 insertion, 1 removal, 2 block), attempts, successes, successes changing the mismatch count, sum of absolute count changes, largest absolute count change. Snapshot rows contain five vertex numbers and ten signed arrows in pair order. Winding rows give offsets for vertices two through five relative to the first. Clock certificates store a denominator, the potential numerators sorted by global vertex ID and, for quadratic clocks, edge coefficients in sorted edge order.
