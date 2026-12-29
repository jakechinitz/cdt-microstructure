# Reproduction

Use a fresh directory and preserve the supplied results. The archive contains sources under source/ and outputs under evidence/. Run commands from source/Fixed time geometry with sibling source directories intact. To reproduce just the spatial analysis, copy the .txt and .wind snapshots and the 15 u*.csv traces from evidence/ into that fresh working directory and begin at the pilot command. Output creation is exclusive for most scripts.

Windows PowerShell, Zig 0.13 as C compiler, Python with NumPy, SciPy, Matplotlib and Clarabel 0.11.1. The clock script first looks in the isolated temporary package directory used for the run, then the normal Python environment. Keep Python assertions enabled. Expect numerical roundoff across machines. The scripts set deterministic simulation seeds and start up to three processes concurrently.

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
zig cc -O3 -march=native monitor.c -o monitor.exe
python -B launch_fixed.py 1200 0
python -B analysis_fixed.py
python -B launch_fixed.py 6000 0 512
python -B launch_fixed.py 4000 0 1024
python -B analysis_fixed.py extended
python -B clock_section.py pilot u512_spread_1200_0_0 u512_thin_1200_0_1200 u512_spread_1200_0_1200 u2048_thin_1200_0_1200
python -B validate.py
python -B -c "from validate import *;save('alternative.csv',[solve(p,'alt') for p in frames()])"
python -B sections.py
python -B trade_check.py
python -B figure.py
~~~

A trace name gives the target, start, sweep budget and replicate. A further integer indicates snapshot sweep. Each snapshot row has five vertex IDs followed by ten signed arrows in pair order. Corresponding .wind rows hold integer winding offsets of the last four vertices relative to the first. The two .npy files store lifted clock values per simplex. Kround and Kabs in sections.csv are dimensionless ratios. The first four clock solves are in pilot.csv and the remaining 32 in clock_checks.csv. The independent web audit is geometry_checks.csv. The movement census is a separate diagnostic and has no input to a chain.
