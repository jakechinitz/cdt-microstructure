# Reproducing the first-export tests

[Initial plan](PLAN.md) · [Repeated-record plan](CADENCE.md) · [Results](RESULT.md)

Use a fresh sibling directory inside Boundary growth 2026-12-25. Copy only these four .py files there. Outputs use exclusive creation. The neighbouring Record root folder provides filters.py and root.py, which import the pair recurrence in Three dimensional growth/seed.py. The runs use Python 3.13 with NumPy, SciPy and Matplotlib. From the fresh folder run

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -B vertex.py
python -B local.py
python -B cadence.py
python -B audit.py
```

* [vertex.py](vertex.py) enumerates ordered distinct labels and both signs. It checks stationarity, the H.14 multiplier, the attainable stationary P.9 blank overlap and the two-state energy identity. [Moments](vertex.json).
* [local.py](local.py) uses the same Chebyshev propagator and directional decomposition as Record root/records.py. Input n=96. At half time the two alternatives are k₁>48 and k₁≤48. Both are propagated as unnormalized vectors with no postselection. Reconstruction errors are checked below 1e−9 in norm. Conditional sign discrimination omits the zero sign sector. Energy, disturbance and means include all sectors. all_dE_per_V gives the analytic instantaneous change from orthogonal total count records. Only the single flag is propagated in this file. [Local data](local.csv).
* [cadence.py](cadence.py) uses an eight-extra seed and exact dense diagonalization in each stack-exchange parity sector. The pair probabilities are symmetric. After a full copy, a two-element exchange orbit has half its weight in each parity and an equal-height configuration lies entirely in the even sector. Thus the orbit transition matrix uses half of each squared block for two-element source orbits and the even block alone for singletons. The first interval retains the initial even pure state. A cap-12 unit test compares each folded transition against direct diagonalization. Checks include block invariance, column sums, norm and the unmeasured histogram for one interval. energy_change includes the last readout even though the last readout cannot change the histogram. [Cadence data](cadence.csv).
* [audit.py](audit.py) compares both cutoffs, computes the high-frequency coefficient directly from the raising weights and the initial probabilities, and renders the figure. [Audit](audit.json) · [Figure](cadence.png).

N counts extra units. V=2+n. Model time is τ=gt. The filter uses the same initial zero of energy and width as in [Record root](../Record%20root/RUN.md). The cap-88 maximum final mass in the last ten shells was 0.0000625 or less across the sweep. Cutoff comparisons are numerical diagnostics. They give no bound at larger sizes or longer times.
