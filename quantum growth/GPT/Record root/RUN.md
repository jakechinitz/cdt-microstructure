# Reproduction and checks

Use a fresh sibling directory under Boundary growth 2026-12-25. Copy the seven Python files there, leaving the saved data in place. Output creation is exclusive. The sibling [Three dimensional growth](../Three%20dimensional%20growth) supplies seed.py and the saved pairs of .npz and _A.npz for box3_10 and skew18. This run used Windows with Python 3.13.2, NumPy 2.4.6, SciPy 1.17.1 and Matplotlib 3.10.1.

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -B root.py
python -B signs.py
python -B filters.py
python -B controls.py
python -B branches.py
python -B records.py
python -B chart.py
```

## Data

* [root.py](root.py) computes ordinary and generalized lowest eigenvectors in the alternating basis, checks residuals below 1e−8 and saves [roots.csv](roots.csv) and the two-stack envelopes. N counts extras. The cap cuts hopping only. The return diagonal retains the full opening cost. The energyPerV column uses r=0.99.
* [signs.py](signs.py) pads the N=32 vectors with zeroes, uses both phase choices and performs Chebyshev–Bessel propagation to four times. [signs.csv](signs.csv) includes the mass in the last ten shells at each output time. Energy and norm errors are checked against 1e−8 and 1e−9.
* [filters.py](filters.py) starts on n=n₀, amplitude proportional to exp(−(k₁−k₂)²/(8s²)), s=(n₀+2)^(1/3). Apply exp(−H²/(2s²)) and normalize once. The filter is an extra boundary preparation, not a unitary step. Its retained squared norm is fraction. Propagate with exp(−iHτ). A cosine transform gives Chebyshev coefficients of the combined function on an enlarged row-sum spectral enclosure. A direct dense test at cap 20 checks the complex amplitudes within 1e−10. Energy, norm and zero initial current are checked. [filter.csv](filter.csv) gives observables. [filter_bins.csv](filter_bins.csv) excludes masses ≤1e−11 per shell. The plot groups four bins at a time, ending at 499. All numerical summaries use individual shells.
* [controls.py](controls.py) varies both widths together, sharpens the input to equal stacks, or omits the filter. See [control.csv](control.csv) and [control_bins.csv](control_bins.csv). At cap 360 the narrow r=0.85 case and unfiltered control have appreciable terminal mass in the last ten shells. Use them qualitatively. Edge mass at sampled times alone cannot bound reflections.
* [branches.py](branches.py) uses the spectral sign of (S−S†)/(2i) with S raising both heights, truncated at the cap. At fixed height difference this is a phase-rotated chain diagonalized with a sine transform. The symbol −sin(2p) tracks the outward direction near the negative-cosine roots. This is a diagnostic and differs from the current operator. Both signs and the zero sector propagate without collapse. [branches.csv](branches.csv) gives the projected Gram matrix diagonals, absolute off-diagonal element for the two signs, and actual probability minus the incoherent sum including zero. The bins compare n with 96. Reconstruction of the original unmeasured vector is checked within 1e−9.
* [records.py](records.py) repeats that decomposition and checks reconstruction at all three times. [records.csv](records.csv) gives discrimination success conditional on the two nonzero signs, plus a separate test of copying one bit at half time in the full state. The change column is the final total variation distance and repeats across time rows. Edge is the larger of the two conditional last-ten masses. Copied edge uses the entire state.
* [chart.py](chart.py) reads the two N=498 histograms to make [directions.png](directions.png).

The [original plan](PLAN.md), [filter prediction](ENERGY_PLAN.md) and [record check](RECORD_PLAN.md) separate planned comparisons from descriptive observations. The initial sign and filter tests are independent preparations. There is no time-dependent parameter calibration.
