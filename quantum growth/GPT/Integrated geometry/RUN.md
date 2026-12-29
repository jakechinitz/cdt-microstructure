# Integrated geometry build

[Results](RESULT.md) · [Assumption ledger and algorithms](METHOD.md) · [Gate definitions](PLAN.md)

From this directory in PowerShell, run the short checks with

```powershell
python -B run.py
```

The full diagnostic battery uses a new timestamped directory with no cleanup. It can consume a CPU core for several minutes.

```powershell
python -B run.py --screen
```

The script uses Python 3.13, NumPy, SciPy, Matplotlib and the sibling [seed.py](../Three%20dimensional%20growth/seed.py). Keep the research directory structure intact. The full suite creates a new output directory and keeps old results. See [run.py](run.py) for exact ordering. The archived run below was run in stages with the same component commands. The top-level launcher has had its short checks run. No unattended production job is scheduled.

## Included data

| Component | What was checked |
|---|---|
| [dynamics.py](dynamics.py) | [States](run1/states.csv), [exact pair comparisons](run1/pair.csv), and 12 .npy files with product-state local marginals. Numerical cap, gradient, energy, norm and return tests. |
| [mesh.py](mesh.py), [compare.py](compare.py) | [72 mesh checks](run1/checked/geometry.csv). First 36 compare prescribed counts, remaining 36 are approximate marginals. Same seeds and count vectors for competing geometries. |
| [review.py](review.py) | [Aggregates](run1/diagnostics.json) for primary test and approximation, including the pass marks for both filling rules. |
| [Fallback plan](PAIR_PLAN.md), [pairmesh.py](pairmesh.py) | [Exact pair statistics](run1/exact.csv) and [216 spatial samples](run1/pairmesh.csv). The pairing of snapshots is a sampling convention. |
| [moments.py](moments.py), [panel.py](panel.py) | [Full-volume moments](run1/moments.csv), [length results](run1/lengths.json) and [figure](run1/panel.png). Cube-root ordering is a descriptive check added after looking at the pair mesh. |
| [Compression design](RANK_PLAN.md), [rank.py](rank.py) | [175 snapshot projections](run1/rank.csv) with single-region spectra summarized by cumulative mass and errors. |
| [Repeated propagation design](RESTART_PLAN.md), [restart.py](restart.py) | [88 forward and backward measurements](run1/restart.csv). The exact baseline remains a separate column of amplitudes. |
| [evaluate.py](evaluate.py) | [Final gate verdict](run1/verdict.json). A successful command exit means the diagnostic completed. It does not certify de Sitter. |

In the count rows, time denotes the prescribed population multiple 1, 2 or 4 and r=0 is a placeholder. For dynamical rows time is τ. Relative errors in the CSV files are fractions. One basis update is an addition or removal of one count. A checkpoint is an integration interval of 0.25 in model units and has no effect on the exact reference solution.

## Recovery log

An initial Chebyshev recurrence accumulated the previous polynomial instead of the new one. The norm assertion stopped that attempt. Its top-level states.csv and pair.csv are incomplete and are excluded. The corrected exact path reproduces the earlier [two-region results](../Three%20dimensional%20growth/seed.csv).

The first spatial comparison used a halo sufficient to certify periodic circumsphere centres, but a translated containing tetrahedron was missing during a small-core point lookup. That attempt ended with a lookup error. Its partial run1/geometry.csv is excluded. The corrected comparison uses the stronger twice-radius test for locating points and was rerun from the beginning. Only run1/checked/geometry.csv enters the results. Temporary files, prior simulations and the publication set were left in place.
