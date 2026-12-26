# Native 3D · qualification build

[Readiness report](RESULT.md) · [Initial criteria](PLAN.md) · [Equations and assumptions](METHOD.md)

The build evolves a three-dimensional tetrahedral geometry in proper time. The tests compare the discrete angular forces with an independent implementation of the smooth metric limit. Each vertex has six independent metric components and six rates. Nothing forces them to agree between locations. The incidence graph remains fixed. No CDT code, couplings, saved configurations, volume profile or sampling weights enter the build.

**The release exposes qualification only.** The production experiment is on hold. Running either command creates a fresh checks folder and cannot launch the cosmology. The short data sets include analytic constant-rate fixtures and zero-vacuum disturbances.

## Run locally

Use PowerShell in this folder with Python, NumPy and SciPy installed.

~~~powershell
python -B suite.py --quick
python -B suite.py
~~~

The quick command checks connectivity, variations, spectra, reversibility and negative controls. The full suite adds nonlinear short propagation and refinement. No old results are loaded. Timings in the report exclude Python startup. CPU thread limits apply within the suite process.

Each run writes checks/<timestamp>/report.json with the source hashes, installed versions, numerical residuals and disposition. The legacy candidates retain HOLD labels. Process status 0 means the suite had no additional failures beyond the listed comparators. Consult the production field separately. An untested gate stays open. The newest results can be read with

~~~powershell
$r = Get-ChildItem -Path checks -Filter report.json -Recurse | Sort-Object LastWriteTime -Descending | Select-Object -First 1
$data = Get-Content -Raw -LiteralPath $r.FullName | ConvertFrom-Json
$data | Select-Object scope, seconds, held, unexpected, production, admission
$data.tests | Select-Object group, test, ok
~~~

## Source map

| File | Role |
| --- | --- |
| native.py | Four-port mesh, seven shared edge readings, angle sum, proper-time acceleration and reversible-equation stepper |
| waves.py | Independent first variation of all dihedral angles and lattice wave analysis |
| aligned.py | Diagonal placement and constraint checks in wave space |
| collocated.py | Full component placement, including the transpose in the angular force |
| metric.py | Independent smooth-limit control, nonlinear constraint-compatible fixtures and spacetime curvature readout |
| fixtures.py | Finite-angle comparisons with the metric control |
| suite.py | Only supported build entry point, evidence writer and thresholds |
| mass_check.py, diagonal.py | Exploratory linear alternatives, outside the production path |

The reference code needs no folders outside this one. The earlier notes are linked for provenance. Keep the method, test criteria and results together when sharing.
