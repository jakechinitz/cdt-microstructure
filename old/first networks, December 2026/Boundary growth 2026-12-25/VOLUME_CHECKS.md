# Reproducing the reversible volume checks

[Overview](../../../growth/REVERSIBLE_VOLUME.md) · [Equations](../../../growth/VOLUME_DERIVATION.md) · [Plan](PAIR_OPERATOR_PLAN.md)

## Independent calculations

1. [pair_step.py](pair_step.py) diagonalizes finite real symmetric tridiagonal matrices. It applies complex phases in the eigenbasis and applies the inverse to the result. There is no rate of births or reference background in this script. [Evolution data](pair_evolution.csv) and [phase comparison](pair_coherent.csv).
2. [pair_group.py](pair_group.py) explicitly builds the matrix on all compositions of small totals and tests how much exits the retained homogeneous direction. It also solves a changing-density Schrödinger equation next to the three moment equations. [Grouping](pair_group.csv) and [variable density](pair_changing.csv).
3. [pair_general.py](pair_general.py) tests a wider family of conditional weights. [Results](pair_general.csv).
4. [pair_cosmos.py](pair_cosmos.py) and [pair_root.py](pair_root.py) apply the exact moment equations of the infinite ladder. They use the archived six O.12 histories. The large cosmological runs use equations for expectation values rather than a truncated wavefunction. [Phase-prepared histories](pair_cosmos.csv), [lowest-state histories](pair_root.csv), [example trace](pair_root_trace.csv), [variance tests](pair_width.csv).
5. [pair_figure.py](pair_figure.py) draws the summary from the recorded calculations.

## Matrix and grouping checks

The first 168 constant-density results use a 600-state cutoff, unit kinetic scale, seven values of the vacuum coefficient, two signs of the off-diagonal elements, three number starts and four times. The largest relative mean error was below $3\times10^{-15}$. The largest norm error after reversing the run was below $6\times10^{-15}$. The changing-density test used $vL=0.15+0.65[1-\cos(1.3t)]$ and 140 states out to 1.7. The largest absolute disagreement in any of the three moments was below $9\times10^{-11}$. This tests a changing generator, separately from the archived release calculation.

For $g=1,vL=1,t=3$, starting at the lowest level, finite cutoffs produced the following results.

| Retained levels | Mean in packet units | Total variation from exact distribution |
|---:|---:|---:|
| 200 | 56.4882 | 0.0708 |
| 500 | 60.0011 | 0.000682 |
| 1,200 | 60.0272 | $8.5\times10^{-9}$ |
| 2,000 | 60.0272 | $2.3\times10^{-14}$ |

A perturbation of the bottom diagonal by ±0.5 gave about 5.6% and 8.1% mean discrepancies at 1.65. Boundary physics matters. The phase comparison used Gaussian number amplitudes with opposite linear phase gradients chosen for zero mean energy, not exact energy eigenstates. In the example centred at 350 the energy spread was 1.17% of the stated kinetic scale. Relative volume noise on the expanding packet increased from 5.34% to 6.69% over 1.5 units of time.

For equal conditional weights the grouping constraints left one free link normalization out of 5, 20 and 80 tested links. With five blocks, total 12 and constant link amplitudes, 21.0% of the raised norm lay outside the homogeneous direction. With the linear link it was below $2\times10^{-15}$ of the norm. These are fractions of the vector norm, not squared probabilities. The alternate square-root law passed under different weights. For six positive r values and 72 block/count combinations the generalized result agreed to the preset $10^{-10}$ tolerance. A generic Gaussian local allocation weight left no nonzero solution for the 20 tested nearest-neighbour links. This test concerns closure under a specified projection, not a survey of native legal geometries.

## Cosmology, what was and was not supplied

Use $8\pi G_0/3=1$, $D=2.25$, the archive's ratio 5.3333 and $\eta_*=0.0298668443935$. The input is [frozen_zre7.66.npy](<../Retention gate from feedback simulations 2026-10-31/frozen_likelihood/frozen_zre7.66.npy>). The scripts import only this path and constants from release_front.py. No front stepping code is called. Each history gives F as a function of scale, fixed beyond a=1. In this test $u=U/B=a^3$ where B is the initial pressureless stock in normalized units. Energy per B is $e=-1+c_0(1-e^{-\eta_*F})$ with $c_0=5.3333/6.3333$ and $dL=de/u$. Across the monotone branch the code integrates

$$d(\dot u^2)=2[(4DL-v^2L^2)u+(v^2L-2D)e]\,du,\qquad dt=du/\dot u.$$

The acceleration comes from the signed generator, without supplying the flat Einstein expansion curve or the fitted birth source. The changing energy as a function of scale is external physical input. The integration is an ensemble prescription and assumes the expanding branch once the volume starts moving. The independent check evaluates $H_{\rm ref}=\sqrt{L-e/u}$ and integrates its clock separately. The sources deploy the current exponential allocation instead of the archive's older linear benchmark. These are not likelihood calculations.

For the lowest-state test before a=1/31 the code uses the exact no-release solution from rest. It continues from there to a=3. The reference has a conventional pressureless origin at zero volume. Comparisons in the table are at equal elapsed time since the respective origins, restricted to the overlap of their intervals from a=1/31 to 3. H errors are at equal scale. The initial cutoff region dominates the reported maximum. The sweep changes the relation between the reference block, its initial mass and its minimum volume, so it is a family of regulators rather than six independent cosmological predictions.

| Packet size v | Initial a | Largest scale discrepancy | Largest H discrepancy |
|---:|---:|---:|---:|
| 0.003 | 0.012599 | 1.948% | 3.025% |
| 0.001 | 0.006057 | 0.2202% | 0.3316% |
| 0.0003 | 0.002714 | 0.01986% | 0.02980% |
| 0.0001 | 0.001305 | 0.00221% | 0.00331% |

No early radiation, local shape changes, independent matter perturbations or microscopic propagation were included. The illustrative early trajectory cannot be used for a CMB prediction. The direct moment check with initial nonzero expansion in pair_cosmos.py differs in its initial state and clock origin, and its smaller errors should not be attributed to the lowest-state calculation.

## Replay

Use a new output directory for the scripts. In the portable kit run these commands inside the folder named model. The sibling retention-data directory supplies the original relative input path. NumPy, SciPy, Matplotlib and Numba are used. The scripts use exclusive output creation where applicable. The results folder holds copies of the completed run.

    python -B pair_step.py
    python -B pair_group.py
    python -B pair_general.py
    python -B pair_cosmos.py
    python -B pair_root.py
    python -B pair_figure.py

The local note links in this workspace point to the research files. The kit includes the model, results and these three notes. Links to surrounding research or the original papers refer to the full workspace.
