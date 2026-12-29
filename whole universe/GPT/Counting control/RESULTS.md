# Angular weight and necks in the slice-free sampler
26 December 2026

**The counting control cleared the predeclared neck test in both repeats from both starts. The full angular weight failed in all four.** This isolates a large effect of switching on the vertex reward over 6,000 sweeps. The chains still disagree about the distribution within each arm. Smoothness, dimension, equilibrium and de Sitter emergence are open.

![All twelve trajectories](control.png)

## What changed

The same period-ten causal webs, time orientations, block proposals, local moves and symmetry factors run in both arms. No rotation. At equal edge lengths each hinge has one channel. The hinge sum is ln(2) times [N₂ − 5 arccos(1/4) N₄ / π]. On this closed S³ × S¹ ensemble N₂ = 2N₀ + 2N₄. The only shape-dependent term at fixed N₄ is ln(4) N₀. Here N₀ counts vertices and N₄ counts four-simplices. The two simulated log weights after the common volume control are

    full       ln(4) N₀ − 0.8 N₄ − ε (N₄ − 1024)²
    counting            − 0.8 N₄ − ε (N₄ − 1024)²

Setting the first coefficient to zero retains proposal and symmetry corrections. At a given N₄ and N₀, both arms give exactly the same relative weights to all legal arrangements. A direct neck price is absent. An 80-vertex difference at fixed N₄ shifts the relative weight by 4⁸⁰, about 1.46 × 10⁴⁸, before multiplicity. This explains why the local count in Fragmentation, which compared a one-vertex difference in a single interval, cannot decide the global result.

Each run used 6,000 sweeps of 1,024 proposals. The original window uses ε = 0.0005. Two independent repeats use ε = 0.02 for both arms to increase overlap. A common volume restraint cancels at exactly matched N₄ but can affect mixing. The thin start has 200 pieces and spread has 1,000. Seeds match between arms within each pair. Times along the chart are Monte Carlo sweeps. This is a sampling diagnostic, with no physical expansion rate implied.

## Main results

A neck consists of the five spacelike tetrahedral walls of an absent 4-simplex. Cut all those adjacencies simultaneously and measure the largest remaining dual component as a fraction of all pieces. Uncut webs remain connected. Late means cover the 150 checkpoints from sweep 3,020 through 6,000. The gate in PLAN.md requires at least 50% at endpoint and in late mean for both starts in both tighter repeats.

| Window and start | Counting endpoint | Full endpoint | Counting late | Full late | Late checkpoints ≥50%, counting / full |
|---|---:|---:|---:|---:|---:|
| Original, thin | 85.0% | 7.5% | 79.6% | 9.1% | 150 / 0 |
| Original, spread | 97.1% | 13.0% | 95.8% | 23.7% | 150 / 1 |
| Tight 1, thin | 75.5% | 10.5% | 70.5% | 9.4% | 150 / 0 |
| Tight 1, spread | 100% | 22.9% | 98.0% | 33.7% | 147 / 6 |
| Tight 2, thin | 73.2% | 9.5% | 69.3% | 14.5% | 150 / 0 |
| Tight 2, spread | 78.1% | 14.8% | 85.6% | 41.3% | 150 / 43 |

The original volume window only has overlap weights of 2 and 1 out of 150 per start. The tighter runs allow a much better comparison. Use late observations, grouping by start, replicate and exact piece count. Give each stratum the smaller of its two frequencies for both arms. In total the tighter windows give 425 such units. These are correlated observations.

| Tighter repeats matched at each exact N₄ | Counting | Full |
|---|---:|---:|
| Mean N₄ | 1024.66 | 1024.66 |
| Mean N₀ | 112.9 | 192.1 |
| Mean neck count | 7.6 | 55.4 |
| Largest remaining fraction | 81.3% | 25.0% |
| Largest after cuts ignoring edge signatures | 79.9% | 23.6% |
| Whole-web busiest vertex fraction | 14.5% | 14.7% |
| Estimated dual graph distance | 13.3 | 27.3 |

For the literal subset N₄ = 1024 alone, the late means pooling checkpoints without balancing starts were 80.2% over 103 counting checkpoints and 25.1% over 87 full checkpoints. The effect has the same direction within all four pairs. Counting kept much more together even when the cut ignored the time labels. The busiest vertex alone barely distinguishes the two arms. Shorter distances and a large intact component could still describe a compact, highly connected geometry.

## What is established

* The switch changes the simulations substantially at the same sizes and sweep budgets. Every tight counting trajectory had a late vertex count in 99–135, while the full trajectories ranged from 141 to 225. No measured overlap there supports a reliable extrapolation by simply reweighting one arm.
* Equilibrium remains unresolved. Rank-normalized folded split R-hat over the four late tighter chains in each arm is 1.93 counting and 2.12 full on the largest fraction. The volume values are 1.008 and 1.003. Bringing the volumes together has not brought the shapes into agreement. A goal below 1.01 is missed badly. The data alone cannot separate a change in equilibrium from a change in how fast different shapes are reached.
* The weight-off case is a diagnostic. Removing gravity cannot be counted as a successful test of the paper's theory. Neither result establishes that shared slices are necessary.

The next discriminating check is to start from the same already evolved mesh twice and keep or reverse the vertex reward. If the two copies head to different vertex counts and neck fractions from both starting populations, that would distinguish persistence of a starting geometry from a repeatable response to the weight. Keep the original paper coupling as the full arm throughout.

## Audit and reproduction

The two original weighted histories reproduced every saved CSV measurement in Fragmentation through sweeps 3,650 and 5,250. The sampler checks its full incidence totals every ten sweeps. Across 7,212 records the simulated log weights agree with the two formulas within 4.41 × 10⁻⁸ including log-file rounding. All 12 endpoints passed the independent signed face, cone, winding and shortest period checks. Claude's seg.py and a separate missing-simplex finder agreed on all endpoint counts and largest sizes. Each of the 3,600 packed samples records a signed mesh. Each final packed mesh also matches its text endpoint. Raw time series include rejections.

Run in a fresh sibling directory with the archived folder layout. Use Python with NumPy, SciPy, Clarabel and Matplotlib. Copy build.py, run.py, evaluate.py, analysis.py and figure.py there. The build expects Zig with the cc subcommand. For a reanalysis only, copy the raw r0_*, r1_* and r2_* files into that fresh directory and skip build and run.

    python -B build.py path/to/zig.exe
    python -B run.py 0 1 2
    python -B evaluate.py 0 1 2
    python -B analysis.py
    python -B figure.py

The full original outputs are preserved. The first check wrote claude0.txt and caught an integer versus text comparison in the Python reader. After converting N₄ to an integer the same meshes passed. compare0.txt through compare2.txt are the successful checks. summaries are in summary.csv, strata.csv, matched.csv, mixing.csv and checks0–2.csv. In the data files share denotes busiest-vertex share and largest denotes the cut statistic. In each .bin, the little-endian header (int32 sweep, int32 N₄) is followed by N₄ rows of 15 int16 values, five IDs and ten signs in pair order. Winding records are saved separately at the initial and final checkpoints.
