# How the reach comparisons work

The [prewritten plan](OBSERVER_PLAN.md) has SHA-256 bb91410593e4955ea07fdcefafbdf0f32ace1097ce7d3bca79e24231e8054714. The older H histories have an 80-step periodic clock. The target of 260,000 refers to N41. The denominator for reach is the total number of four-simplices, roughly 590,000 per history.

## Starting places

Each four-simplex spans consecutive time layers. Its slab is indexed by the lower time, including 79 for 79 to 0. Choose 384 different pieces uniformly from those in slabs containing at least 80% of the maximum slab population. Uniform sampling over pieces gives more populous slabs greater weight for the spread calculation. Use the same starting pieces for all probes. Recheck using the first 96 per frame.

The primary snapshots are at 400k, 460k, 520k and 580k sweeps relative to the start of H1, H2, H3 and H4. Repeat on 410k, 470k, 530k and 590k. Each set contains four frames per web. The H runs retain memory. These are descriptive replications with related data.

## What can be reached

Each probe counts distinct four-simplices, including the starting piece, once apiece. The following keys appear in the data files.

| Key | Allowed transitions | Meaning |
|---|---|---|
| dual | Cross any shared tetrahedron | Claude's original graph distance |
| strict | Cross a shared tetrahedron only if the centre time increases | Directed graph of piece centres |
| level | As above, allowing equal centre times | Sensitivity to travel at equal time |
| arrows | Follow directed edges between vertices in consecutive layers | Count pieces reached at any lower vertex |
| alllower | Use those same directed vertex paths | Count a piece only once all its lower vertices are reached |

A piece spanning slab t with k upper vertices has average vertex time t + k/5. Adjacent pieces share four vertices. Within a slab, exchanging one vertex changes k by at most one. Crossing to the next slab means going from one lower and four upper vertices to four lower and one upper. Thus the rank 4t + k − 1 changes by at most one in circular order. Strict paths increase this rank at every step. The direction test is an ordering by centre time. It does not guarantee timelike separation. Equal-time steps admit sideways movement within an equal-rank set.

The vertex version starts at the upper vertices of the chosen piece. At each step inspect each piece of the next slab. Each reached lower vertex is connected by a time edge to every upper vertex of its piece. Mark all of those upper vertices for the following step. No extra lower vertex is reached laterally. Reaching a vertex can make many incident pieces count at once. The conservative version changes only the count of touched pieces. These rules define geometric reach. They supply neither a finite channel budget for a message nor an amplitude or propagation law for light. Distances in different probes use different step units.

Both directed centre tests stop by 159 hops. The vertex tests stop by 39 slabs. The cutoffs prevent a circuit of the periodic time direction. When the median misses the target the score remains unavailable. All starts, including trapped ones, still contribute.

## Measuring differences

At each integer radius s take the logarithm of the number of pieces reached from each origin. Find the radius at which the median of these log counts crosses the logarithm of 1% or 10% of the total. Linearly interpolate the logs at that common radius. The population standard deviation across origins measures how much the view changes with place. Each of the four frame scores receives equal weight. Within each window compare the mean spread with the mean of H1 and H2. The prewritten ceiling for H3 and H4 is 1.25 times this calm value at both scales. A pass permits variation common to all four webs.

For the high/low comparison, each adjacent eligible pair contributes the difference of mean log counts between its slabs, oriented toward the greater maximum vertex order in the lower time layer. A second comparison fixes one parity per frame using the alternating log order contrasts. For the near/far comparison, use shortest paths within the starting slab to any piece containing the busiest lower-time vertex. Take the nearest and farthest quarters within each slab, splitting ties fractionally. Repeat within each slab and simplex type to check differences in composition. Slabs or strata with fewer than eight starts are skipped for those comparisons. Average differences first within a frame then between frames, and exponentiate to get geometric count ratios. The signed threshold requires a factor over 1.25 or under 0.80 in the same direction at both scales in both sets. Absolute contrasts are available alongside the signed ones.

Two additional checks were introduced after seeing early results. The residual spread subtracts each observed slab mean, then each slab and type mean, from log reach. It is a descriptive within-sample measure. The step curves show the time-link comparisons at individual whole steps. When a large fraction of the future is already reached, saturation can compress differences. Neither check changes the registered decision.

## Reproducibility

[Acquisition](observer.py) uses a [streaming reader](obsread.py) and [path code](observer.c) through observer.dll. The graph reader, checksums and memory guard are shared with the earlier archived H diffusion check. [Scoring](observer_scores.py) can summarize existing obs_H files without writing. The CSV export with --save requires a fresh output location. The [supplementary checks](obs_extra.py), [small replication](obs_small.py) and [figure](obs_plot.py) use the same saved definitions. No producer state or future data enters the decision.
