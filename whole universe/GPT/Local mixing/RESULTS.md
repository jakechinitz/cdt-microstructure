# Two reversible moves bring the starts closer

26 December 2026 · Local mixing · target 512

**The sampler improved. The busiest point still prevents a clean pass.** I kept the previous target weight and time circumference, added two reversible proposals and compared three starting geometries. The first changes how four or six pieces join, including configurations with time arrows. The second changes a group of arrows in one operation. Neither requires a new physical term or shared time layers.

![Distance by starting geometry](mixing.png)

## Which checks passed?

R-hat measures disagreement between and within chains. The preliminary cutoff was 1.10 or lower for every column. Values below are the larger of rank-normalized split and folded results on each chain's second half. The last column measures the fraction of pieces in which unit arrow increments disagree around a triangle.

| Moves and sweeps per start | Volume | Vertices | Vertex density | Distance | Busiest share | Unit timing |
|---|---:|---:|---:|---:|---:|---:|
| Previous, 6,000 | 1.024 | 1.527 | 1.745 | 1.813 | 1.284 | 2.025 |
| New A, 6,000 | 1.024 | 1.079 | 1.204 | 1.174 | 1.166 | 1.066 |
| New A, 16,000 | 1.076 | 1.126 | 1.090 | 1.163 | 1.146 | 1.079 |
| New B, 16,000 | 1.057 | 1.060 | 1.049 | 1.046 | 1.097 | 1.050 |
| A and B, 16,000 | 1.087 | 1.121 | 1.069 | 1.115 | 1.105 | 1.101 |
| New A, 32,000 | 1.042 | 1.063 | 1.095 | 1.091 | **1.180** | 1.041 |

A uses the original seeds. B is a second set. Only B passed all six. The longer A runs reproduce their shorter prefixes byte for byte and add no independent starts. The 32,000 extension was decided after seeing both 16,000 results. Equal attempt counts do not measure speed per second. The evidence shows improved agreement at this target and leaves equilibrium open.

## What remains out of agreement?

| Start, last 16,000 sweeps of A | Mean pieces | Distance across spacetime | Busiest share | Unit mismatch |
|---|---:|---:|---:|---:|
| Thin | 649.7 | 21.26 | 14.7% | 91.4% |
| Warm | 646.5 | 21.81 | 15.1% | 93.2% |
| Spread | 660.5 | 22.11 | 17.5% | 92.5% |

The target is soft. Distances count hops between adjacent four-simplices. The busiest share is the fraction of those simplices meeting a single vertex. In eight consecutive 2,000-sweep windows the spread run averaged 22.0%, 21.8%, 16.9%, 16.4%, 14.7%, 14.5%, 16.2% and 17.8%. The warm start reached 21.6% in the seventh window. The recorded leading ID changed at least 163 times in each run, including possible ties. The chains visit episodes of high concentration. It remains unclear how often those episodes should occur at equilibrium.

## A clock result with exact checks

Every one of the 21 tested snapshots admitted a continuous one-turn time coordinate with future timelike gradient in each piece. This was checked with integer arithmetic. Nineteen use a function linear within each piece. For two snapshots that simpler choice is mathematically impossible. The thin and warm snapshots at sweep 8,000 of A each have an exact contradiction for every such linear clock. Allowing a continuous quadratic clock inside each piece solves both cases, using the same arrows, lengths and incidence. No extra variables entered the history weight. The periodic clock lifts to real time on the unwrapped cover.

This matters because rejecting webs based on a failed linear clock search would discard examples where a time coordinate exists. It also explains why the 90% unit mismatch is compatible with causality on the tested webs. A clock can vary very unevenly. The result neither establishes a unique preferred clock nor shows that spatial sections are smooth.

## Decision

Keep the two new proposals for further tests. Withhold a de Sitter profile and dimension fit. The next focused diagnostic is to compare the duration and frequency of concentrated episodes at matched volume using an update that redistributes incident pieces across vertices. Test this against the present sampler at fixed weight and compare independent seeds. A larger size by itself would mix the size effect with this unresolved sampling effect.

The analytical and numerical checks appear in METHODS.md. REPRODUCE.md explains how to verify the certificates independently. PLAN.md and EXTENSION.md record the decisions made before each stage. No earlier simulations or manuscripts were modified.
