# Can new cells carry the missing information?

26 December 2026 · [Plan](PLAN.md)

**Yes for recovering deterministic digital histories, with extra memory. The current visible interpolation fails the linear quantum-amplitude test.** These conclusions apply to different representations of the signal. The tests used the supplied expansion, prescribed split rules, real scalar field and momentum from the previous study. No change was made to a paper or to the previous runs.

## Record the start once

The most economical version keeps the two 64-bit starting words at each original site in temporary storage. When all four splits have occurred, a distributed route moves them into separate history slots on sites added since the initial slice. The records do not displace the final wave. This requires extra registers. The physical capacity of a cell to supply those registers is an assumption.

For the width-45 narrower pulse at seed 1207 there were 182,250 starting sites and 364,500 saved words, or 2,916,000 bytes. Both runs recovered every word. The pulse energy target was within 5% of a fixed network at the matching time step.

| Test | Independent thresholds | Spreading seeds |
|---|---:|---:|
| Pulse energy difference | +1.06% | +1.92% |
| Rounds to place the records | 3 | 32 |
| Maximum hops | 1 | 5 |
| New sites holding records | 364,500 | 341,213 |
| Peak extra 64-bit slots in one new site | 1 | 16 |
| Starting words read back incorrectly | 0 | 0 |
| Regenerated final array and cleared it by XOR | Only at width 15 | Widths 15 and 45 |

Width 15 demonstrated recovery under both rules, though its narrower pulse was severely under-resolved. Endpoint energy was about 37–38% below its fixed control. Do not count that size as a wave pass. [Actual trajectories](replay_20261226_131556_548001/) · [Random payload paths](verifylanes_20261226_131820_428532/)

### How the schedule fits

The last geometry relaxation uses 28 alternating half-sweeps. In each half-sweep one direction sends three 20-bit coordinates, an activation bit, a route discovery bit and a reservation bit. The other direction has a full 64-bit lane. The candidates for final storage are any of the added sites, including those activated at earlier splits. The original sites relay words along the first reachable routes, balancing local traffic. Up to eight pending words per relay were observed. Checkpoint placement is determined by the graph, independent of the input. The implementation computes the route and applies the resulting slot permutation in arrays. The separate trace audit checks port conflicts, arrival order, legal hops and inverse paths. It assumes reproducible port ordering and simultaneous rounds.

We reserved 32 half-sweeps, giving four extra communication rounds. The initial propagation interval went from 92 to 88 steps, above its earlier conservative limit of 83. The total remains 693 field rounds + 4 × 88 split rounds + 4 extra = **1,049 out of 1,050 forward rounds**. This is a measured layout-specific schedule. A different layout could need more time or storage. Reconstruction, inverse replay, offline geometric calibration, classical clock generation and the physical provision of memory are outside that count.

The inverse reads the initial record by reversing the slot placement. Replaying the deterministic evolution reproduces the intermediate states and permits the final output register to be cleared. The width-45 seed replay checked the final state byte for byte, on the same machine and code. This is an endpoint recovery scheme. It needs the initial record, release history or reproducible seed, time and geometry rules and deterministic arithmetic. Independent later inputs or choices must also be recorded. There is no claim that the dynamics can be locally undone from the last visible wave alone.

## Direct reversal one split at a time

A second method saves each incoming field and momentum pair at every release. It uses the new sites of that particular release. A multi-source search assigns a record to an accessible newborn, then a fixed tree redistributes load over the 52 new sites of that block. We validated a one-to-one slot permutation on random bit patterns. The cost includes conservative schedules for gathering and redistribution, with the routes supplied. These are sufficient schedule estimates, not minima.

| Width 45, layout 1206 | Thresholds | Seeds |
|---|---:|---:|
| Worst records per site, closest destination alone | 185 | 194 |
| Worst after spreading over its block | 8 | 25 |
| Saved data over four releases | 78,476,928 bytes | 79,682,496 bytes |
| Extra routing rounds in this construction | 3,978 | 5,522 |

For the [width-15 inversion](return_20261226_131159_025086/) the kicks and drifts were changed to reversible additions on a lattice of spacing 2⁻³⁵. The transfer was evaluated, rounded and accompanied by an exact input record. Starting at the endpoint, all five propagation intervals were inverted and each of the four transfers recomputed and cleared. All field and momentum entries returned exactly to their starting fixed-point values, with every record cleared in both runs. This version exceeds the exchange budget. [Width-45 routing](distributed_20261226_130952_855643/)

## Linear amplitudes impose a stronger test

Use the inner product weighted by the quadrature volumes. In coordinates multiplied by square roots of volume, suppose the desired visible signal is T x and a blank register leaves as B x. A reversible linear isometry requires

    T† T + B† B = I.

Thus the largest singular value of T can be at most one. This condition is independent of the number of blank channels. It tests the interpretation of one scalar as a wave amplitude in this metric. The classical canonical pair and a quantum field on the network can have other state spaces and inner products.

### The correction alone passes

Write one unrounded correction as a reversible Markov matrix F in the weighted inner product. At site i create five local amplitudes proportional to the square roots of the probabilities to stay or use each of four links. An orthogonal reflection maps the incoming visible basis vector to this unit vector. Exchange corresponding link amplitudes on reciprocal ports, then apply the reflection again. The visible component is exactly F in mass-scaled coordinates, by detailed balance. Preserve the four other outputs for inverse playback. Four applications cost 16 hidden scalar amplitudes per site for each input component in this construction. These channels are needed throughout the graph in the direct implementation. They are not the digital checkpoint slots.

On eight width-15 split graphs, complex random inputs recovered within 4.6 × 10⁻¹⁵ relative norm error, with blank registers restored. The calculation is in double precision and does not model packet rounding. [Forward and inverse tests](unitary_20261226_130514_020119/)

### The preceding slope interpolation fails

The visible transfer T includes slope extrapolation followed by the four corrections. It preserves a constant field, whose norm is unchanged because total volume is preserved. An isometry would therefore send any orthogonal input to a visible output orthogonal to that constant. The correction preserves weighted sums, while the slope interpolation shifts them. We constructed an orthogonal probe by applying the interpolation adjoint to the constant and subtracting its mean. The two-input Gram matrix then gives a rigorous numerical lower bound on the largest gain. At the last width-15 split the bound is **1.15875** for thresholds and **1.12616** for seeds. This already rules out preserving this exact visible map by adding blank output channels under the stated inner product.

The simplest alternative copies each owner's value to its descendants, sharing the owner's volume exactly. This is an isometry before smoothing. On the same width-45, 1207 pulse test with the previous 92-step first interval it gave +15.49% and +17.61% excess energy after four corrections. Doubling the number of corrections gave −6.12% and −3.90%. In the threshold case the smooth component itself was roughly 15% low. Reject copying as a general replacement. [Copy](copy_20261226_130614_405775/) · [Eight corrections](eight_20261226_131044_460328/)

A separate lossless encoding of finite labels, |x⟩ → |f(x)⟩ |record(x)⟩, can preserve orthogonality if the record distinguishes every input. That describes a basis-state embedding. It does not implement T on linear wave amplitudes or prove a local quantum circuit within the numerical budget. Discarding the records can change interference.

## What Claude's work contributed

Claude's notes in Free webs 2026-12-26, especially Pile up and Fixed total, distinguish independent normalization of choices from orthogonalizing the entire transfer. The latter preserved the mean size closely in Claude's one-variable test over the reported range. The full counting factor and a local implementation were left open. This motivated a direct [polar-factor test](polar_20261226_131653_399242/) here.

For the first width-seven split the ordinary polar isometry changed a unit constant by 0.255% and 0.564% in the two layouts. A simple constraint repairs this. If x and y are the normalized old and new constants, take the polar factor on their orthogonal complements, then add y x†. Both orthogonality and constant preservation held within 8 × 10⁻¹⁵. Between 191,829 and 374,000 formerly zero matrix elements became larger than 10⁻¹⁰. Their combined share of the squared matrix norm was under 8 × 10⁻⁸. Small distant entries may admit an accurate local approximation. The calculation itself is global and does not establish wave fidelity.

**Next test.** Approximate the constant-preserving polar transfer with local reversible operations. Check orthogonality, pulse energy and physical signalling cost on the same examples before increasing size.

## Reproduction

Extract with sibling folders intact. Use Python 3.13 with Adaptive diamond/requirements.txt and run serially from Irregular/Retained/Persistence/Records. Leave assertions enabled. Each script produces new timestamped results. The large trajectories use several million sites.

```
python -B amplitude.py
python -B polar.py
python -B copy_rule.py
python -B walk.py
python -B routing.py
python -B archive.py
python -B backward.py
python -B lanes.py
python -B check.py
python -B checkpoint.py 15 45
```
