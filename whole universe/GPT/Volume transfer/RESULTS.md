# Moving four-volume between intervals

26 December 2026 | Fixed net wall period ten | Four native signed web starts

**Decision.** Both transfers work as reversible changes at fixed total volume. Neither qualifies as a replacement for the full sampler. The first move was faster in short trials and lost on all four starts in the longer trials. The second moved the spatial profile efficiently but missed the four-volume gate. These are reset experiments on four stored configurations. They do not estimate a cosmological profile, equilibrium, the strength of gravity or de Sitter emergence.

![Transfer performance and the two contributions](transfer.png)

## What changes and what stays fixed

The signed spatial wall crossings assign each four-simplex to an interval j modulo 10. Let Vⱼ count the four-simplices there. Count each spatial tetrahedron once as Sⱼ, using its side with a single negative apex in the sign convention of the code. The other side is in interval j−1. Counting the two incidences of each spatial tetrahedron gives the exact bookkeeping identity

    Vⱼ = Sⱼ + Sⱼ₊₁ + Rⱼ.

Rⱼ counts four-simplices with no spatial walls minus those with two spatial walls in that interval. A simplex with one spatial wall contributes zero to R. This signed remainder is not a separate physical volume. The independent reader checked the incidence formula against direct simplex counts on the inputs. Wall incidences account for 44.8–48.3% of the total counts on these starts.

* **Time-edge transfer.** A local 4→2 change followed elsewhere by 2→4 moves two four-simplices from one interval to another. All internal walls involved are nonspatial. Every spatial tetrahedron stays in place. Only R changes.
* **Vertex transfer.** A spatial tetrahedron has a past and a future tip. In a clean two-cone neighborhood, subdividing that tetrahedron creates four smaller tetrahedra and turns two four-simplices into eight. Undo this at one place and reuse the vertex at another, at least two intervals away. S decreases by three at the source and increases by three at the destination. V changes by three in each adjacent interval on both ends. Every Rⱼ stays fixed.

The unchanged parts are exact restrictions on repeated use of each move alone. They do not prove the cause of all slow mixing. Even a combination of the two preserves the spatial counts modulo three, up to rotation. Keep the ordinary moves available.

## Rates on saved webs

A is the magnitude of the first Fourier harmonic of the ten V counts divided by their sum. The spatial counterpart uses S. The primary rate is Σ(Afinal − Astart)² divided by total measured seconds. It includes proposals that fail. It estimates displacement per second at a specified horizon. It is not an equilibrium sampling rate.

| Measure and horizon | Thin | Spread | Contact A | Contact B | Pooled ratio | Bootstrap interval |
|---|---:|---:|---:|---:|---:|---:|
| Time-edge, A short | 2.21 | 1.76 | 0.83 | 1.91 | 1.60 | 1.11–2.30 |
| Time-edge, A long | 0.15 | 0.68 | 0.11 | 0.57 | 0.275 | 0.19–0.40 |
| Vertex, A short | 0.99 | 0.37 | 0.26 | 1.82 | 0.89 | 0.62–1.30 |
| Vertex, spatial short | 1.97 | 4.59 | 0.93 | 7.42 | 3.20 | 2.00–5.25 |

Ratios above one favor the transfer. Each row uses 32 independent resets per start and method. Percentile intervals use 5,000 resamples within each start and arm. They quantify trial variation for these four inputs only. The secondary statistic measures squared change in the whole normalized V histogram after best cyclic alignment. Its pooled ratios were 2.38 and 0.56 for the time-edge move at the two horizons, and 0.53 for the vertex move.

For the time-edge move the RMS change in A rose from 0.01449 to 0.01535 when effort went up tenfold. For the previous sampler it rose from 0.01166 to 0.02979. The initial speedup was real in these data but soon saturated. The vertex move changed the spatial harmonic by RMS 0.01950 versus 0.01421 for the previous sampler, over different elapsed times. Centering each start separately to remove directional drift gives a spatial variance-rate ratio of 1.80 and a four-volume ratio of 0.50. We did not run the longer vertex test because it missed the predeclared four-volume screen. No long-term spatial advantage is established.

## Reversibility

The intermediate web is a proposal device. All completed transfers preserve vertex count n and four-simplex count M. The current equal-length log weight n ln 4 − 0.8 M − 0.02 (M − 1024)² therefore cancels in the endpoint ratio. The move also preserved the simplex-type and hinge counts in the logs. These arguments assume the same incidence and causal rules as the preceding paired experiment, without additional matter or length terms.

For a time-edge move choose a random four-simplex and one of its ten edges. A removable edge appears four times, so its probability is 4/(10M). Its link must be a tetrahedron boundary with a missing mixed tetrahedral wall. Require two consistent levels with opposite tips, time edges across levels, and spatial edges within a level. For the vertex move pick a random simplex corner. Each eligible donor vertex occurs eight times and has probability 8/(5M). Its full incident set must be precisely the two cones described above.

After removal consider H eligible walls in the common parent of size m = M−2 or M−6. Each has two incidences in 5m wall choices. With up to 48 independent trials stopping at the first eligible wall, the probability of a given one is

    [1 − (1 − 2H/(5m))⁴⁸] / H.

The interval separation check is applied **after** choosing from that common pool. An inadmissible result restores the previous state without trying a different wall. Thus each valid path and its reverse have the same donor multiplicity and the same parent normalization. If multiple paths reach an endpoint, pair them individually. The integer lift assigned to the relocated vertex is a coordinate choice, restored on the audited inverse. Bulk motion has not been inserted into the weight.

## Tests and files

The inputs are the final four unrestrained Replica exchange meshes. For the time-edge transfer 172 changes passed forced reversal and independent reconstruction. For the vertex transfer 45 did. The Python readers reconstructed the smaller webs, counted the eligible walls independently, replayed new connections and checked signed simplices and winding against C. The native checker compared the reconstructed phase assignments and old and new counts. Endpoints were checked for causal cones, orientation, winding, paired incidence and net wall period. The first time-edge log was extended to specify the selected wall and replayed with the same seeds.

Time-edge trials accepted 46,450 changes at short horizon and 468,232 at long horizon. Spatial trials accepted 15,445 changes. Short timing budgets were 10 original sweeps with five grouped proposals, 24,000 time-edge attempts or 46,000 vertex attempts. Long budgets were ten times the short values. The spatial timings were shorter than the reference on some inputs, especially Spread. The rates use actual elapsed times. Short and long input resets are distinct experiments. The old reference was replayed with extra output for spatial comparison. The spatial logger emitted a literal backslash-n between its profile and metric records. parse_profile.py reads both records from that line. The raw files were retained.

## Next question

Before increasing the simulation size, test whether changes of spatial connectivity that survive removal of simple vertex subdivisions can move both parts together. A census found 103, 36, 33 and 25 possible ordered pairs of spatial 3→2 and 2→3 changes with common tips on separated intervals. These are combinatorial candidates only. Their quick count is in availability.csv. Even clean two-cone spatial changes alone preserve the remainder, so a useful proposal should couple them to interior changes or be tested as an addition to the original moves. The key decision is sustained movement of the full profile per second, together with agreement across starts.

See PLAN.md and SPATIAL.md for the staged decisions, rates.csv for comparisons, outcomes.csv and split.csv for detail, and REPRODUCE.md for commands. All earlier runs and papers were left unchanged.
