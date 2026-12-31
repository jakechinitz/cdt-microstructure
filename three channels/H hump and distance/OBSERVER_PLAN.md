# Places and forward reach on archived H histories

31 December 2026. Written before reading H reach results. Known in advance are the previous H distance, dimension and layer tests and Claude's small checks. Use H1,H2 as calm references and H3,H4 as stuttering histories. Same primary frames at 400k,460k,520k,580k and repeat at 410k,470k,530k,590k. Report each history separately. Frame sets are correlated. No inference of equilibrium or a physical signal law.

## Sampling and spatial variation

Use the slab of each four-simplex, indexed by its lower time on the 80-cycle. Draw a uniform sample without replacement of 384 starting pieces from slabs at least 80% of maximum total four-simplex occupancy. Use seed 10000000 + relative sweep + web number. Report the first 96 as a sampling check. Same origins for every graph. Include self and all reachable pieces on all slabs. Find the radius at which median log cumulative count crosses log(0.01 N4) or log(0.10 N4) by linear interpolation between integer radii. At this common radius measure the population SD of log count as in claude_same_from_everywhere.py.

Average frame SDs with equal weight. Compare each stuttering web to the average of the two calm means in that set. Claude's marks are SAME if ratios at both scales are at most 1.25, UNEVEN if both exceed 1.25, otherwise unclear. Require agreement of the two frame sets. SAME is a bound on excess variation. It allows large absolute variation.

## Direction

1. Undirected five-neighbour dual as in Claude's test.
2. Strict forward dual. Assign rank 4t+k−1 to a simplex in slab t with k upper vertices. Follow only links increasing rank by one modulo 320. This exactly orders adjacent barycentric times, including the periodic seam. No within-rank travel. Stop at 159 hops, before half the period. If the median cannot reach a target report it as unavailable, keeping all starts, and report the terminal reach and the fractions making each target. Same-rank travel is separately tested as a sensitivity check by permitting zero as well as +1, with the same cap. It is a distinct definition.
3. Forward on the actual edges. Start with the upper vertices of the sampled piece. In the next slab count each simplex incident to a reached lower vertex once. Propagate from reached lower vertices only to upper vertices of that simplex. Repeat one slab per step, without propagation along spatial edges. Count cumulative reached pieces, starting with the source alone. Stop before half the period, at 39 slabs. This is a vertex-flooding convention. Also report the conservative count where all lower vertices must be reached to count a piece, keeping the same directed vertex paths. A piece-counting rule is necessary because time links join vertices. Neither convention is a matter Hamiltonian.

Apply the same median, spread and excess marks to these additional probes when scorable. If any frame in a required group misses a target give no full-set verdict. No replacing a missing radius with a survivor-only mean.

## Who has greater reach?

Use the same interpolated log counts. High vs low compares adjacent eligible slabs, high being the one with larger maximum vertex order at its lower time. Average signed high minus low differences of slab means over all eligible adjacent pairs. Skip equal orders and missing pairs, reporting coverage. Also report using a single high parity fixed by the sign of the mean alternating log peak order difference over those pairs. Near vs far uses distance within each slab by shared tetrahedra to pieces incident to the lower layer's busiest vertex. Break equal orders by smallest stored vertex ID. Use the closest and farthest quarters of sampled origins per slab, with fractional weighting over distance ties. Average near minus far log reach with equal weight over eligible slabs with at least 8 starts. Also compare inside strata of the same slab and simplex type with at least 8 starts. Give the one-step contrasts even if higher targets are unavailable.

Convert signed mean log differences to geometric count ratios. Report frame values and absolute magnitudes to prevent sign cancellation. New warning threshold for a systematic group advantage is a factor above 1.25 in either direction at both targets in both sets, with consistent direction. A smaller or mixed result still warrants reporting. Compare against both controls, including advantages common to all four histories. This is a descriptive screen, with no test of statistical equivalence.

## Integrity

Validate the counts independently on smaller geometry, verify H hashes, simplex times, peak orders and neighbourhoods and retain per-origin results. One worker at idle priority, one snapshot at a time, memory ceiling, no production or paper writes. The 64k pair takes priority.
