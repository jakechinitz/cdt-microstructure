# Where the 32k alternation resides

31 December 2026. Exploratory follow-up to [the trace calculation](REPORT.md). The same 80k history used to select the two follow-up starts was already known. These diagnostics leave the frozen experiment, its classification and its score untouched.

The two constructions in the report can differ in four-dimensional vertex orders even with identical spatial slices. The actual 32k data show a different pattern. **Both webs have a large alternating component within the spatial slices themselves.** Thus the shared spatial partition function could affect these particular configurations. Its sign and magnitude there are unknown.

## Check

For each parent read the 80 archived measurement checkpoints at 101,000 to 180,000 inclusive in steps of 1,000. Verify file hashes and reproduce every saved layer volume and maximum order. Count spatial tetrahedra touching each vertex from the past and the future independently. Require equality. For each layer let P be the largest number of incident four-simplices, I the number of incident spatial tetrahedra at that same point and D the maximum spatial order, selected independently. Break ties by smallest vertex ID.

Use the existing whole-hump interior mask, retaining layers where the layer and its two neighbors all exceed 35% of peak spatial volume. For a positive profile Y compute the signed contrast on that mask

\[
 A(Y)=100\,\mathrm{mean}_t (-1)^t
 [\ln Y_t-\tfrac12(\ln Y_{t-1}+\ln Y_{t+1})].
\]

This gives an exact decomposition \(A(P)=A(I)+A(P/I)\). The ratio measures four-dimensional incidence per spatial tetrahedron at the busiest spacetime point. It can depend on the slice as well as the filling. Average the signed results equally over frames, retaining the original time origin. The sign just identifies parity. Units are 100 times a log contrast. This statistic differs from the official local L and has no pass threshold.

| Web | P | I | P/I | D | Outgoing at P | Incoming at P | Layer volume |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | −19.02 | −20.13 | +1.12 | −19.61 | −18.65 | −19.53 | −0.59 |
| 2 | +17.28 | +17.32 | −0.04 | +17.25 | +16.54 | +18.21 | +0.94 |

The independently selected spatial and spacetime leaders agreed in 730/801 and 952/1,032 interior layer observations respectively, 1,682/1,833 overall. Repeated sightings of the same points are included. In particular these are not 1,833 independent measurements.

| End of 20k block | Web 1 P | Web 1 D | Web 2 P | Web 2 D |
|---|---:|---:|---:|---:|
| 120k | −22.27 | −22.56 | 15.02 | 15.33 |
| 140k | −28.16 | −28.13 | 18.54 | 19.05 |
| 160k | −22.24 | −20.61 | 15.74 | 15.91 |
| 180k | −3.40 | −7.16 | 19.82 | 18.73 |

Both sides of each layer track the spatial pattern, even when the whole layer volume barely alternates. This is a decomposition of a measured quantity. It cannot establish which dynamics caused it. The histories were selected, consecutive frames remember one another, and signed averaging can cancel changes of parity.

## Implication

The finite witness proves spatial labels cannot distinguish *all* forms of alternation. This follow-up shows that the actual data have spatial structure they could in principle distinguish. A useful separate calculation would compare the centered label free energies of high- and low-order spatial layers matched for volume on the already saved geometries, with closure tilt and exclusion-only controls. The existing Q.11b vacuum predicts no extra label correction either way. A proposed decorated measure would need its own justification before changing the simulation.

Reproduce with python -B orders32.py on the machine with the archived checkpoints. Frame-level results are in orders32.json. The script reads archives only.
