# The combined transfer stalls on all four starts

26 December 2026 · Native paired-face model · Net period ten · Target 1,024 four-simplices

**Hold the large de Sitter run.** The new move is reversible in the tests. It loses on all four longer comparisons and leaves the vertex membership of each interval fixed. That membership tracks a large fraction of long-horizon profile changes in saved runs. No physical coupling changed. This screen measures Monte Carlo mobility, with no conclusion about equilibrium or cosmological expansion.

![Transfers and vertex counts](result.png)

## Decision from the planned test

For interval j write V for its four-simplex count, S for its spatial tetrahedron count on the single-negative-apex side, and Rⱼ = Vⱼ − Sⱼ − Sⱼ₊₁. Transfer a spatial 3→2 change together with a temporal 4→2 change to a different pair of intervals. The spatial part changes S by one and V by one in each adjacent interval. The temporal part changes R by two in one of those intervals. The receiver reverses these changes. This breaks the earlier spatial-count residue constraint. Each transfer conserves M = ΣV, n = total vertices, ΣS, and the parity of R in each interval.

A = |FFT(V)[1]| / M. Each entry compares Σ(ΔA)² / Σseconds to the saved grouped sampler. There are 32 resets per input per method per horizon. Short and long use 400 and 4,000 paired attempts versus 10 and 100 grouped sweeps. Failed attempts count against elapsed time. Auditing is outside timing. Reference times come from the earlier runs on this PC. The arms differ in elapsed time, particularly on Contact B. These are comparisons at the specified horizons, without extrapolating a diffusion rate.

| Horizon | Thin | Spread | Contact A | Contact B | Pooled | 95% reset bootstrap |
|---|---:|---:|---:|---:|---:|---:|
| Short | 1.605 | 0.060 | 0.160 | 0.069 | 0.539 | 0.339–0.823 |
| Long | 0.155 | 0.051 | 0.061 | 0.028 | 0.096 | 0.057–0.152 |

The predeclared gate was a long ratio above one with wins on at least three starts. Removing each start's mean displacement gives a pooled 0.072 at the long horizon. Using the full normalized V histogram with cyclic alignment gives 0.291. Bootstrap intervals resample trials 5,000 times within each arm and input. They omit timing-systematic errors and uncertainty from choosing only four starts.

There were 2,015 short and 20,849 long acceptances. Increasing work tenfold changed the paired RMS displacement from 0.00780 to 0.00809. The grouped reference rose from 0.01166 to 0.02979. Testing a mixture with the grouped method would be a separate experiment.

## What the transfer freezes

Count each distinct vertex used in interval j once to obtain Uⱼ. A vertex may contribute in several intervals. Each spatial change has the same five spatial vertices and the same apex on each side. Each temporal change uses the same six vertices in a single interval. Hence even the identities of the vertices in each interval stay fixed, up to rotating the clock origin. This restriction survives arbitrary repetitions. In the final saved long reset on each start, the minimum total symmetric difference after cyclic alignment was zero for the combined transfer and 32, 50, 57 and 22 vertex-interval memberships for the grouped sampler.

**Exploratory check.** I used 600 stored free-slot frames from Replica exchange. For the complex first harmonics normalized separately by total counts, fitting V's harmonic to U's through the origin gives slope 1.6401. On 1,200 other saved frames from Grouped contacts the fractional reduction in squared error relative to zero is 98.2%. This mostly describes differences between shapes. Both counts come from the same simplices.

For changes, first subtract each walker's mean amplitude within its run in the training data. The resulting slope from vertex amplitude to volume amplitude is 1.24489. Use that fixed slope on differences between pairs of frames in the grouped histories. Score = 1 − Σ(ΔA − 1.24489 ΔA_U)² / Σ(ΔA)². Scores against a prediction of zero change are as follows.

| Sweeps apart | Pooled | Thin | Spread | Contact A | Contact B |
|---|---:|---:|---:|---:|---:|
| 20 | 0.149 | 0.190 | 0.093 | 0.102 | 0.198 |
| 100 | 0.352 | 0.438 | 0.213 | 0.177 | 0.507 |
| 500 | 0.615 | 0.788 | 0.120 | 0.307 | 0.800 |
| 1,000 | 0.794 | 0.880 | 0.625 | 0.571 | 0.843 |

The windows overlap and the runs share model assumptions and starting families. This is a descriptive association. It neither identifies a cause nor predicts future volume from present information. It suggests tracking U in future trials without putting it into the physical weight.

## A transfer that can change vertex membership

A simple undo of a spatial edge subdivision found only 2, 1, 0 and 0 donor vertices. I then screened contractions of spatial edges xy. Require the intersection of the two vertex links to equal the edge link, signed labels to agree on common neighbors and winding to agree via xy. This left 69, 58, 52 and 63 candidate edges. In every case x and y shared two intervals.

I selected the exploratory middle range of 10–14 incident four-simplices, larger than the six removed in the previous simple vertex transfer. The 15, 22, 16 and 20 selected contractions all passed the independent signed causal checker, paired spatial wall tests, winding consistency and preservation of interval assignments on surviving pieces up to rotation. Each removes one vertex membership in both intervals. The two intervals can lose unequal numbers of simplices. The other degrees remain unscreened beyond the local filter.

**Candidate inverse.** In the smaller mesh the merged vertex has a link made of tetrahedra. Color each tetrahedron by which endpoint it came from. A triangle between different colors recovers exactly one removed four-simplex after adjoining x and y. Both colored regions were connected in the link dual graph for all 73 cases. Reconstructing this way gave exactly the original simplex sets. The common signed edges copy their labels to both sides, xy is spatial, and the original relative winding can be restored as a vertex gauge choice. Only the combinatorial reverse was replayed in cuts.py.

For a potential weighted proposal, choose a vertex uniformly in the common smaller mesh. Take a uniform spanning tree of the dual graph G of its link. Delete one uniformly chosen tree edge. An unordered connected split A,B has probability

    p(A,B | G) = τ(A) τ(B) e(A,B) / [τ(G) (|G| − 1)].

Here τ counts spanning trees of the indicated induced graph and e counts edges across the split. Each such tree has one crossing edge, with arbitrary internal trees and a choice of crossing. For a valid split require a spherical interface, compatible signs, lifts, manifold and causal checks, and an exact inverse contraction. Reject invalid splits without retrying. For a fixed-size relocation contract a uniformly drawn edge, propose one split in the common parent, and require equal removed and added simplex counts. With uniform draws over all edges, the reverse/forward factor is E_old / E_new times p(old split) / p(new split), with E the total edge count. Pair paths individually and use consistent endpoint labeling or fair endpoint coin flips on both sides. The parent vertex probability cancels. This is a proposal design pending a detailed-balance implementation test. The particular recorded inverse cuts had conditional probabilities from 2.7 × 10⁻⁷ to 1.84 × 10⁻⁴, median 1.26 × 10⁻⁵, from floating-point Laplacian cofactors. That is the probability of one precise partition given the vertex, not acceptance of any valid partition. Measure aggregate valid mass and odds before building a long chain.

## Implemented transfer odds and checks

The target log weight n ln 4 − 0.8 M − 0.02 (M − 1024)² cancels between endpoints. Intermediate smaller meshes are proposal devices. In each bank draw simplex-edge incidences with replacement. A spatial removable edge occurs six times and a temporal one four times among 10M incidences. Keep repetitions. Among 320 spatial and 96 temporal trials choose uniformly from H compatible hit pairs. The temporal interval must touch the spatial wall. Supports may meet in at most three vertices and neither changed edge can be in the other support. Both inverse patches are checked in the common parent.

In that parent the spatial expansion triangle has four incidences among 10(M−4) simplex-triangle choices. The temporal expansion wall has two among 5(M−4) choices. Take the first qualifying hits in independent banks of at most 160 and 48, retrying the pair up to eight times for compatibility. Every compatible receiver has the same probability conditional on this parent. Disjointness of source and receiver intervals is checked only after drawing. A failed check returns to the original web.

For the reverse donor banks, force the two marked hits for the new pair and draw all other slots afresh. Conceptually keep the same marked indices on reversal. The code places the marks first by exchangeability. In a paired forward and reverse path the unmarked draw probabilities cancel. The two marked incidence probabilities are constant at fixed M. The common receiver law cancels too. The selections contribute 1/H_forward and 1/H_reverse, hence accept with min(1,H_forward/H_reverse). No angular cost or measured profile enters the selection. This argument assumes the inherited ensemble and valid inverse patches.

All 77 completed audit paths were forcibly reversed before the odds test. The 52 accepted paths also replayed independently from vertex lists in Python, including signs, lifted edges, S and V. The saved endpoints passed the independent checks. The internal check compared all phase assignments and geometry counters at every timed batch endpoint.

## Files and replay

Use a new sibling directory with the source scripts and pair.h to replay without replacing saved data. Keep the previous Volume transfer, Replica exchange, Grouped contacts and their sibling dependencies. On this machine use Zig cc and Python with NumPy and Matplotlib. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1.

    python -B build_pair.py <path-to-zig.exe>
    python -B run_pair.py audit 735100 1 300 -1
    python -B validate.py
    python -B run_pair.py speed 735150 3 400 1
    python -B run_pair.py brief 735200 32 400 1
    python -B run_pair.py extended 735300 32 4000 1
    python -B validate.py brief extended
    python -B compare.py
    python -B support.py
    python -B holdout.py
    python -B edge_sites.py
    python -B contract.py
    python -B parents.py
    python -B cuts.py
    python -B chart.py

See scores.csv and ratios.csv for performance, supports.csv and holdout.csv for vertex counts, parents.csv and cuts.csv for selected merges. The predeclared performance test ends with the long comparison. All vertex and inverse-cut analyses are follow-up diagnostics. No earlier run or manuscript was modified.
