# Native network review, 24 December 2026

**The history experiment is asking whether the cell rules can select extended space. The current score measures six-step loop closure.** At the proposed 3:1 weighting the mixed starts remain undecided, and even a perfect score leaves an ambiguity about spatial extent.

## What the saved records support

I read the four rule and overview files, checked the recorded trajectories and inspected the network code, especially the spatial walk, time transport, initialization and reporting in net3.c. This is an independent diagnostic of the score. I did not repeat the simulations or verify the sampler's equilibrium distribution.

- The correction in README.txt supersedes its earlier counting claim. I found no derivation of the numerical 4.55 and 6.05 bit thresholds in this folder. The flat-start holds and recovery after limited damage demonstrate persistence and repair over those runs.
- Variant B at 3:1 ends at 0.488 and 0.504 from mixed starts. The long trace starts at 0.369 and records 0.480 after 1,500 measurement sweeps and 0.504 after 4,000. The 0.90 and 0.10 decision thresholds are both unreached. B at 4:1 ends at 0.694 and 0.740. B at 5:1 ends at 0.501. The 3:1 flat starts end at 0.996 in A and 0.998 in B.
- A mean near one half cannot locate a boundary. The current report routine declares a half array but never reports the two regions separately. The preparation limits the A sites that can participate. The reported fraction then aggregates over both kinds of cell and all time slices. The claim that the original flat side merely repaired its edge needs spatial data.
- H.9a distinguishes the inversion complex, the simplicial host and the additional geometric information required to describe curved states. Q.11's angle weight motivates testing variant B. The particular corner transport and its identification with a cone still need a derivation on this network. The paper's area ratio at the simplicial host does not, on its own, derive the transfer to a different class of histories.

## A reproducible counterexample to the score

Let n = L cubed and take n A cells and n B cells. Use four ports, the same label on the two ends of each bond, identity rotation, periodic time and no changes from slice to slice. For a finite abelian group of order n join A(x) to B(x+s) at the port corresponding to s.

- Diamond uses three cyclic coordinates of period L with shifts 0, e1, e2, e3.
- The tube uses one cyclic coordinate of period n with shifts 0, 1, 4, 6.

Both networks are connected with four distinct neighbours at every vertex. In the tube the six positive differences among shifts are exactly 1 through 6. No two distinct ordered differences coincide modulo n for the tested sizes, so the tube even avoids four-cycles. With identity transport the code repeats three distinct ports twice. The displacement is a − b + c − a + b − c = 0 in either group. Thus every tracked corner returns in six steps. Both networks have two counted space loops per cell and two time loops per cell per boundary. Equal static weights follow for either turning variant and any common choice of the two bit weights.

| Cells | Diamond diameter | Tube diameter | Reached in 8 hops, diamond | Reached in 8 hops, tube |
|---:|---:|---:|---:|---:|
| 128 | 8 | 12 | 128 | 92 |
| 432 | 12 | 37 | 383 | 92 |
| 1,024 | 16 | 87 | 519 | 92 |

In two hops the tube advances at most six positions in either direction and can realize every integer in that interval. At distance at most 2r for r at least 2 the volume is min(n,12r+1) + min(n,12r−5). This grows linearly until wraparound. Diamond has three independent coordinate directions before finite-size saturation. The examples are homogeneous under translations and exchange of the two cell classes, so the ball volumes apply from every origin.

This is a statement about the terms scored by net3.c. It does not establish that the tube can be reached from the initialized diamond by the allowed moves, that it dominates the measure, or that it satisfies every embedding or global constraint in the full paper. H.9a already separates global strong isotropy from local port symmetry. The example shows why that distinction matters here.

## Before scaling up

1. Keep the six-loop fraction. Record it separately for both initial groups and by time slice. Record the graph-distance profile from a fixed sample of cells, including disconnected components, and the radius reaching half of the component. Use fresh measurement randomness separate from the update generator. net2.c already contains a distance routine. Its use of the simulation random stream should be avoided for a paired comparison.
2. Check the reader against diamond and the tube at several sizes. The small box saturates quickly. Compare distance growth and size dependence before interpreting the six-loop score as recovery of three extended directions.
3. The network history count needs a boundary condition. Even with a bounded choice of changes per step, a freely chosen first graph can be repeated unchanged around periodic time. A fixed initial graph and a sum over periodic histories pose different entropy questions. Establish the allowed initial graphs and how T grows with L before concluding that locality removes the space-only counting issue.
4. Preserve the original mixed-start decision. A separate question is whether a matched pair of runs with and without freely proposed individual turns changes relaxation. Restricting a Monte Carlo proposal alone can change mixing or accessible states. A physical prohibition on a lone turn would need to be a constraint on the histories themselves.

The deterministic check in `six_loop_check.py` implements the identity branch of the coded walk and separately verifies every three-port word. `results.txt` records the source digest and exact counts. No active runs, papers, or original research files were changed.
