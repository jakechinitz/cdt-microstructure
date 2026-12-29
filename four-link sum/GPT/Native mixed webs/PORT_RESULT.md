# Hinge loops and local legality in the free web

26 December 2026. The recommendations concern the typed event sampler in Free webs 2026-12-26/Free web/f.c. Its code and runs are unchanged.

## Send to Claude

1. Leave the commuting-square veto off. Every first split of a flat link violates it at three neighbouring events. The split has a 4D filling under the earlier geometry checks.
2. Every one of the 175 input/output masks in which some family passes through has a finite filling witness. This includes every possible newborn mask. A mask alone cannot veto any of those births. The result says nothing about a particular surrounding pattern.
3. Downward closure is sufficient for defining the previous rank catalogue. It is unnecessary for the signature, incidence and local filling checks. A verified placement contains rank 1100 in family order while rank 0100 is absent. Reachability under the narrower split dynamics is separate.
4. Use hinge_probe.h to count the paper's elementary six-rings on the two-sided event graph as a diagnostic. Enforcing the entire flat ring structure on every intermediate graph freezes the first move in either direction. The paper has no general two-link 4D admissibility criterion for this event graph.

## What the paper fixes

Line numbers refer to the full Entropic Scalar EFT.tex.

* H.9a, lines 7614–7637, supplies a point-inversion development. The flat spatial graph is bipartite. Its elementary hinge loops use three distinct ports in the repeated word i,k,j,i,k,j. The proposed cell is a ten-vertex cage with four skew hexagonal faces and twelve boundary hinges. A pair of faces of an ordinary tetrahedron selects one edge. In this cage the six unordered pairs each support two hinge segments. At the turn between i and j either of the two remaining families can be k.
* I.2, line 10992, uses a spatial diamond graph times an interval. Each spatial site has one temporal successor. I.5, lines 11350–11351, describes a dual hexagon for a spatial hinge extended through time and a dual mixed square for a spatial face at a time boundary. This passage computes a gauge matching on an already specified cell complex. Its final sentences explicitly separate the simplicial host and leave the map open.
* A closed loop is dual to a hinge once the incidence data are supplied. The implication cannot be reversed for every graph cycle. In the four-dimensional simplex calculation the primal hinge is a triangle and the loop traverses incident four-simplices. The sampler stores event arrows, with up to four inputs plus four outputs. These vertices have no automatic identification with spatial cages or four-simplices. The paper's mixed square includes a temporal direction. An arbitrary pair of named forward arrows in f.c need not be that square.

## The explicit cut test

Create an outgoing and incoming copy of each event. Treat each arrow x to b of family i as an undirected link from x+ to b−. This is an incidence construction. On the regular periodic lattice it recovers the diamond cuts. On an irregular graph there is no guarantee the resulting components are spatial sections.

At x+ choose i<j and k distinct from both. Compute

    b = out_i(x)            a = out_j(x)
    c = in_k(b)             e = in_k(a)
    d = out_j(c)            t = out_i(e)

All entries must exist, d and t must coincide, and the three vertices on each side must be distinct for a simple six-ring. A count over all x,i,j,k sees every such ring at three outgoing turns. This needs the outgoing port values at distance two, so the target IDs may be at distance three. A strictly induced radius-two ball can omit that equality information.

| Configuration on a periodic 6^4 test | Flat hexagons | Open candidate turns | Mismatched turns | Disagreeing forward squares |
|---|---:|---:|---:|---:|
| Original | 5,184 | 0 | 0 | 0 |
| First birth | 5,178 | 24 | 6 | 3 |
| First removal from original | 5,160 | 48 | 12 | 3 |

For a split x to z in direction f through y, take u=x−e_g. The path g then f ends at y and f then g ends at z. Both exist for each g different from f. There is no effect of boundary or averaging in this argument. In the flat death case, deleting the f-neighbour y of x creates a shortcut to y+e_f. Starting at x, taking g then f reaches y+e_g and taking f then g reaches y+e_f+e_g. The same veto blocks this move too. The removal test concerns the graph operation only.

A further risk arises if the six-step word is extended to wind until it returns. With an unchanged cyclic triple of distinct names, returning to the same oriented turn requires a multiple of three steps and returning to the same side requires even length. Therefore closed lengths are 6m. With the fixed H.9a dihedral angle π/3 the spatial deficit is 2π(1−m), always nonpositive. This conditional extension cannot represent positive spatial deficits. It is not a theorem about the original four-dimensional angular action.

## Witnesses

Write I,O for occupied input and output families. A new event always has f in both. For fixed f any subset of its six other directed ports can be realized by first splitting the f-links at the selected neighbours x±e_g and then splitting x's f-link. The side rule finds exactly those available partners. There are 256 total masks and 3^4 with disjoint I and O. The difference is 175. cut.py independently implements the f.c split and inverse on the periodic web, realizes every mask and restores the original adjacency.

For the geometry check, fix f=0. Each other axis has four statuses, neither, incoming, outgoing or both. Permuting the other three axes reduces the 64 choices to 20. ports.py constructs all 20 using single-family patches with finite exteriors. All pass both Gram signature tests, inner arrow coverage, oriented walls and closed triangle-link checks with at most four arrows on each side. port_wide.py repeats sparse, asymmetric and full cases in a larger window. These are local existence witnesses with the existing clock and distance conventions. The periodic sampler has no marked exterior. No claim is made that every embedding of the same mask passes.

For a counterexample to downward closure, use ranks 1, 3, 4 at one anchor (bit values 1, 2, 4, 8), omit 2, and keep missing-target links absent. Rank 3 is reached via 1. It has just one input and no output. The ordinary anchor lacks its output toward 2. The whole rank set is connected to the exterior. A local repair preserved the oriented boundary and embedded volume. The same repair passes at radii 3.4, 4 and 4.5. The last two interior angular sums both give −0.55595559. The smaller window cuts off some of the effect. This is an existence test with missing targets permitted. It does not show that f.c can make that hole by splitting links. The previous full three-family crossing also has a terminal rank with three inputs. A complete classification of disjoint masks remains open.

## Null ports and time

Q.11 at 19865–19879 normalizes a complete turn around an existing hinge. The trace of the normalized half-bond is one. That does not supply a tensor for a missing endpoint. The exclusion of a per-vertex multiplier by flat subdivision concerns flat refinements. The D=1 conclusion around 19940–19950 removes an independent factor on a slice. Neither identifies a missing port with a flat refinement. Line 5982 says a horizon cut loses the capacity partner while retaining the geometric boundary datum. Applying that construction to a transient bulk gap would require defining what carries the boundary and how it closes. I find no derived adjustable penalty. A unit null-port factor is a reasonable control assumption. Even then the existing geometric action can change because incidence changes.

A radius-two check cannot certify global time order. For example a sufficiently long periodic line and its unwrapped cover look the same locally, while strict increasing scalar time around the closed line is impossible. A periodic model can use a lift with winding data. This observation concerns the global clock and does not rule out additional local necessary tests for particular filling prescriptions.

## Using the files

Include hinge_probe.h after the declarations of out, in and N in a separate copy of the sampler. At measurement intervals on a consistent graph use

    long long h[4];
    h9_count(h);
    printf("open %lld hexagons %lld mismatch %lld degenerate %lld\n",
           h[0],h[1]/3,h[2],h[3]);

The helper h9_ports_ok checks index, self-link and reciprocal consistency only. The ring counter takes 12 constant-size tests per event. No random draw or weight changes. I tested the header logic through a declaration-only translation to JavaScript against the independent Python enumeration on four configurations. Native C compilation was unavailable and the original program was not modified.

Data are in cut.json, port_masks.csv, port_checks.csv, port_wide.csv, rank_witness.json and rank_wide.json. check_probe.py rechecks the diagnostic without writing output. Other scripts use exclusive output creation. The failed early searches in open_rank.py and open_rank.jsonl are superseded by rank_retry.py.
