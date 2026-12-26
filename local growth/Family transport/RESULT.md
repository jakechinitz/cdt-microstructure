# Can a family survive a loop, and can a sheet end?

26 December 2026. Independent audit of the four-colour construction and a one-event ending.

**Decision.** Keep the flat expanding benchmark. Treat four persistent families as a geometric postulate for finished slices. Forward-only copying follows in the particular slot construction if existing channels must land injectively, or if the four designated arrows must be irreducible causal links. Four outgoing arrows alone leave the question open. None of these facts selects a rate of expansion.

[Code for family transport](families.py) · [Code for endings](end.py) · [Recorded checks](checked.json)

## 1. What survives the sphere test

Assume a finite closed simplicial three-manifold, spherical vertex links, one corner of each cyclic colour per tetrahedron, four neighbours each of the next and previous colours, and the proposed transport. The positions in a tetrahedron are the four directed steps c → c+1 modulo four. At the wall missing colour c, exchange positions c−1 and c. This rule follows if the step names are distinct within every tetrahedron, shared steps agree, and outgoing edges at a vertex have distinct names. Two steps stay on the wall. The replacement step leaving the shared previous vertex must change name, forcing the exchange. The existence of four ports alone does not impose this transport.

For an edge the two missing colours alternate around its circle of tetrahedra. Adjacent missing colours give a product of order three, opposite ones order two. A return to identity therefore requires degrees divisible by six on consecutive-colour edges and by four on opposite-colour edges.

At a vertex let m count opposite neighbours. Its spherical link has 8+m vertices, so it has F = 12+2m triangles. Each triangle uses one opposite neighbour and each such neighbour occurs at least four times, since its circular link alternates two colours. Thus 4m ≤ F and F ≤ 24. Counting the four next neighbours instead requires F ≥ 4×6 = 24. Equality forces m = 6 and every degree is the minimal allowed one, including the previous neighbours.

**Metric qualification.** For the regular spatial development let the four unit vectors sum to zero with pairwise dot product −1/3. In each tetrahedron take their successive partial sums, omitting the repeated endpoint. The four successive edges have length 1, the two opposite-colour edges have length 2/√3. The internal dihedral angles are π/3 and π/2 respectively (from the face normals). Thus every edge has zero deficit. Vertex links are smooth unit spherical surfaces of sphere topology. This gives a locally Euclidean metric. A compact simply connected sphere cannot carry it, since development would map it locally isometrically onto an open and compact nonempty subset of Euclidean three-space. The same incidence data alone do not fix the physical metric. In particular an independently evolved metric can curve on a regular grid. If every name returns globally, the developed frame has only translational identifications in this model. Zero edge deficits alone would leave global holonomy to check.

### A stronger obstruction requiring just one family

Suppose one step name returns on every closed path under that transport. In each tetrahedron give its named step increment +3 and every other step −1. The sum is zero. Assign each diagonal its two-step sum and negate increments on reversal. Adjacent tetrahedra agree on the entire shared face. The two swapped positions contribute through their sum on the diagonal across the missing corner. Each triangle has zero circulation.

On a simply connected slice the increments then integrate to a single-valued vertex height (sum along a path, independent of path by triangle relations). At a highest vertex of colour c, the incoming step c−1 must be the named one in every incident tetrahedron. Cross the face missing c−1. It still contains the highest vertex, yet the name moves to step c−2. The new previous vertex would be higher. This contradiction already excludes a single globally invariant family on a closed simply connected slice. This proof uses neither the star count nor a prescribed angle. A local sheet that terminates or changes name does not meet its hypothesis.

### Independent code check

I rebuilt the periodic sample using four residues and followed the full graph of (tetrahedron, permutation) states from one starting frame. This includes long loops around the box. I also checked face pairing, connected vertex and edge links, spherical link Euler counts and the four-neighbour requirements. The sphere topology of the two search outputs is taken from their construction. The permutation results do not need that identification.

| Input | Tetrahedra | Edges failing local return | Permutations returning to the starting tetrahedron | Fixed names |
|---|---:|---:|---:|---:|
| Periodic control | 1,536 | 0 | 1 | 4 |
| web_4_1 | 64 | 64 | 12 | 0 |
| web_4_2 | 68 | 60 | 12 | 0 |
| web_5_1 | 90 | 70 | 12 | 0 |

All the permutations on the three examples are even. They preserve handedness and still move every name somewhere in the group.

## 2. The paper

References are to the current full source, Entropic Scalar EFT.tex, as read on 26 December. Use the paragraph names if line numbers shift.

- The four-port argument around lines 4667–4682 distinguishes neighbours and orders the local routing state. Its injectivity concerns occupied letters within one register.
- H.9a opening and paragraph 1, around lines 7366–7393, distinguish the geometric completion from capacity and allow nontrivial loop transport. The continuous spin connection and the discrete family permutations are separate objects.
- H.9a paragraph 2e, around 7608, preserves a global orientation sign through renewal. An even three-cycle already shows why that sign cannot protect four names.
- H.9a paragraph 2f, around 7613–7639, gives a reusable port convention in the developed flat inversion vacuum, separates position from spin transport, and explicitly leaves dynamical selection open. The paper distinguishes the inversion and simplicial constructions. C.8 around 5214–5219 counts renewals on a balanced complex.

I found support for using persistent names on the reference vacuum. Extending the four-colour transport to every finished physical slice, requiring trivial family holonomy and carrying the same names through births are extra assumptions. The argument above does not classify all possible spatial realizations of the paper.

## 3. A sheet ending and its exact exclusion

For a time cut count every crossing arrow once, including long arrows. Passing an event with d inputs changes that count by 4−d. Four outputs plus at most four inputs makes the cut count nondecreasing. Exactly four of each conserves it. This is a statement about channel count. It does not by itself identify a sheet or equate channel count with proper volume.

**Counterexample with designated arrows.** Start with the four-coordinate directed lattice. Replace the arrow from 0 to e₀ by 0 → w → e₀. Add w → eⱼ for j = 1,2,3 and keep the old 0 → eⱼ arrows. Every event has four distinct outputs. The new event has one input. Three receivers each have five, absorbing the three extra crossing arrows. All later old arrows are unchanged. This is the one-event case of the earlier heights.py clamping prescription.

I rebuilt the 16 incident cubes. The 384 original four-simplices become 408, with the same 384 boundary walls, 828 paired inner walls with opposite orientations, positive chart determinants and unchanged chart volume. All 66 inner walls spanning three ticks have a completion on each time side. With longest-path time and unique shortest-arrow displacements every one of the 408 pieces passes Euclidean and Lorentzian signature tests. The clock delay can propagate beyond the block. Only the local filling was tested.

**Limits.** At the origin all four outputs are consecutive simplex edges but three are bypasses via w. Only one is a causal cover. Also 54 of the 408 pieces fail to realize the spatial distances in a common Euclidean 3-space per piece. This is a counterexample to output counting, with several geometric checks. It is excluded if either of those stronger rules is adopted. Unitary independent signals could not simply disappear at five-to-four mergers. The extra state would need routing or storage.

A graph-only control splits one regular event into two simultaneous events with two incoming arrows each and the same four future neighbours. Four later receivers have five inputs. All arrows are irreducible one-tick links, with channel count 256 → 260 → 256. This tests the abstract degree claim only. It supplies no simplicial filling.

### When copying really is forced to continue

In the slot construction an old site x has copy indices 0 through hᵢ(x) in each family i. Crossing the top of direction j resets that index and transports each transverse rᵢ to min(rᵢ, hᵢ(x+eⱼ)). For i different from j, the necessary and sufficient condition for no mergers in this crossing is

    hᵢ(x+eⱼ) ≥ hᵢ(x).

If height falls, take two source slots immediately at and above the new height, with j already at its top. They have identical j targets. The lower one can reach the target via an i step and then a j step. Its designated j arrow is redundant. If every transverse height is nondecreasing, the crossing preserves all transverse indices and no detour can return to the same target in the unwrapped directed chart. Thus insisting on four irreducible designated arrows also forces the inequality here. I exhaustively checked all 729 pairs of three transverse heights in {0,1,2}. All 513 drops produced mergers and redundant arrows. All 216 remaining pairs were injective.

Iterate this inequality and the region containing a copy must extend through its whole tangential future. This proves persistence for this construction, subject to the no-merger or cover premise. It does not set a new birth probability, prevent a changed routing law, or require an additional birth after a sheet has completed. The inverse of a physical process and a sampler proposal deleting one history entry remain distinct.

## 4. Implication for the build

A flat spatial reference and a de Sitter spacetime can coexist. A periodic flat box probes local geometry, without establishing global equivalence to the entire closed de Sitter spacetime. Preserve the independent curvature, shear, directional expansion and proper-volume checks. A constant rate of increase in the number of events is insufficient.

Claude's later Birth counting/RULE.txt already records a terminal burst at fixed total and duration. The function run in law.py assumes H = C b^(1/3) and evolves N by exp(3H). This is a mean-field question about the time dependence of b. It does not measure the metric from unconstrained microscopic histories. The reference simulation and that calculation address different questions.

Reproduce from this directory with python -B families.py and python -B end.py. The first reads the three original web tables from Free webs 2026-12-26. The second requires NumPy. Both print results and leave prior files untouched.
