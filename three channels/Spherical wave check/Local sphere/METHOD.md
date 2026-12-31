# Fixed-length response on populated spherical histories

## What this tests

For each of eight 32k checkpoints make sixteen anonymous copies on disk. The original web is the blank. Use its own occupied three-spheres and existing legal neighborhoods. Program the two patterns by changing **connectivity only**. The time convention is the web's layer number. The Monte Carlo sweep number distinguishes saved examples. No Monte Carlo sweep is interpreted as physical time.

These copies are selected by hand through an algorithm. Even though each copy has exactly its original geometric weight, their relative frequencies have no physical meaning. The response experiment establishes what a detector can read from these edits. It cannot determine the frequency, speed, mass or number of wave modes. The old tests of turnover concerned a free interior equilibrating against a pinned boundary. That question remains separate.

## How to plant an intrinsic deformation

Pick a time slice and a four-sided patch in it with boundary A,C,B,D. When the diagonal AB is present, the patch is a pair of equilateral triangles. Intrinsically unfold them. AB has length 1 and CD has length √3. The opposite triangulation interchanges the lengths. Each triangular face still has three unit sides, the boundary is fixed and the area remains √3/2. Comparing the two states in the marked diagonal directions gives a trace-free change. The two triangles need no ambient Euclidean embedding. Only lengths inside the marked disk have this interpretation.

The change must also be legal through time. The link of AB in four dimensions must be the suspension of a single simple cycle with poles C,D. CD must be absent. The replacement interchanges the two diagonals in the join of the disk and the cycle. The boundary of this four-ball is unchanged. All four corners have the same time. The operation preserves the type of every replaced piece and hence the weight in the current r=3 engine. The existing library verifies the cycle, counts and inverse. Forced orientations are for calibration only. The library's prior layer-zero restriction stays in effect.

[Source preparation](plant.py) chooses nonoverlapping changed stars and distinct corners. The native engine checks the full geometry after each constructed copy. Each copy is reversed and compared to its starting set of 4-simplices after sorting away order. A separate all-disks reversal also runs the full engine audit. Counts are checked by slab and time type. The busiest point is allowed to change. No volume setting requires adjustment.

## Reference fields and inputs

The three real fields are seeded random scalar values, smoothed by four half-lazy nearest-neighbor averages on the original web. Within each layer, choose a quarter of the vertices as probes, round down and whiten their three fields. X,Y are extended from the probes harmonically on the unweighted spatial edge graph. Z is standardized in the layer after the probe values are replaced. The resulting material marks stay fixed under both drives. No probe vertex is a diagonal corner. Other pieces touching a probe may change. The control surfaces therefore have limited separation from the edits.

For the two diagonal vectors projected into X,Y coordinates form the difference U of their outer products. The plus driver uses Uxx−Uyy. The cross driver uses 2Uxy. Both tests use the same material axes. A trace drive uses Uxx+Uyy. Its purpose is to check specificity to the choice of pattern. It is not a genuine isotropic expansion because every edit preserves volume. A random drive substitutes a random sign. Multiply the choice by the cosine of the relative layer index in units of one six-layer cycle. In the spatially modulated test multiply also by the cosine of mean Z at the four corners. A positive physical sign retains the maximizing diagonal as independently checked from the edge sets. See [sign convention](CONVENTION.md).

## What the detectors receive

[The reader](reader.py) loads opaque file names, directions, probe mask, layer labels and simplex vertex lists. It never reads key.json or receives selected disks. The inputs.json manifest contains hashes only. [The scorer](score.py) opens the key after saving anonymous outputs. The filenames are pseudorandomly permuted within each checkpoint. This procedural separation protects against direct sign leakage, though the files are accessible and this is not independent experimental blinding.

For the spatial readout, every unit regular tetrahedron contributes the same multiple of the sum of squared scalar differences on its six edges. Assemble the positive stiffness matrix by counting these contributions, then eliminate all vertices except the fixed probes by solving the discrete Dirichlet problem. The net work of the resulting two loads gives a symmetric two-by-two matrix. Extract its two anisotropies and trace. A separate positive control gives each edge unit weight irrespective of multiplicity. This control is close to the extension used by the source. The external response is a static numerical probe of the edited geometry.

For the magnetic readout, use the [earlier deficit prescription](../FIXED_REPORT.md). On each side of the same spatial tetrahedron use the positive time normal and longitudinal Z gradient, orthonormalize X,Y in the remaining plane by polar decomposition, and recompute the oriented bivectors in those axes. Use all incident four-dimensional pieces to obtain deficits on mixed triangles. Every such triangle belongs to a single slab. Spatial triangles have identically zero magnetic projection in these frames. Only the future (4,1) and past (1,4) contributions are used as observation sites. Their spatial volume weights within a layer are equal. Frames are local, and there is no assertion of a coherent global tensor harmonic. Replacing all mixed deficits by one radian preserves the incidence information, providing a check against reading combinatorics alone.

## Files and replay

[Plan](PLAN.md) · [Scoring](SCORE.md) · [One-copy protocol](SINGLE.md) · [Intrinsic check](REALIZED.md)

In a separate copy of this directory with the same relative parent directories and the original verified 32k snapshot archive available, run Python with -B on create.py, reader.py, independent.py, score.py, identify.py and realized.py in that order. follow.py waits for each snapshot group before invoking the reader when construction is still active. Preserve existing output directories. The native DLL and resource guard come from the earlier projects. Each copy folder holds the anonymous webs, reference, marks, source hash, answers, edge census and detector outputs. Replaying analysis alone uses the saved anonymous measurements. No production binaries, manuscript or scoring protocols are modified.
