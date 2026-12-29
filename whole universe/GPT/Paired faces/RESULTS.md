# Spatial face pairing and the internal boundary sum

**The same angular weight passed the short neck screen once every spatial triangle had two owners.** The sampler stayed in the class of clock geometry where it began. These results describe finite runs with restricted exploration. There is no measurement here of a large-volume phase, a de Sitter profile, or an effective running coupling.

## What was resolved on paper

G.6 of the full paper (lines 6430–6440) takes the surviving record algebra as input. A decoherent refinement mapped to one retained record has its joint probabilities added. Conditioning on a specified record changes the question asked of those histories. It does not drive the earlier dynamics. Interfering histories require the history Gram rule before probabilities can be assigned.

For the Euclidean geometry question, Q.11b (lines 20247–20273) gives the relevant sewing rule explicitly. With exterior data x,y, internal geometry i and symmetry order C(i), the two-step kernel is

    T₂(y,x) = Σᵢ C(i) T(y,i) T(i,x).

The same i must appear on both sides. A resolved record can restrict that sum. Retaining an interface as a state variable postpones the sum. Summing it when it becomes internal gives precisely the same answer as summing immediately. An arbitrary fixed interface held forever computes a conditional quantity. If a refinement on the interface is allowed, discarding it from the sum because it is no longer observed is an error.

For the example in BLOCKING_THE_ANGULAR_WEIGHT.md, b = 2 and the single refinement activity is z. Keeping the unrefined interfaces fixed gives (1+z)^(3M−2A). Summing their allowed refinements once multiplies this by (1+z)^(4A), so the complete restricted sum is (1+z)^(3M+2A). The corresponding contribution to Δ is −2 ln(1+z). At fixed extra count j the same identity follows from the binomial convolution over how many refinements fall on the interface. Thus the previous positive and negative answers describe different restrictions. The mere choice of when to forget data cannot flip a physical flow. The full library of refinements and the blocking map remain unspecified. No counterterm or new value of Δ was inferred or used.

## Computational question

Use the identification in section 24.1 (line 2617) that every spatial triangle carries one shared label, with two spatial tetrahedra incident on it. Applying this identification to **all** spatial tetrahedra in an unsliced history is an explicit extension. In the existing cone-valid six-type catalogue the identity d(f) = 2 + b(f) holds, where b(f) counts incident simplices with their only time edge opposite triangle f. See Capacity incidence/FINDING.md. The added test rejects a state containing any such simplex (K11). No new clock or density condition, label energy, rotation or neck price was added. All results use one channel per hinge and equal edge lengths. The α = 7 campaign is unrelated to this implementation and was left untouched.

The gate is applied to proposed final states through testweight before commit. Illegal proposals become self-loops. All forward and reverse proposal probabilities remain unchanged on retained states, preserving their previous detailed balance ratios. The original control and the paired run have byte-identical initial meshes and winding records. With the gate disabled, a 60-sweep replay reproduced the previous CSV, geometry counters and packed trajectory byte for byte. The enabled smoke test rejected 136 proposals.

## Matched experiment

See PLAN.md for the pre-run choices. Target 1,024, winding period ten, 6,000 sweeps per chain, 1,024 attempts per sweep. The linear volume coefficient is 0.8 and the quadratic coefficient 0.02. Each run records the signed geometry every 20 sweeps. The late window contains the last 150 consecutive saved checkpoints. Cuts remove all spatial boundaries of missing 4-simplices. The largest component is measured as a fraction of total pieces after cutting. One cut on a periodic space can leave it connected.

![Measured largest share](comparison.png)

| Start and weight | Previous late mean | Paired late mean | Paired endpoint | Mean necks after pairing | Mean dual distance |
|---|---:|---:|---:|---:|---:|
| Thin, full | 9.4% | 95.5% | 100.0% | 1.14 | 11.64 |
| Spread, full | 33.7% | 98.8% | 94.4% | 0.67 | 10.88 |
| Thin, counting | 70.5% | 99.6% | 97.3% | 1.12 | 10.89 |
| Spread, counting | 98.0% | 100.0% | 100.0% | 0.00 | 11.37 |

Baseline is Counting control replicate 1 with matching seeds and volume restraint. For the full weight, matching by exact count with the smaller frequency in each common N₄ stratum gives 9.45% → 95.44% for thin and 33.52% → 98.83% for spread. Restricting to exactly 1,024 pieces gives 10.0% → 97.2% and 30.1% → 98.0%. The data are autocorrelated. These percentages are descriptive. Every one of the four paired histories cleared the 50% gate at endpoint and late mean. The full-weight late busiest-vertex fractions were 14.5% and 13.7%. A compact or crowded geometry remains possible.

## What stopped the production test

The four standard starts made 24,576,000 proposals and accepted 420,620 changes. The two additional contact controls made 12,288,000 proposals and accepted 211,368 changes. The code monitored every accepted update for changing between zero and nonzero neutral-vertex simplex counts, equivalent to whether any triangle has nonzero signed circulation in this catalogue. **No crossing occurred in either direction.** Even the time-arrow block proposal accepted zero times. K11 remained absent in all 3,606 logged geometries including starts. All six endpoints independently passed signed wall, cone, winding and exact two-owner checks. Both cut programs agreed at every endpoint.

The additional input identifies one pair of corresponding vertices in adjacent levels of an eleven-level product. The resulting shortest winding has length ten. A single vertex then has two disjoint spatial links. Its 216 pieces include 8 K13 and 4 K22 simplices. It passes the paired-face condition but has no unit clock. After 6,000 sweeps the two chains from this input still had the same shared vertex and 11 spatial components by face adjacency. Their late largest shares were 94.5% counting and 100% full. The ordinary paired endpoints had 10 spatial components and no such contacts. This is evidence of a sampling limitation. It cannot establish that a clock emerges dynamically or that the equilibrium distribution is concentrated on either side.

**A concrete bridge for the next build.** The two witness files in bridge.py provide a common signed boundary of 23 tetrahedra, identical exterior, winding period ten and two owners per spatial face. The layered filling gives 200 simplices and 50 vertices overall. Its alternative gives 196 and 49 with a single shared vertex. The seam permutes three vertices cyclically so the shortest winding remains ten in both cases. The even permutation is a rotation of the simplex boundary and preserves the product topology. Both pass the independent checker. This construction is a legality test, not a sampled transition. A reversible proposal must count both possible sites and distinct resolutions, pass a round-trip ratio test and demonstrate actual crossings before a long run. If the ontology forbids such contacts independently, the intended domain would instead be the genuine spatial-manifold sector, which already forces layering under the cone rules.

## Replay and files

Read paired.csv, joined.csv, match.csv and the two *_points.csv files for results. The column largest is the cut statistic and share is busiest-vertex fraction. The last three columns of each .times file are cumulative K11 rejections at the gate, exits from the layered sector and returns. The .geom files contain the original action checks and six type counts. The .bin format is the one in Counting control. Use the adjacent dependencies in the archive and a fresh sibling directory with the Python scripts. Use Python with NumPy, SciPy, Clarabel, Matplotlib and the earlier Zig toolchain. Preserve existing outputs.

    python -B build.py path/to/zig.exe
    python -B test.py test
    python -B test.py screen
    python -B read.py
    python -B test.py pinched
    python -B read.py joined
    python -B bridge.py
    python -B match.py
    python -B compare.py

No baseline, locked run or manuscript was changed.
