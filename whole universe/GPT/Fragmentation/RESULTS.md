# Do narrow necks divide the slice-free web?
26 December 2026 | S³ × S¹, period 10 | Short screen

**Zero of three settings kept half the pieces together from both starts.** The equal-length spread start is the most useful case. It began with no necks, developed 58, and ended with only 188 of 1,156 pieces in the largest part after cutting. The web itself remained connected. The clock-free cut measures bottlenecks. It cannot establish separate universes, equilibrium, or a de Sitter profile.

![Largest connected part at each saved checkpoint](paths.png)

Elapsed time is computer time. The lines represent sampler progress. A dip does not mean a universe shrank over physical time.

## New runs

PLAN.md fixes the list, counting convention and pass mark before sampling. Each row used about 60 seconds. The volume target 1,024 is soft. N₄ counts simplices, N₀ counts vertices, V measures rotated four-volume in regular simplex units. The primary share divides the largest piece count by N₄. The V column of shares uses the largest volume instead.

| α | Start | Sweeps | N₄ | V | N₀ | Necks | Parts | Largest by count | Largest by V | Matched sweeps share | Late mean by count |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|0.8|Thin|5860|1492|1216|207|18|18|21.8%|21.6%|21.8%|19.9%|
|0.8|Spread|6550|1700|1294|118|0|1|100%|100%|100%|100%|
|1|Thin|3650|1092|1092|221|62|62|9.0%|9.0%|7.7%|9.4%|
|1|Spread|5250|1156|1156|225|58|58|16.3%|16.3%|22.1%|28.8%|
|1.2|Thin|3050|1034|1103|216|76|76|9.1%|9.0%|9.4%|7.7%|
|1.2|Spread|4970|1066|1134|216|54|54|15.6%|15.5%|56.2%|29.9%|

Matched sweeps use the last common 200-sweep checkpoint for each pair. Late means use saved checkpoints after half the final sweep count including the endpoint. The samples are correlated. No row estimates equilibrium. At 1.2 the spread start would have looked promising if stopped at 3,000 sweeps. At 0.8 the spread start accepted only 10 of 837,578 block attempts, with time-arrow mismatch just 0.0047 against 0.5261 for thin. The volume overshoots are substantial. There is no evidence here for an intact equilibrium phase at 0.8, or for the necessity of imposing slices.

### Measurement and independent checks

A shell consists of the five tetrahedral walls bounding an absent 4-simplex. The primary test keeps shells whose ten edges are all spacelike and removes the dual adjacencies across the union of those walls. Components are measured after all cuts. A single nonseparating cut can leave the web connected. Different shells can share walls or vertices. This statistic has no preferred clock but depends on the spacelike labels.

Claude's unmodified seg.py and an independent triangle lookup plus graph traversal agreed on N₄, necks, parts and largest count for all 34 archived webs and 156 new snapshots. All six new endpoints passed the incidence, arrow, local cone and period checks. Their full hinge sums including the volume terms and their volumes reproduced the sampler logs to within 2.75 × 10⁻⁹. See checked.csv, scan_report.csv, scan_all.csv and seg_run.txt.

**Overlap sensitivity.** For each endpoint I also took 200 random inclusion-maximal sets of mutually vertex-disjoint cuts. The ranges of the largest shares were 21.8–25.5% and 100% at 0.8, 23.1–35.9% and 16.6–28.7% at 1, and 13.5–31.9% and 18.2–36.6% at 1.2, thin then spread. Overlap affects severity. No sampled selection changed the verdict. These are choices of cuts on the same six webs, with no extra independent runs. See disjoint.csv.

**Are time labels enough to explain the effect?** On the unit spread trajectory the number of missing-simplex shells of any signature grew from 0 to 87. The connectivity itself changed. At the two unit endpoints I tested all three choices per edge on each shell's ten edges, holding every other edge and the mesh fixed. I pruned using the 180 oriented simplex patterns and checked global arrow consistency and causality. This leaves the graph winding period unchanged. Among 185 shells, 66 allowed only the spatial assignment. Each of the other 119 had precisely two legal assignments, one spatial and one other. In each pair the total spatial neck count changes by one at identical N₀, N₄ and weight. Of these 119, 54 were spatial in the saved endpoints. They overlap and are not independent variables. Cutting only the 34 and 32 individually forced spatial shells leaves largest shares of 13.6% thin and 16.3% spread. Joint changes beyond the marked edges can still remove such shells. See conditional.csv and shells.csv.

## Does the vertex reward explain the necks?

At unit ratio and equal N₄, an extra vertex multiplies the angular weight by four. A neck has no fixed price of its own. The equal-weight relabellings above already give 119 examples. I also counted a case in which the extra vertex and the extra neck really do coincide.

SLAB_PLAN.md fixes the local comparison. Keep the exterior of one 20-simplex interval of the ten-period thin seed fixed pointwise, including the two ends. Refill to 24 using one interior stellar subdivision of increment four, or two interior 2→4 flips. The seed already had ten spatial necks. Count final fillings once regardless of order. Old surviving edge signs stay fixed. All signs on new edges are tested. Check the whole web for causal consistency and period ten. No slice restriction is imposed on the extra point. With at most one new vertex there is no residual vertex symmetry fixing the exterior pointwise.

| Distinct legal fillings | N₄ | N₀ | Extra necks | Count | Each weighs | Combined |
|---|---:|---:|---:|---:|---:|---:|
| Interior edge subdivisions |204|51|1|2|4|8|
| Two flips |204|50|0|121|1|121|

Of five candidate edge subdivisions and twenty simplex subdivisions only the splits of (0,5) and (4,9) passed. The 204 ordered flip constructions reduce to 121 fillings. Counting only the 83 that replace disjoint pairs of original simplices still leaves the extra-neck group with 8/91. Full angular sums independently reproduce the factor four.

**The neck fraction rises from 2/123 (1.63%) to 8/129 (6.20%).** The count disadvantage here is 121/2 against a weight advantage of 4. This is exact for this specified family of fillings. It excludes other triangulations, changes of old arrows and the multiplicity of possible exteriors. It cannot estimate the global fraction in the Monte Carlo ensemble. The most useful causal control would hold N₄ fixed and compare the same converged ensemble with and without the vertex reward, from both starts. The current one-minute runs do not justify that inference.

## Earlier endpoints remeasured

Each entry gives necks / largest share, thin then spread. Full counts are in saved.csv and seg_saved.txt.

| Earlier screen | Thin | Spread |
|---|---:|---:|
|512|45 / 8.8%|51 / 7.8%|
|1,024|85 / 9.5%|71 / 14.0%|
|2,048|100 / 20.5%|0 / 100%|
|2,048 continued|95 / 8.6%|22 / 84.9%|
|2,048 wider buffers|78 / 17.5%|0 / 100%|
|Wider buffers continued|87 / 11.7%|0 / 100%|
|512, α 0.8|34 / 25.7%|1 / 100%|
|512, α 1|53 / 13.1%|48 / 11.8%|
|512, α 1.2|42 / 14.0%|47 / 12.4%|
|Claude 2,048|85 / 21.1%|0 / 100%|
|Claude 4,096|44 / 46.6%|0 / 100%|

The twelve archived concentration snapshots gave 31–54 necks and 7.7–19.1% in the largest part. They include earlier rotation work. The new scan has rotation off.

## Weight and assumptions

α is the squared time-edge magnitude relative to a spatial edge. After rotation the two squared lengths are α and 1. At all three settings the allowed timelike subgraphs are K₁₁, K₁₂, K₁₃, K₁₄, K₂₂ and K₂₃ with remaining vertices isolated. The earlier exact mask and cone checks are in Block size screen/lengths.py. Its Gram matrix calculation supplies angle.dat, with rows α, a₁, a₂, then pairs of d and v in that type order. For t time edges on a triangle the relative areas from the side lengths are

    a₀ = 1,   a₁ = √[α(4−α)/3],   a₂ = √[(4α−1)/3].
    α      a₀     a₁          a₂
    0.8    1      0.92376043  0.85634884
    1.0    1      1           1
    1.2    1      1.05830052  1.12546287

Only α = 1 keeps one integer channel for every hinge with this normalization. The other rows extend the weight to real areas for sensitivity. The paper's angular term in this convention is ln(2) Σ aₕ(1−Σθₕ/2π). Write dσ = Σ within σ of aₕ θσh/(2π), and vσ for the rotated volume ratio. For a closed triangulation of S³ × S¹, Euler and paired incidences give N₂ = 2N₀ + 2N₄. Therefore the sampled log weight including the inherited volume control is

    ln(4) N₀ + ln(2) Σ_t (a_t−1) N₂t
    + Σσ [ln(2)(2−dσ) − λ vσ] − 0.0005 (V−1024)²,
    V = Σσ vσ,   λ = 0.8 + ln(2)[2−5 arccos(1/4)/π].

At α = 1, dσ = 5 arccos(1/4)/π and vσ = 1. The linear volume term becomes −0.8 N₄. The inherited volume controls are simulation choices. The fixed-volume comparison cancels them exactly. The same block share 6/48, tent and suspended flip shares 4/48 each and ordinary share 34/48 were used throughout. No new sampling move was added.

## Files and replay

Use Python with NumPy, SciPy, Clarabel, SymPy and Matplotlib. From the archived Fragmentation directory run python -B crosscheck.py for saved-result assertions. Scripts write new outputs exclusively. For a rerun, copy the source files to a fresh sibling directory with the same relative dependencies and preserve all existing outputs. Use build.py with the path to Zig as its argument, then start.py. The wall-clock stop yields machine-dependent sweeps. For the recorded endpoints use the negative of the listed sweep count in place of 60 in each start.py command, with the same seeds and compiler. The two seeds are 862110 and 863101. The fixed-sweep replay targets the mesh, while elapsed times will differ.

Run segment.py for archived webs, screen_results.py for new checkpoints, sensitivity.py for the subset check, conditional.py for the recorded unit stems, shells.py for all signatures, slab.py for the local count, and paths.py for the figure. For a differently timed run substitute its two unit stems in conditional.py. crosscheck.py targets the archived counts. The local enumeration is independent of the sampler.
