# A reversible route between time circumferences

26 December 2026. The corrected sampler now changes a quantity that stayed fixed in all 48 earlier snapshots. The unrestricted chains still depend on their starts. Hold off on a de Sitter inference.

## Construction

Pick a uniformly random corner of a uniformly random 4-simplex. Call the vertex x. Toss a fair coin for splitting or merging. The trial probability is 1/12 per proposal in these runs, a computational choice. The other 11/12 use the existing step(). Every rejected proposal holds the state. The causal test, allowed piece types, topology and weight are unchanged. K₀ = ln 4, K₄ = 0.8 and EPS = 0.0005 as in the last screen.

For a split, classify each incident simplex by arrows at x. Group incoming on the past side, outgoing on the future side. Place all neutral ones on one side selected by another fair coin. Require all separating tetrahedral walls through x to be entirely spacelike and the opposite triangles to form a single triangulated 2-sphere. This is a cut in the 3-sphere link of x. Retain x on the past side, substitute y on the future side and insert one simplex (x,y,a,b,c) for every cut triangle (a,b,c). Give x→y the only time arrow in each new simplex. Every shared spoke stays spacelike. These are the already allowed K11 pieces. This replaces one ball with a ball. Check all changed causal neighbourhoods using the old rules.

For the inverse, require y to be the only future neighbour of x and x to be the only past neighbour of y. Require the link intersection to equal the link of the edge, the cut to be the same spacelike sphere and the neutral assignments to agree with the forward rule. Contract the edge, keeping x. The construction starts with a combinatorial manifold and preserves it. The new move caps the larger patch at 240 pieces in both directions. The source preparation enlarges rollback storage to the worst-case bound of 2,400 edges. This cap and the joint neutral assignment restrict proposals.

### Why the odds work

Let n and n′ be the number of pieces, h and h′ their incidences at the retained x, and c the probability of the required assignment (one without neutrals, one half otherwise). The reverse partner y is unique. Free vertex ID factors cancel against injective labelling counts for the existing W/|Aut| measure. The raw split ratio is

    A = (W′/W) (h′/h) (n/n′) / c
    ln(W′/W) = ln(4) − 0.8(n′−n) − 0.0005[(n′−target)²−(n−target)²].

Accept with min(1,A). Use 1/A for the inverse before clipping. The ratio describes proposals on marked routes. No count of legal moves is used to rescale the clock. Multiple accepted steps can collectively change the period. The sampler never selects an intended period.

## Checks

- The seed with 80 pieces and shortest winding 4 goes to 100 pieces with winding 5 in five splits. Both neutral choices work. The reverse restores every signed simplex. control.py independently recomputes the probabilities and checks all intermediate geometries.
- audit.c tested both branch attempts at each eligible vertex, including repeated outcomes where the branch is immaterial, and direct inverse proposals on 12 rough snapshots. The 2,570 successful forced splits and 65 direct merges all reversed exactly. Largest raw ratio product error was below 5 × 10⁻¹⁶. This tests the move separately from equilibrium sampling.
- All 90 samples of the unforced experiments passed the Python causal and incidence checks. No starts were discarded. The shortest loop is measured in the two-sheet cover using the unique nonzero mod-two class. The arrow-only measurement uses directed timelike edges. These lengths need not agree. Neither gives a calibrated cosmological clock.

## Unforced runs

Three fresh starts at each of two targets ran 2,000 sweeps. Three old endpoints at 512 had already run 14,000 sweeps with the previous kernel. They continued for another 4,000 with the new one. This totals 21,504,000 attempted proposals including the original moves. Of the added move type, 18,760 splits and 18,391 merges succeeded. The 1/12 mixture replaces some old attempts. The comparisons use equal attempt budgets for the fresh runs.

| Target | Start | Shortest odd loop, start → end | Final directed loop | Mean pieces | Busiest share | Mean dual distance |
|---:|---|---|---:|---:|---:|---:|
|512|Spread|4 → 4|4|638|20.5%|6.73|
|512|Small 3|3 → 8|10|605|18.3%|16.26|
|512|Small 6|6 → 13|13|649|13.3%|21.47|
|512|Old spread|4 → 4|4|609|24.1%|6.67|
|512|Old 3|3 → 3|3|620|27.1%|6.72|
|512|Old 6|6 → 8|8|615|18.0%|11.15|
|2048|Spread|8 → 8|8|2,371|6.8%|10.96|
|2048|Small 3|3 → 5|5|2,097|13.2%|11.27|
|2048|Small 6|6 → 8|8|2,084|10.8%|16.14|

Means use the second half at 20-sweep intervals. The short-loop changes go both ways in the samples. The length for the fresh 512 small-3 chain, for example, went through 7, 6, 6, 7, 9, 8, 7, 7, 7 and 8. In the fresh 2,048 spread run only 10 splits and 12 merges succeeded. The matching small-6 run had 3,557 and 3,460. Split rank R-hat for mean distance was 2.56 at 512, 1.87 on the continued runs and 1.94 at 2,048. All exceed 1.10. Shape and point density remain sensitive to initial conditions. A drop in the fraction at one vertex can accompany a long, thin geometry.

## Can the remaining stuck webs move?

Yes for the three continued endpoints tested. bridge.py searches for a set of vertices meeting shortest loops by using representatives of the winding parity class. The result is a witness, with no claim of minimality. retrace.c executes the chosen paths through the actual proposal implementation with acceptance forced. retrace.py independently checks every saved frame, the reverse and the period. These paths are excluded from the unforced data.

| Endpoint | Odd loop | Splits | Added pieces | W′/W before symmetry and proposals |
|---|---|---:|---:|---:|
|Old spread|4 → 5 → 4|8|64|2.93 × 10⁻²²|
|Old 3|3 → 4 → 3|1|6|0.0186|
|Old 6|8 → 9 → 8|2|12|0.000289|

### Returning all the volume

balanced.py took the three routes and restored the initial piece counts by 32, 3 and 6 separate 4→2 flips, respectively. Each new endpoint retained the longer loop, passed the causal check and could be reversed along the recorded path. This removes the linear volume price and quadratic restraint exactly. The residual bare weight ratio is 4 raised to the number of splits.

The reverse choices matter. Consider a path proposal with the counts chosen before the state-dependent choices, equally likely forward and reversed schedules, the same corner-based split rule, and uniform draws among piece-compatible signed flips of the specified type. Outside the allowed support or on a failed causal check, reject the path. The inverse uses the opposite order. For each down flip the reverse/forward proposal factor is the number of down choices before the flip divided by the number of signed up choices afterwards. The total path ratio includes all these factors and the split proposal factors. This calculation evaluates example paths under that hypothetical kernel. The targeted search that found them is not used to sample.

For the old spread route the log weight gain is +11.09, the split proposal contribution is +2.25 and the flip proposal contribution is −83.99. The conditional acceptance is about 2.07 × 10⁻³¹. For the old 3 and old 6 examples it is 0.00841 and 0.0000525. These numbers exclude the chance of drawing the particular routes. Blind volume compensation performs poorly here. Other paths and proposals could have different odds.

## Decision and reproduction

The exact obstruction to the old single moves has a constructive escape. Slow sampling remains the limiting issue. The next useful comparison is a proposal that redistributes pieces inside the changed neighbourhood, with its reverse choices counted there. A practical success must repeatedly move a mature spread web, in both directions, and produce agreement between starts at the unchanged weight.

Run from a fresh source directory with the sibling folders preserved. The archived generated C includes can be used directly. prepare.py creates them once if absent. Python uses NumPy and SciPy. The tests used Zig cc on Windows. Keep the archived outputs separate from reruns.

~~~text
zig cc -O3 test.c -o test.exe
zig cc -O3 -march=native run.c -o run.exe
zig cc -O3 -march=native audit.c -o audit.exe
zig cc -O3 retrace.c -o retrace.exe
python -B control.py
python -B launch_tent.py 512 2000 12
python -B launch_tent.py 2048 2000 12
python -B restart.py
python -B compare.py
python -B bridge.py
python -B retrace.py
python -B balanced.py
~~~

For each snapshot listed in audited.csv invoke audit.exe with its filename and the corresponding numerical target. Columns are file, pieces, vertices, successful forced split branch attempts, those with neutrals, successful direct merges, maximum reciprocity error and split probability per tent attempt. screen.csv records all sampled periods. The full 20-sweep series and move logs are alongside it.
