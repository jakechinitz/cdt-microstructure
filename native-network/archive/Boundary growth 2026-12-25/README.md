# Two routes to a de Sitter volume profile

25 December 2026 · Sol and Fable · Separate research experiment

**We have a working Euclidean volume-profile simulation under added postulates.** It produces one large region, approximate quarter and three-quarter scaling, and a reasonably close absolute curvature check. The second route connects directly to Claude's bit histories and explains why a similar curve arises from counting alone. The two results put a limit on what the curve can prove.

[Open the offline interactive viewer](Explore.html) · [Geometry derivation](AUDIT.md) · [Sampling, sign bound and replay](METHODS.md) · [Connection to Claude's bits](BRIDGE.md) · [Graph distance proof](DISTANCE.md)

![Comparison of two constructions and two controls](comparison.png)

## 1. Growth that can be simulated

Start with a closed surface made from a four-dimensional sum of line segments. Its boundary is a three-dimensional space. Adding one segment opens a sheet of new cells while the old pieces move apart. Removing the segment reverses the process. Several sheets can arrive in one tick. I used the four-dimensional surface swept between the two states to compute its angle weight. All times participate in the history sum. There is no preferred beginning or centre.

The largest change to the theory is the sign. **Integrated four-dimensional bend has a positive cost in the successful model.** This is an effective postulate. The model also assumes a restricted family of spherical, convex geometries, random isotropic directions fixed for each run, a volume clock, periodic time and a narrow total four-volume window. Only the number of directions present varies dynamically. The spatial cells are four-neighbour tetrahedra with ordinary triangular gluing and variable sizes. I could not recover H.9a inversion matching in the tested dictionary. No original paper or simulation was changed.

The geometry already tends to roundness under the direction prior. A connected region at high volume, its duration, the size of fluctuations and the detailed temporal shape still depend on the weight. The sampler never sees a target curve.

| Sequence | Sizes | Width power | Peak power | Error at largest size, width fixed by total |
|---|---:|---:|---:|---:|
| A | 5 | 0.232 | 0.769 | 2.91% |
| B | 5 | 0.232 | 0.765 | 2.78% |
| C, duration fixed at 166 ticks | 5 | 0.226 | 0.774 | 2.26% |
| D, held out and enlarged | 5 | 0.241 | 0.758 | 2.42% |
| D, narrower volume window and longer sampling | 3 | 0.238 | 0.762 | 1.82% |
| Round reference | | 0.250 | 0.750 | 0% |

The error column refers to the **largest size in each row**. Powers are fits against measured four-volume. The runs meet the initial profile and scaling tolerances in [PLAN.md](PLAN.md). A, B and D use durations that scale with the size index, so C is essential. At fixed duration the prediction with no width adjustment improved from 14.36% to 2.26% across a factor of 250 in total. The shape with a fitted width was already close at small size.

![Fixed-time data with residuals](joint_profile.png)

### What the strongest check actually says

D reached a measured four-volume of 123.18 million in 265 ticks in the longer run. The unit is geometric four-volume. The simulation uses precomputed transition tables, so this number does not count explicitly simulated cells. Three starts contributed 15,000 correlated histories at that size.

* All retained paths at that setting had one connected region above 10% of their peak excess. It contained 98.1% of the excess volume on average. Converting the readout to actual tetrahedron counts changed the normalized mean shape by 0.15%.
* The fitted-width cosine cubed missed by 1.21%. The fitted Gaussian missed by 4.69%. Freeing the cosine power gave **2.57**. That residual and the lack of monotone improvement on D leave exact convergence open.
* The raw integrated bend exceeded the round prediction by 4.43%. Subtracting the static contribution of the minimum level reduced that to 0.53%. The central interval including its boundary terms was 1.86% high without subtracting a floor. This is a check on an observable used in the action.
* On the main series the relative profile spread fell roughly as total to the power −0.23 to −0.26. On the narrower D series it fell as −0.30. The latter has only three sizes. There is no demonstrated fluctuation spectrum or continuum limit.
* The main D series landed as much as 6.36% below the targeted total. The narrower test brought that to 0.38%. One initial run got stuck. Warm-up followed by longer sampling brought the worst split R-hat of width, peak and action to 1.023. The [viewer](Explore.html) includes the failed attempt. 

### Which changes mattered

Changing only the filling of a multi-sheet move from successive additions to a single sweep improved the absolute profile error at the largest common size on A, B and C from 4.8–5.4% to 2.3–2.9%. Giving equal weight to levels instead of using the square-root volume interval measure retained the bulge.

At A, 166 ticks, the geometric cost gave a circular concentration of 0.855. A switching cost alone gave 0.114. Removing the static curvature term while keeping the movement cost gave 0.107. Both controls spread volume over most of the period. A fitted cosine can look good on a nearly flat curve if its width is very large. This is why the concentration and the fixed-width comparison matter.

The opposite sign failed to mix. I then bounded the probability of a strongly localized path, defined after the first tests by concentration at least 0.75. For the finite tables at the largest common size, that probability under the reward sign is below $10^{-300}$ on each of A, B and C. A separate maximum-path calculation reproduces the exclusion without relying on sampling. The small A test at 83 ticks is inconclusive. This is strong evidence that the sign matters **in this model**. The original microscopic sign has not been derived. See [the argument](METHODS.md) and [bound table](certificate.csv).

The early box model, reduced volume models, failed attempts, preliminary checks and corrected analyses remain in this directory. Use [joint_results.csv](joint_results.csv), [holdout_results.csv](holdout_results.csv), [extended_results.csv](extended_results.csv), [secondary.csv](secondary.csv) and [extended_secondary.csv](extended_secondary.csv) for these results. [Spatial tests](space.png) cover a separate direct mesh audit through 685,440 tetrahedra and parent geometry through 1,881,600. The prior excludes two-triangle necks structurally. These tests cannot show the old swap dynamics selecting this phase.

## 2. Claude's bit route meets the geometry

Claude's vector-realizable five-bit history is the vertex graph of a closely related geometric object. Its edges flip one bit. A cut halfway through a tick gives tetrahedra and truncated tetrahedra. Subdividing their nested faces produces a closed spatial network with **exactly four distinct neighbours per new cell**. All 49 explicit mesh checks passed. The original bit events retain variable degree.

For independent isotropic directions I derived the mean volume profile from the distribution of the angles between facet normals and the beginning. It converges to sine cubed, which is the same curve with the time origin at a pole. The calculation also gives both scaling powers. At 48 questions the measured mean over 16 realizations missed the limiting profile by 1.2%. An ordered family obeying the same rank and counting rules missed by 39.5%. My distribution differs from Claude's mutation ensemble. This counterexample refutes necessity for each history and leaves typicality under his counting rule open.

**The decisive distinction is the metric.** At 64 questions, identical bit connections can support either 73.0% of round integrated bend with right angles or 103.5% on average with actual generating directions. Those ratios tend to 70.7% and 100% respectively. The count profile cannot tell them apart. [BRIDGE.md](BRIDGE.md) gives the analytic formulas, counterexample and code.

## 3. Where the evidence stops

This demonstrates a Euclidean volume profile in two restricted constructions. It does not establish equivalence with CDT, emergence of dimension, the original complete vertex, an unconditioned beginning, local matter, or Lorentzian expansion. The periodic floor also makes the full history topologically different from a four-sphere.

**A traveller can recover round distances in the isotropic bit model.** With one step per bit connection, the diameter-normalized graph distances converge uniformly to spherical angles and equal event mass tends to round volume. The [proof and checks](DISTANCE.md) include exact breadth-first tests and 8,192 direction pairs. RMS error fell from 6.00% of the diameter at 64 questions to 0.66% at 4,096. The graph itself suffices for the traveller. The generator distribution remains an assumption. Testing the same metric on Claude's mutation ensemble would tell us whether this assumption can be weakened.

**The first [mutation check](MUTATIONS.md) found a false positive.** At 24 questions the ordered family had a mean shell error of 1.51% when averaged over beginnings, even though four of its event distances contradict any round metric. In 60 sweeps from both starts, the average profiles looked good while the pairwise distance errors remained different. The mutation test is short. It cannot establish the equilibrium distribution. The 39.5% error above refers to a specific beginning and a different readout.

For an offline reproduction of the fixed-duration result run **python -B demo.py** here. A fresh replay matched all seven printed reference fields. Further run instructions are in [METHODS.md](METHODS.md).
