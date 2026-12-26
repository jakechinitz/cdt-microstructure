# A test of the entire spacetime

25 December 2026 · Experimental addition to Sol and Fable

The original [joint sweep](README.md) matches a Euclidean de Sitter volume curve surprisingly well. **The periodic version fails a scalar test on the whole geometry.** Closing the two ends with geometric caps and summing over the duration resolves that particular failure. The model still requires a large total four-volume as input. These are results on a restricted family of Euclidean histories, without any changes to the published papers.

![Volume, duration and scalar tests](Capped.png)

[Interactive capped histories](Capped.html) · [Four-port conservation and reversibility](FOUR_PORT.md) · [Independent tests of Claude's model](CLAUDE_CHECK.md) · [Technical details and reproduction](CAP_METHODS.md)

## What went wrong with periodic time

The older experiment placed a large region in a periodic history. Small slices outside that region contain almost no volume. They can nevertheless support a very slow oscillation. I used the metric of the actual four-dimensional pieces to compute the response of a scalar whose value can change from slice to slice.

In sequence D at L=128, slabs below 1% of the peak contained about **0.10% of the volume and over 99.99% of the first mode's squared amplitude**. On a round four-sphere the first nonconstant dimensionless scalar eigenvalue is 4. The projected mean was 1.16. The largest among 30 paths was 1.59. Since restricting the trial functions puts an upper bound on the true first eigenvalue, allowing more functions cannot repair this discrepancy in those geometries. See [periodic evaluations](time_probe.csv).

This is more informative than simply excluding the narrow region from an otherwise good plot. The large region by itself performed reasonably well with reflecting ends, but choosing the region would change the test.

## A new boundary rule

Close the two smallest three-spheres with flat four-dimensional balls. Allow any number of intermediate slices, including returns to minimum size. Use the same geometry, suppression of integrated bend, direction sequences and measure inside the history. Each ordered duration is counted once. The simulation can insert and remove whole ticks. No smooth curve, preferred peak time, fitted radius or prescribed duration enters the update.

This chooses the four-sphere topology by construction. It continues to assume a nested convex family of three-spheres and a positive effective curvature cost. The underlying directions are fixed within each run. Growth and removal occur along that sequence. The original tetrahedral inversion maps, a sum over all shape rearrangements, matter and a quantum real-time clock are absent.

## What emerged

The powers below are descriptive log-log slopes against measured geometric four-volume. A to C cover four totals, D covers five and E covers four. E uses a previously unexamined direction sequence and a four-times-narrower relative volume window. The profile error is at the largest size in each row.

| Sequence | Width | Peak height | Duration | Relative fluctuation | Mean profile error |
|---|---:|---:|---:|---:|---:|
| A | 0.252 | 0.748 | 0.250 | −0.254 | 2.07% |
| B | 0.244 | 0.756 | 0.245 | −0.244 | 2.06% |
| C | 0.240 | 0.760 | 0.245 | −0.228 | 1.55% |
| D | 0.244 | 0.756 | 0.244 | −0.241 | 1.76% |
| E | 0.248 | 0.750 | 0.247 | −0.251 | 1.80% |
| Round scaling | 0.250 | 0.750 | 0.250 | | |

The holding condition is a Gaussian window on total volume. The loose window reached 93.6% of target at D's largest size. E reached 99.61%. The midpoint between the two ends fixes the time origin in analysis. The radius comes only from the measured total. No minimum slice was subtracted. All retained paths in the main series had a single connected region above 10% of their maximum slice volume. Displaying a result for the full history still leaves room for appreciable departure from a sphere near the ends.

### Independent checks at E, L = 128

| Quantity | Observed | Round prediction |
|---|---:|---:|
| Four-volume, model units | 123,176,558 | Used to set R |
| Duration between caps, ticks | 149.98 | 146.12 |
| Integrated bend divided by round value | 1.023 | 1 |
| First three radial trial values, multiplied by R² | 3.96, 10.18, 17.95 | 4, 10, 18 |
| Four spatial coordinate trial values, multiplied by R² | 3.58, 3.85, 4.30, 4.56 | 4 each |

The average spatial result, 4.07, hides a **9.4% directional spread**. These values come from restricted Rayleigh problems on 30 sampled paths. A successful upper-bound check cannot certify the full spectrum. Four times finer time interpolation changed the first radial value by less than 0.001 on average in the largest E refinement check. This leaves directional variation and unrestricted fluctuations as substantial open problems. The scalar probes do not measure tensor gravitational waves.

The first E sample had a worst split R-hat of 1.078 at L=96. I extended the two largest settings by another 160,000 sweeps per start. The worst of five diagnostics there fell to 1.011. In the new samples the profile errors were 1.14% and 1.71%. The table above preserves the original comparison. Spectral tests were on the original samples. All chains are correlated and the test covers very few independent geometries.

[Main data](cap_summary.csv) · [Fifth sequence](cap_holdout.csv) · [Longer chains](cap_long.csv) · [Temporal refinement](refinement.csv) · [Mode samples](cap_holdout_modes.csv)

### Does the model choose a large universe?

**No.** I removed the total-volume constraint and evaluated the entire sum over durations by matrix inversion on the same finite tables. For A through D the mean duration is 1.35–1.40 ticks. Between 86.5% and 87.8% of weighted histories never leave the smallest level. Under four in a million reach level ten. Level counts generating directions, not individual tetrahedra.

Doubling the weight per tick or halving it has a modest effect on the large conditioned profile. At D, L=96, the duration divided by πR moved from 1.012 to 1.069 across that change. The absolute normalization matters sharply for the unconstrained ensemble. At a finite critical factor the duration sum diverges. The [exact calculation](no_budget.csv) is a reason to keep the claim conditional.

## Independent spatial checks

I also tested the actual four-neighbour tetrahedra in spatial slices of the [bit construction](BRIDGE.md). At 37 questions the mean central slice contained 1.56 million linked tetrahedra. Estimating angular positions from 48 distance landmarks predicted unseen graph distances with an RMS error of 3.11% of the inferred diameter. An ordered control had 5.21% error. The analogous periodic spatial family reached 2.61% at 685,440 tetrahedra.

A dimension from the slope of cell count against mean travel distance was 3.34 for the bit slices and 3.21 for the other family across five sizes. Neither test establishes convergence to exactly three. At 19 questions on one full graph of 166,752 tetrahedra the ratio between the mean second and first scalar multiplets was 2.652 versus 2.667, with 9.3% spread inside the first quartet. Larger spectral tests used grouped cells. [Distances](signal_paths.csv) · [Waves](signal_waves.csv)

## Why the directions split

Allowing the four spatial patterns to change and mix over time barely lowered the four trial values. On [six large E paths](mixed.csv) their means were 3.57, 3.84, 4.29 and 4.54. The lowest was below 3.60 on all six paths. The unrestricted first eigenvalue is therefore at least 10% below the round target on these samples, subject to numerical accuracy. This is a genuine limitation of the geometry, even with a close volume curve.

The direction list predicted that split. The quadrupole of the segment directions present at the peak closely matched the anisotropy of the spatial trial matrices across all 21 original settings. I tried an explicit control using a randomly rotated orthonormal basis for each group of four potential additions. The simulation still allows a single segment to enter or leave and partial groups to exist. A complete group has no quadratic directional preference. This is **an extra isotropy assumption**. The number four here refers to ambient coordinates and has no established link to the microscopic port count.

| At L=80 | Spatial spread | Duration / πR | Profile error | Third radial value, target 18 |
|---|---:|---:|---:|---:|
| Independent A | 7.91% | 1.026 | 2.07% | 17.58 |
| Independent B | 12.53% | 1.032 | 2.06% | 17.63 |
| Independent C | 6.69% | 1.044 | 1.55% | 17.25 |
| Balanced F | 0.40% | 1.055 | 1.76% | 16.94 |
| Balanced G | 0.46% | 1.054 | 1.64% | 17.04 |

With mixed spatial and temporal trial functions, the four lowest spatial values averaged 4.05–4.10 across the axes on F and 4.01–4.06 on G. The next four averaged 9.85–9.94 and 10.00–10.08 respectively, against 10. The largest difference in the spatial directions largely disappears, but the radial values and duration still have finite discrepancies. These checks cover only six paths per setting in the mixed space. [Direction diagnostic](direction_check.csv) · [F](frame_6.csv) · [G](frame_7.csv) · [Mixed F](mixed_6.csv) · [Mixed G](mixed_7.csv).

## Conclusions

The most convincing progress is that removing the imposed duration and using simple geometric ends gave a close radial response, duration and absolute volume curve together. The full periodic model had failed the response test. The inference concerns the shape of a large conditioned spacetime. It does not derive why a large spacetime exists, why the effective sign is selected, or which quantum histories a complete vertex permits. The balancing control locates a source of the spatial discrepancy. Whether the model's own dynamics can select such balanced directions remains open.
