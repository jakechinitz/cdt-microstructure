# Supplement to the paired 64k reading

31 December 2026. Added during settling after the archived OP₂ study. The frozen 64k marks, code and verdict are unchanged. The new measure is descriptive. Use [Ambjørn et al. (2017), equations 4–5](https://arxiv.org/pdf/1704.04373#page=6) exactly as in [the archived comparison](REPORT.md).

Take the global maximum of the per-layer highest vertex orders. Subtract the average of the two adjacent layer maxima, wrapping around the time circle and using the first maximum in the event of ties. Show the mean raw difference and mean 100 × OP₂/N₄₁, with actual volume in each frame. No phase cutoff. Calculate these from profiles at every 200 sweeps, in disjoint 20k blocks, both 100k halves and all 200k. Retain the recorded L on its original windows. Blank fields indicate that the corresponding L or classification was unavailable from that record. Each 64k branch is paired with its original 32k parent. Compare the final measurement and separately the matched-age window of settling (300k, 500k]. Flag disagreements between L and OP₂. Time correlation, finite period and size dependence limit any inference about phases.

Run python -B op64.py check to exercise the parent readings and table layout. Final parent half normalized results are 2.6033% and 2.7171%. The full parent averages are 2.4925% and 2.7757%. Run python -B op64.py finish only after the locked report. It verifies the plan and profile hashes and writes OP64.csv and OP64.md beside this file. No simulation launches.

## Related H profile check

From the existing fit.json files in H coarse gravity, compare each centered 80-layer mean profile with A max(0, cos((t−i₀)/w))³ at t = 0,…,79 using the stored A, i₀ and w. Root mean squared residual divided by the observed mean profile peak gives 0.873%, 0.509%, 1.220% and 1.160% for H1 through H4. This direct calculation omits the small background. It describes a fit to averaged data. The archived [eligibility exclusions](../H%20coarse%20gravity/REPORT.md) remain in force. [Loll's review](https://arxiv.org/pdf/1905.08669#page=28) discusses why a de Sitter-like volume profile can also occur in the bifurcation phase.
