# Retaining geometry across splits

26 December 2026 · Classical scalar test · [Initial plan](PLAN.md) · [Corrected wave runs](packet_20261226_123124_302032/)

**Decision.** Keep the local update as a candidate effective rule. With 64 bits per directed port, geometry preparation and the wave simulation fit the 1,050-round allowance at width 45. All six tested endpoint errors are below 5%. A separate localized test found a worst amplification of 2.14×. Stability of general disturbances remains open.

![Wave tests and exchange costs](checks_20261226_123447.png)

## What was tested

The split makes one parent pair into 27 pairs using a fixed cap and opening template. Every site has four distinct neighbours. Each site keeps its old coordinate offset. New children copy the old offset of their A or B owner. Compute each link weight locally from the adjoining blocks, then run 14 alternating relaxation sweeps starting at changed blocks and their immediate neighbours. A site becomes active when the update reaches it. After the first two sweeps the overrelaxation factor is 1.66. The rule needs no spatial average across the whole box during a run.

A separate [sparse check](sparse_20261226_123311_815013/locality.json) split two widely separated pairs in succession. The second affected the coordinates of 5,101 of 91,125 parent anchors. Its effect agreed exactly with the isolated second split. All 54 positions and all incident link weights in the first block stayed bitwise identical. In the dense runs the update reached the entire network. The gain comes from a bounded number of exchanges and the simpler link rule. Carrying offsets forward alone has no established advantage in wave accuracy.

### What was fitted

Start each link at the larger endpoint pitch. Multiply by exp(p), with a fixed [table of 44 fitted log multipliers](fit_20261226_122447_216285/coeff.json) and a zero entry for uniform links. The inputs are the two endpoint types, internal versus crossing, whether the B port is zero, and the counts of unsplit neighbours of refined blocks. Uniform coarse and uniform fine regions retain the original weights. The distinction between port zero and the other ports uses the reference chart, a potential source of directional bias.

The fit used width-nine static random masks from seeds 906 and 907, both independent and clustered. The objective was the deviation of the effective long-wave tensor from the identity after static relaxation. The sensitivity uses the link contributions to the stationary energy, approximately evaluated after 24 sweeps. The largest absolute tensor-entry error on separate width-eleven geometry from seed 908 was 0.0180. No wave trajectories, growth rates or phase durations entered the fit. The unit tensor target and the constants are engineering inputs. A microscopic derivation remains open.

### Wave tests

One initial width of 45 gives 182,250 sites, rising to 4,920,750 when every block has split. The previous classical Λ = 3 run supplies the time-dependent mean scale. No new gravity evolution is included. The four release epochs are 0.35, 0.53, 0.75 and 1.03. The run ends at 1.05. Thresholds are independent draws on [0.34,1.03), compared with the approximation log pitch = t. The seed rule starts 1/27 of sites in expectation and spreads one parent step per decision. Growth timing, the reference box and the expanding background remain external to the scalar.

| Growth and layout | Mode | Endpoint | Largest sampled |
|---|---|---:|---:|
| Threshold 1204 | (1,−1,0) | 4.315% | 4.319% |
| Seeds 1204 | (1,−1,0) | 2.847% | 2.925% |
| Threshold 1206 | (1,−1,0) | 4.059% | 4.087% |
| Seeds 1206 | (1,−1,0) | 2.970% | 3.052% |
| Threshold 1206 | (1,0,0) | 1.561% | 1.741% |
| Threshold 1206 | (1,1,1) | 2.710% | 3.179% |

Layout 1204 repeats the earlier hard cases. Their previous errors with slope penalty 4 were 5.07% and 5.45%. Layout 1206 is a fresh check. Several numerical ingredients changed together. Error is volume-weighted RMS field difference divided by expected sinusoidal RMS, in the corrected chart, against a continuum spatial mode advanced by the same temporal integrator. Samples include both sides of transfers, every twentieth step and interval ends. This protocol leaves common time integration error largely invisible. The different scores for two equal-wavelength modes warrant further directional testing. The corrected runs supersede exploratory output in pilot, short and the earlier packet directories, where an update flag could traverse more than one link in a substep. Only the corrected wave results are bundled.

### Communication proof of concept

One directed port carries one 64-bit word per round. [Audit](account_20261226_123030_939265/check.json) and [routing checks](transport.py). Full precision is used for local arithmetic. Propagation takes a single FP64 field value per directed link. The steps in the five intervals are 100, 190, 194, 199, 17. Five interval endpoint evaluations bring the cost to 705. A mask-wise upper bound on the mass-normalized row sum is 159.195. The corresponding conservative step counts for the supplied background are 83, 189, 193, 198, 11. The global check in the code is diagnostic and cannot alter this schedule.

| Per release | Rounds | Messages |
|---|---:|---|
| Announce | 2 | A informs B, then old blocks signal releases across shared faces |
| Collect slopes | 28 | One pair of field values, then three sets of 17 numbers in nine words each |
| Root coordination | 2 | Exchange masks and old offsets within each splitting pair |
| Send to children | 22 | 11 words down a fixed two-root tree of maximum depth 12 |
| New link descriptors | 1 | Endpoint type, port, parent relation, subindex and exposure count |
| Geometry relaxation | 28 | 14 alternating sweeps, three 20-bit signed offsets and active flag |
| Final positions | 1 | Exchange completed offsets |
| **Total** | **84** | **705 + 4 × 84 = 1,041 rounds** |

The three longer walk messages carry three displacement sums, six symmetric second moments and two field sums with six first moments. Non-returning walks have known multiplicities. Two 28-bit rounded values leave eight spare bits per word for flooding six face flags within each old block. The flood reaches every old child within 13 rounds in all 64 masks. Both surviving owners broadcast the common mask and both offsets followed by eight FP32 pairs for field, momentum and slopes. They exchange their own four FP32 pairs with each other while broadcasting. The common internal tree uses links present for every neighbour configuration. Geometry offsets are in units of 2⁻¹⁷ with range [−4,4). The previous neighbour positions are available from the last geometry exchange.

The wave code emulates the arithmetic and rounding of incoming messages by evaluating the walk trees at the receivers. Packet encodings, mask flooding and broadcast routing are checked separately. The code uses central arrays to lay out the graph. The account assumes a preinstalled template, shared port roles and initial coordinates, simultaneous split epochs, available new sites and links, and local memory and arithmetic. It does not charge for physically creating sites, running the metric solver, fitting constants offline or distributing the supplied scale history. Splitting pauses wave evolution. The result gives a numerical schedule under these assumptions, with nine rounds left. It establishes no microscopic tick rate.

### Short-scale warning

At width 15 and layout 1201 we evaluated the volume-norm gain for 377,388 isolated inputs over four transfers and two growth rules. We evaluated every column of the underlying linear transfer, then replayed the worst column at each stage through rounded messages. The maximum was 2.137× for thresholds and 2.098× for seeds, compared with 1.85× and 1.75× for the previous slower geometry with the same slope penalty of 4. A coherent combination of inputs could grow more. This is a transfer norm, not physical energy. [Impulse data](local_20261226_123148_413664/)

The next useful test is a localized wave packet evolved continuously across the four splits, measuring excess energy against fixed resolution and tracking whether the amplified component decays or persists. That distinguishes a brief transfer error from an accumulating instability. A scalar pass does not establish tensor gravity or spontaneous de Sitter expansion.

## Reproduction

Keep the sibling directories in the archive together. Use Python 3.13 with the pinned dependencies in Adaptive diamond/requirements.txt. Run from Irregular/Retained with assertions enabled. The archived fit and scale file are fixed inputs. Every numerical launch creates new timestamped results. The chart reads the archived synchronized results.

```
python -B transport.py
python -B wire.py
python -B sparse.py
python -B localized.py
python -B fixed.py th,threshold,1204,short se,seed,1204,short freshth,threshold,1206,short freshse,seed,1206,short x,threshold,1206,x long,threshold,1206,long
python -B chart.py
```

Run python -B retained.py separately to regenerate the static fit for comparison. The fixed schedule still uses the archived coefficients.
