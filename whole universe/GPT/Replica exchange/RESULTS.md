# Replica exchange moved webs between settings faster than their shapes changed

26 December 2026 | Native paired-face ensemble | Target 1,024 four-simplices

**Decision.** Hold the larger run. All four starts retained a large connected region under the spatial neck test. The four unrestrained samples still disagree about the distribution of volume. This experiment does not settle whether the theory produces de Sitter spacetime.

![Individual histories under replica exchange](walkers.png)

## The decisive check

A walker is one evolving web. A slot sets its temporary restraint. One of the five slots in each ladder always uses the previous physical weight, including the same total-volume control. All five walkers began from the same geometry within each ladder. Four ladders used four distinct starting geometries. A measures broad volume variation around the ten wall intervals. Its magnitude is independent of a rotation of the time origin. Monte Carlo sweeps count computational effort.

There were 1,468 accepted exchanges in 2,400 attempts (61.2%). All 16 adjacent pairs cleared the 10% acceptance gate. All 20 walkers visited their ladder's free slot during the late half. Fourteen walkers completed at least two trips between the end settings and back, below the required twenty. Only two walkers visited both A ≤ 0.20 and A ≥ 0.45. Neither came back to the first band. The complete shape-trip count was zero.

| Start | Setting trips | Shape trips | Movement from exchanges | Late largest part | Final largest part |
|---|---:|---:|---:|---:|---:|
| Thin | 13 | 0 | 86.5% | 99.5% | 100% |
| Spread | 29 | 0 | 82.8% | 96.8% | 95.7% |
| Contact A | 6 | 0 | 82.3% | 92.7% | 82.1% |
| Contact B | 17 | 0 | 86.6% | 95.7% | 100% |

Movement is the sum of absolute changes in free-slot A at exchange divided by the sum of absolute local and exchange changes during the last 150 rounds. This describes how a measurement changes when a different web occupies the slot. It does not measure physical time evolution. The largest part is the share left in the largest dual component after cutting missing-simplex boundaries formed by spatial tetrahedra. Both late means and all endpoints cleared 50%. Every late free reading contained contacts. The two layered starts produced five and two layered free readings respectively during the first half. The two contact starts produced none.

## Did the unrestrained measurements agree?

Use only the free slot for the primary estimate. For a check, reconstruct the same mean from the four restrained slots alone by solving for their relative normalizations. The estimates are statistically dependent because walkers change slots.

| Start | Free A | Reconstructed A | Absolute gap | Within 0.03 |
|---|---:|---:|---:|---|
| Thin | 0.3426 | 0.3755 | 0.03295 | No |
| Spread | 0.4790 | 0.4815 | 0.00252 | Yes |
| Contact A | 0.4014 | 0.3679 | 0.03358 | No |
| Contact B | 0.2827 | 0.3014 | 0.01870 | Yes |

The direct late means span 0.283 to 0.479. Contact A drifted from 0.342 in the third quarter to 0.461 in the fourth. The predeclared comparison failed. Treat even the small gaps as descriptive.

| Free measurement | Split and folded R-hat | Minimum effective count |
|---|---:|---:|
| A | 1.402 | 7.8 |
| Largest volume bin | 1.126 | 6.7 |
| Mean dual distance | 1.290 | 23.0 |
| Busiest vertex fraction | 1.123 | 22.3 |
| Number of vertices | 1.129 | 23.0 |
| Shortest winding | 1.095 | 48.2 |
| Total four-simplices | 1.000 | 139.6 |

All six primary geometry checks missed the 1.05 and 100 gates. The controlled total size passed. Additional measurements are in scores.csv.

## Cost and comparison

At a common 100-sweep cadence over the final 14 readings through sweep 3,000, A had R-hat 1.757 for the previous grouped runs and 1.635 with exchange. The previous 6,000-sweep result using 30 late readings was 2.231. Median estimated effective A readings per second were 0.489, 0.096 and 0.098 respectively. The new direct figure at the denser ten-sweep cadence was 1.402 with 0.429 estimated effective readings per second. Different time series lengths and sampling intervals affect these estimates. The matched-cadence tails are short and unconverged. No reliable speed advantage was demonstrated.

Each ladder used five walkers for 3,000 sweeps each. Across the experiment this is 61,440,000 ordinary proposals plus 30,000 batch opportunities. Measured time per ladder was 184–202 seconds with the four ladders running concurrently. A difference from the previous grouped experiment is the palindromic placement of group moves needed for the outer correction. The change in the diagnostic cannot be attributed exclusively to exchanges.

## Implementation checks

* Disabled-exchange replay matched the old 100-sweep packed trajectory, geometry counters and vertex-length readings byte for byte with its original scheduling.
* In the 243-state check, total variation from stationarity was 1.29 × 10⁻¹⁶. Reversing the exchange sign gave a worst single-pair discrepancy of 0.631.
* Pilot replay reproduced 50 block decisions and 20 exchanges. All 6,000 production block decisions and 2,400 exchange decisions were recovered independently from the logs. All 600 stored free meshes gave the reported wall counts and degree ten. Independent winding reconstruction agreed on 6,239 vertex lengths from 64 frames. Endpoint cone, label, orientation, paired incidence and independent cut checks passed.
* The first postprocessing pass selected an odd tail for the split diagnostic of largest part. The summary calculation was corrected to use the last 74 of 75 late frames and recomputed from the saved records. No chain was rerun or discarded.

## Implication

The exchange machinery works under the assumptions of the earlier local kernels. Travel among restraint settings is an inadequate convergence test here. A high free-slot change rate can coexist with individual geometries retaining similar volume distributions. Additional settings alone have little support from this result.

The next useful comparison is a small reversible proposal that moves volume between two distinct wall intervals in the same web. Test its change in A per second on stored geometries before launching another ensemble. Choose locations without favoring either a hump or a flat profile, score the reverse probability, and keep the physical weight fixed. No larger run is justified yet.

See PLAN.md for the frozen choices and METHOD.md for the transition rule, checks and reproduction commands. The direct results are in summary.csv and free.csv. The four-slot reconstructions, persistent walkers and exchange contributions are in reweighted.csv, walkers.csv and movement.csv.
