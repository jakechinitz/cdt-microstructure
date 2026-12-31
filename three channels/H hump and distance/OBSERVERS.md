# How much of the web is within reach?

**Interpretation update, 31 December 2026.** The decrease in the forward near/far ratio cannot establish emergent smoothness. The [32k layer check](claude_future_fills_up.py) shows that the forward rule rapidly fills individual future layers. After saturation, both groups add the same volume at each step. Even a fixed difference in cumulative reach then becomes small as a fraction of the total. The H cumulative measure does not separate this effect from physical smoothing. The two-way advantage of 1.53–1.63 at 10% remains open across all four histories. See the [separate size comparison](../Three%20channels%20reach%2032k%20to%2064k/READING.md). The [original record](OBSERVERS%20as%20measured%202026-12-31.md) is preserved unchanged. No numerical result or mark has changed.

31 December 2026. **H3 and H4 pass the comparison with H1 and H2 in both sets of archived 260k snapshots.** There is a sizable difference between starting near and far from a busy vertex in every web. Its persistence depends on which paths can carry influence.

![Spread and near-vertex advantage](observer_comparison.png)

## Place to place

Each entry is the spread of log reachable volume relative to the calm mean. Each pair shows the 1% and 10% scales. The prewritten ceiling was 1.25 at both. Each set contains four snapshots per web. Each snapshot has 384 different starting pieces sampled from slabs with at least 80% of maximum occupancy. Comparisons use the same 12,288 origins.

| Allowed paths | H3 first | H3 repeat | H4 first | H4 repeat |
|---|---:|---:|---:|---:|
| Whole graph, either direction | 0.992 / 0.991 | 1.028 / 1.002 | 0.991 / 1.009 | 1.026 / 1.018 |
| Directed time links between vertices | 1.021 / 0.997 | 0.991 / 0.986 | 1.014 / 1.070 | 1.019 / 1.088 |
| Same links, all lower vertices required to count | 1.020 / 1.021 | 0.970 / 1.055 | 1.009 / 1.072 | 1.011 / 1.112 |
| Piece centres, equal-time steps allowed | 0.974 / 0.978 | 0.968 / 0.986 | 0.984 / 1.045 | 1.003 / 1.042 |
| Piece centres, strictly increasing time | unavailable | unavailable | unavailable | unavailable |

H4 is consistently a little more variable on the longer directed measure. The two readings are 7% and 8.8% above the calm mean. Switching to 96 starts per frame retains the same decisions. Recomputing Claude's original 20 small snapshots with the original sampling order reproduces the Low B ratios of 1.073 and 1.124.

Absolute variation is substantial. Across the four histories, mean log-count SDs are 0.464–0.480 and 0.395–0.413 in the two-way graph, and 1.133–1.178 and 0.360–0.404 on the directed vertex links. Even after subtracting each starting slab and simplex type's own mean, the directed 10% SD is 0.284–0.323. The 25% rule only addresses excess variation associated with the two stuttering histories.

## Which starting positions matter?

Each number is a ratio of geometric mean counts. The first two columns compare adjacent starting slabs, oriented toward the one with the higher peak vertex order. The next two compare starting places nearest to and farthest from that layer's busiest vertex. All four columns use forward time links. The final column uses two-way travel.

| Web | High / low, 1% | High / low, 10% | Near / far, 1% | Near / far, 10% | Near / far, two-way 10% |
|---|---:|---:|---:|---:|---:|
| H1 | 1.024 | 1.019 | 1.366 | 1.089 | 1.530 |
| H2 | 1.032 | 1.006 | 1.464 | 1.117 | 1.609 |
| H3 | 1.042 | 1.007 | 1.518 | 1.113 | 1.626 |
| H4 | 1.021 | 1.010 | 1.382 | 1.102 | 1.598 |

All 271 eligible adjacent pairs and all 303 eligible slabs contributed to the primary comparison. Aligning by a single high parity instead gives forward ratios 0.996–1.058 over both scales. Matching simplex type within slab retains a near advantage of 1.38–1.51 at 1% and 1.09–1.13 at 10%. No forward high/low or near/far ratio met the prewritten persistent warning on actual time links. The unrestricted near/far comparison met it in all four histories, even with type matching. The earlier washout of alternating distances was compatible with a large effect of location.

### Whole-step check

This additional diagnostic was introduced after the first four snapshots. At each step we count each future piece touching at least one reached lower vertex once. No spatial propagation within time layers is allowed.

| Forward steps | Typical cumulative share | H1 near / far | H2 | H3 | H4 |
|---|---:|---:|---:|---:|---:|
| 1 | 0.07–0.08% | 1.430 | 1.622 | 1.982 | 1.555 |
| 2 | 1.37–1.45% | 1.355 | 1.442 | 1.474 | 1.363 |
| 4 | 9.6–10.0% | 1.090 | 1.118 | 1.117 | 1.104 |
| 6 | 18.0–18.4% | 1.045 | 1.058 | 1.062 | 1.052 |
| 8 | 24.8–25.3% | 1.032 | 1.042 | 1.045 | 1.037 |

The short-range advantage fades similarly in all four. Overlap of reachable sets and saturation of individual future slabs can reduce contrasts even with a real local difference. This probes cumulative reach. It does not establish the homogeneity of a wavefront or measured physical signals.

## What failed to reach the target?

If every shared-face step must strictly advance the average time of the five vertices, 1,583 of 12,288 starts had no first step. Just 2,268 reached 1% by the 159-hop limit and none reached 10%. The pooled median final count was 24 pieces. Some paths were still advancing at the cap. No snapshot had a median reaching either target. Those estimates stay unavailable. Per-web terminal near/far ratios ranged from 1.45 to 1.77, with high/low ratios 0.88–1.01. This rule is sensitive to the exclusion of equal-time adjacencies. Allowing those adjacencies gave a 27–29% near advantage at 10%, which is larger than using the time links themselves.

These are alternative geometric definitions. Counting every timelike path from reached vertices gives the size of a possible reach set without a capacity budget, propagation amplitudes or physical light rule. The comparisons cannot select the correct matter dynamics. H1–H4 are four historical webs with long memory, so the repeated samples cannot determine the equilibrium distribution or a continuum limit.

## Verification and files

Input hashes, layer counts, vertex orders, adjacency reciprocity and interval assignments were checked. Separate sparse breadth-first and vertex-set calculations checked all probes on 12 small starts and one origin per H web in the 400k frame. The scanner ran as one idle-priority worker with a 320 MiB commit limit, observed peak 195.8 MiB. The current 64k queue was left untouched.

[Prewritten plan](OBSERVER_PLAN.md) · [Methods and code](OBSERVER_METHOD.md) · [Decisions](obs_decisions.csv) · [Group estimates](obs_groups.csv) · [Frame estimates](obs_frames.csv) · [Strict directed reach](obs_strict.csv) · [Whole steps](obs_steps.csv) · [Within-group variation](obs_residual.csv)
