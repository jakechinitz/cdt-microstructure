# Does H4's alternation persist when paths can leave a layer?

31 December 2026. **The measured contrast washes out on the full graph.** The result replicates in H4 and H3. This narrows the spatial warning to an observable that depends strongly on which paths and adjacency are used.

![Same pairs tested in both graphs](paired_paths.png)

## Locked result

Each entry is the average absolute 90th percentile distance contrast in log points over four snapshots. A ratio below one third qualifies as washing out when the initial contrast is at least six points.

| Web | First set, inside to full | Remaining | Repeat, inside to full | Remaining | Individual snapshots washing out / eligible |
|---|---:|---:|---:|---:|---:|
| H4 | 13.12 → 0.83 | 6.4% | 13.52 → 1.06 | 7.9% | 8/8 |
| H3 | 8.70 → 0.55 | 6.3% | 9.06 → 0.39 | 4.3% | 7/7 |
| H1 | 4.86 → 0.68 | below threshold | 3.68 → 0.84 | below threshold | 1/1 |
| H2 | 4.94 → 0.57 | below threshold | 4.98 → 0.66 | below threshold | 2/2 |

All 32 frames are included. The H3 snapshot at 410k missed the six-point threshold at 5.58, with 0.86 through the full graph. All 18 eligible snapshots across the four histories met the washout mark. Even the largest H4 in-layer contrast, 18.87 at 590k, fell to 1.44. The 32 snapshots are repeated measurements from four histories with long memory.

## Robustness

* H4's 64-origin in-layer result is consistent in direction with the earlier 512-origin estimates of 14.04 and 12.56. The paired test uses exactly the same origins and destinations in both graphs. It counted 231,514,112 ordered pairs across active layers, including boundary layers used for the neighbour comparisons. Those pairs are correlated.
* Splitting origins in half left 5.3–9.4% of the H4 magnitude and 4.0–12.7% in H3 across both sets. Without the spatial volume adjustment the mean absolute full-graph contrast in H4 was 0.60 and 1.06. Its signed, adjusted means were −0.46 and +0.64. The primary comparison takes the magnitude per snapshot before averaging.
* In an exploratory check, taking absolute deviations in each layer individually also reduced H4 from 14.35 to 1.98 and 16.33 to 2.13. Corresponding full-graph values for the calm controls ranged from 1.82 to 2.33. The drop therefore also appears without averaging opposing deviations between layers.
* The archived input digests matched. The 64-source traversal passed direct single-source checks. The large scan peaked at 81.9 MiB in one low-priority process. As an independent implementation check, sparse BFS reproduced Claude's Low B 180k result with his 40 origins, +8.76 to +0.08. A different 64-origin draw gave +5.64 to −1.93, below the eligibility threshold. This sensitivity is one reason to retain both sets and avoid drawing conclusions from one snapshot.

## Interpretation

H4 still has alternating intrinsic spatial distances. The extra routes through the four-dimensional web strongly reduce the difference for these same endpoints, to a magnitude close to the calm controls. The new measure uses a different adjacency graph and permits paths in either time direction. It leaves open what a future-directed signal or a physical equal-time measurement would detect. Neither equilibrium nor large-scale homogeneity is established. The 64k comparison retains its original marks. HighA at 32k had low stuttering and eligible gravity with drift in width, layer and point statistics.

[Plan](LEAVE_PLAN.md) · [Method and code](ROUTE_METHOD.md) · [Summary](route_summary.csv) · [Frames](route_frames.csv) · [Layers](individual_layers.csv) · [32k review](32k_review.md)
