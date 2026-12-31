# Whole-hump check and persistence of the busiest points

30 December 2026. Read-only supplement. The primary 32k experiment continues. These are descriptive checks on correlated snapshots. The [diagnostic plan](WHOLE_HUMP_PLAN.md) leaves all production marks unchanged.

## H4

I recovered the fall and return of spatial contrast using 128 origins per layer and 15 saved geometries. At 10k the signed distance contrast was 12.1 log points. It ranged from 2.3 to 4.8 from 50k through 200k, then reached 10.8 at 400k and 13.7 at 590k, with a dip to 7.9 at 520k. Eight layers in the opening hump had the higher parity. Their 10k leaders stayed in the top three on all 120 layer-snapshot comparisons, and led on 118, including the opening snapshot. Only layer 66 briefly changed leaders at 50k and 60k among the sampled times.

The fixed eight-layer check previously established parent identity on layers 58, 60, 62 and 64. The broader check uses 10k as its reference. Persistent leadership and changing distances coexist. Persistent identity alone cannot establish a sampling trap, an equilibrium phase or which caused the other.

## Flat-start lineages

The table uses the signed average of ten whole-hump measurements spaced by 10k sweeps. Positive signs correspond to the parity with larger peaks at the 10k settling reference for that size. Negative signs indicate a reversal. Absolute means show possible cancellation. Values are 100 times a log contrast, approximately percentages at small magnitudes. Parent counts come from the last checkpoint in the stated interval.

| Web | Reference parity | Signed distance | Mean absolute distance | Signed peak | Mean absolute peak |
|---|---|---:|---:|---:|---:|
| 16k 1, measured 110–200k | Even | −1.52 | 2.48 | +1.10 | 6.57 |
| 16k 2, measured 110–200k | Even | +5.25 | 5.25 | +3.24 | 6.72 |
| 32k 1, settling 130–220k | Odd | −4.42 | 4.74 | +1.50 | 6.34 |
| 32k 2, settling 130–220k | Even | −0.80 | 2.67 | +4.08 | 4.88 |

32k web 1 reached −13.6 and −10.2 at 70k and 80k settling sweeps, with peak contrasts −7.0 and −3.7. Both signs reversed relative to its early orientation. No 32k snapshot at 10k intervals from 90k through 220k exceeded 10 in absolute distance. Web 2 never exceeded it through 220k. This is early evidence only.

| 32k at settling 220k | Parent hump leaders | Still present | Still top three | Still leading | Still leading across all 40 |
|---|---:|---:|---:|---:|---:|
| Web 1 | 10 | 10 | 8 | 6 | 9 |
| Web 2 | 13 | 12 | 8 | 5 | 6 |

Parent hump = layers with spatial tetrahedron count above 35% of that parent's peak at 16k final measurement. No tied first ranks on those parent layers. The 16k pair started flat at size 16k, so there is no previous size for it. Neither retained any of its initial 40 leaders in first place by the end of 16k. The 16k gravity estimates were excluded by the existing drift checks. No 32k marks are available yet.

## Records

Each record contains per-layer top three persistent keys, their incidence, tied leaders, retention flags and the selected mask. The fixed previous-size reference is separate from the early reference at each size. The peak contrast uses all qualifying layers. As in Claude's script the distance average uses only qualifying layers whose two neighbours also qualify. A matched interior peak contrast is included. Results are stored every 1,000 sweeps, with spatial distances at 10,000-sweep spacing and the end of growth. A 220k checkpoint arrived after the first read reached 219k. The original prefix and supplemental record are preserved. Both branches have contiguous verified records through 220k.

[H4 records](h4_whole.jsonl) · [16k measurement](frame_16.jsonl) · [Growth](frame_ramp.jsonl) · [32k settling](frame_32.jsonl) · [Interim summary](lineage_interim.json)

The independent reader waits up to 24 hours for the ordinary scorer. It will record the remaining settling and measurement checkpoints, then write lineage_scored.json beside this report including the original pass fields, L, R and eligibility flags. The prior eight-layer reader is still separate. Neither can change the experiment.

[Metrics](hump_metrics.py) · [Reader](lineage_frames.py) · [Reporting](frame_report.py)
