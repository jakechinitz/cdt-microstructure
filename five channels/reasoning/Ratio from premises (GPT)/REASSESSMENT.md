# Reassessing the model while the endpoint copies run

27 December 2026. The recovery experiment concerns the old cutoff. The model review concerns the allowed spacetime pieces and what the paper calls a spatial cell. These questions can be investigated simultaneously. No change to the live programs or the release criteria.

## Which length can actually change?

The [edge argument](EDGE_RATIO.md) was checked again with verify_ratio.py against the same full-paper source. Keeping the current five piece types, one channel per spatial triangle, a common two-length rotation and whole Euclidean channels on every mixed triangle forces equal edge magnitudes. A one-time-edge triangle would have area ratio squared α(4−α)/3. With unit spatial area its only positive integer ratio is one. This leaves α = 1 or 3. The second mixed triangle excludes 3.

Q.11b of the full paper explicitly treats the history domain and volume treatment as inputs to the construction (lines 20244–20260). With three channels on the ordinary mixed triangle the squared length ratio becomes seven. This excludes all three nonlayered piece types. The paper's example supplies an encoding. The earlier algebra did not establish that the ontology uniquely requires it. Varying that number is a change to which histories are allowed. No simulation score enters this argument.

## Is the stutter caused by assigning a point to just one sheet?

Read 167 saved frames in the final third of each original ten-layer 8,192 chain. Each spatial tetrahedron is counted once on its separating sheet. The dual time differences agree modulo ten on each wall. Twice the number of spatial tetrahedra equals K12 + K13 + K14 on every frame. Each vertex touches at least one such tetrahedron. The analysis is exploratory and includes no recovery frames.

The original statistic puts the entire four-simplex incidence count of a point on the sheet containing the largest number of its incident spatial tetrahedra. An alternative shares the incidence count between sheets in proportion to those tetrahedra. A third score measures only spatial tetrahedra incident on the point within each sheet. All three use the same peak-neighbour T and alternating residual amplitude as the production reader.

| Original start | Quantity | Mean T | Mean amplitude | Frames with T below zero |
|---|---|---:|---:|---:|
| Even | All spacetime incidences, original | −0.323 | 0.287 | 97.0% |
| Even | All spacetime incidences, shared | −0.321 | 0.286 | 97.0% |
| Even | Spatial tetrahedra alone | −0.026 | 0.175 | 56.3% |
| Humped | All spacetime incidences, original | +0.275 | 0.045 | 1.2% |
| Humped | All spacetime incidences, shared | +0.279 | 0.043 | 1.2% |
| Humped | Spatial tetrahedra alone | +0.281 | 0.047 | 3.0% |

About 1.97% and 2.09% of vertex observations touched more than one sheet. No globally busiest vertex did. The original signal survives sharing. Spatial incidence weakens the signal on the even start, though its amplitude remains about 3.7 times the humped start. Neither alternative crossed the predeclared mean sign reversal or factor-of-two amplitude change on the even start. The original and spatial T standard errors on that start are about 0.069 and 0.056, with only about 6 and 9 effective observations. Differences between observables do not identify the cause.

| Mean connected width in layer units | Even | Humped |
|---|---:|---:|
| Equal Euclidean pieces per interval | 3.835 | 3.809 |
| Continued four-volume per interval | 3.823 | 3.785 |
| Spatial tetrahedra per sheet | 3.638 | 3.726 |

Changing volume units under the proposed continuation barely affects these widths. Similar widths coexist with a large difference in local crowding. This is a warning against using width as a sufficient pass condition. Two histories at one size cannot determine scaling or establish a phase.

## Next distinction

The follow-up same_point.py holds the selected points fixed. Choose the original four-dimensional winner per sheet, breaking ties by smallest ID, and retain the original peak sheet. For each distance j = 1, 2, let F_j sum the two winners' four-simplex orders and S_j sum their spatial tetrahedron counts on their assigned sheets. Exactly,

    T = log(S_1/S_2) + log[(F_1/S_1)/(F_2/S_2)].

| Start | Mean original T | Same-point spatial part | Incidence ratio part |
|---|---:|---:|---:|
| Even | −0.323 | −0.057 | −0.266 |
| Humped | +0.275 | +0.309 | −0.034 |

On the even start the spatial part is within one estimated standard error of zero. The incidence ratio part corresponds to a geometric mean ratio of 0.766. The points one sheet away carry about 23% fewer four-simplex incidences per spatial tetrahedron than those two sheets away. That difference is about 3% on the humped start. Both starts reproduce the original T frame by frame. The two terms are correlated. This is an accounting identity for this observable, not a causal separation or a claim that each four-simplex is a separate physical time update. Both terms contribute to the difference between starts. Spatial incidence alone still shows elevated alternation amplitude. Inspecting how the adjacent pieces meet a spatial cell is better motivated than tuning a length from these observations.

Run python -B sheet_check.py in this folder to reproduce the CSV tables. The original PLAN for this check is in SHEETS_PLAN.md. No new simulation is needed.
