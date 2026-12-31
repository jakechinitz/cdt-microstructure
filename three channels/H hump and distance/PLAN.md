# Hump starts and distance dependence on archived H webs

31 December 2026. Set before either new measurement. Previous all-start peak, mean distance, ball counts and longest modes are known. Descriptive checks on four correlated histories at r = 3 and target N41 = 260k. No live geometry or future run enters the decision.

Use H1–H4 at relative sweeps 400k, 460k, 520k, 580k. Check separately on 410k, 470k, 530k, 590k. H1 and H2 are the calm references. H4 is the specified distance test. Include H3 for specificity. Give frames equal weight. Keep both windows even if they disagree. No independent-sample significance claims.

## Spectral dimension

Repeat H spectral dimension/PLAN.md with identical ordering and sign probes. Change only the starting set. Assign each 4-simplex to the lower of its two adjacent periodic times (79 for 79/0). Keep slabs with at least 35% of maximum 4-simplex occupancy per claude_dimension_hump_start.py. Also count exact 35% ties to check the strict version. Walks can leave or re-enter. Normalize over starting pieces. Compare peak of the mean slope curve with the earlier all-start peak. Report mean of individual peaks too. SAME if H3 and H4 each lie within 0.30 of the H1,H2 mean and below 4.5. DIFFERENT if either exceeds the mean by more than 0.50 or exceeds 5. Otherwise unclear. A shared move toward four is a separate observation.

## Intrinsic spatial distances

Work inside each layer above 35% of the maximum spatial tetrahedron count with both immediate neighbours also above 35%. Use graph distance between spatial tetrahedra sharing triangular faces. Sample 512 uniform distinct origins per active layer, or all if fewer. Obtain complete shortest-path histograms, excluding self. Report distances reaching 1%, 5%, 10%, 25%, 50%, 75%, 90% and 95% of pairs with linear within-bin interpolation centered on integer distances. Reproduce the mean including self. Normalize by the cube root of the layer's tetrahedron count. This assumes three-dimensional scaling. Also report the contrast in far/near ratios which cancels that normalization.

Fix the high-vertex parity on the 10k snapshot of each history using the sign of the mean parity-adjusted second difference in log peak order over all active layers, as in Claude's frame check. At each scale take 100 times the average signed log distance difference between an interior layer and the geometric mean of its two neighbours, alternating sign with that fixed parity. Report signed values in log percentage points. The index compares alternating layers, not different locations within a layer.

Primary endpoints are 10% and 90%. Orient each history's two contrasts in the direction of its mean 10% contrast. If the starting magnitude is under 3 points or the far sign reverses by more than 3, leave the trend unresolved. Otherwise call a drop of at least 3 points shrinking, a change smaller than 3 steady, and a rise of at least 3 growing. Mark fading to background only if it shrinks by at least half AND the far magnitude is within the larger calm magnitude plus 3 points. Flag persistent excess if far magnitude is at least 10 and more than 3 points above both calm magnitudes. Otherwise report intermediate. Require the same decision on repeat to call it replicated. Report the change in the far-minus-near distance itself to check for shared short routes, both origin halves and individual frames. A distance trend does not prove a continuum limit, an equilibrium phase or a failure of spatial homogeneity.

Run sequentially with one low-priority worker and a process memory limit. Keep the previous calibration files, running queue and papers unchanged.
