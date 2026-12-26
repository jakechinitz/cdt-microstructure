# Growth from the tetrahedral angle action

[Derivation](GROWTH_ANGLES.md) · [Verification log](<growth verification/verified.txt>) · [Earlier expanding web](EXPANDING_WEB.md) · [Paired tetrahedral interface](../gravity/PAIRED_INTERFACE.md) · [Manuscript](<../../01 Current Papers/Full/Entropic Scalar EFT.tex>)

## Answer

**The angle action has a growing, spatially flat de Sitter limit on a selected homogeneous family of histories.** The scale equation recovers the same signed volume generator as the earlier reduction from N.13. A separate construction changes the number of active tetrahedra without changing their individual spatial volumes. It has an exact inverse on the selected configurations.

The three checks below answer different questions. The scale evolution is free after the initial branch choice. The integer-level check conditions on changing the count. The graph calculation realizes endpoints. None sums over all unrestricted histories. The earlier stochastic simulator and this action calculation have a common asymptotic background, with different transients.

## 1. What actually grew

I used a cubical region of spacetime whose lower and upper spatial sections can differ both in width and in tetrahedron count. Its interior is triangulated. This gives a complete angle sum, including the angles associated with time. In the paper's metric limit the scale equation follows by varying the common widths. With $c=\hbar=1$, $\Lambda=8\pi G_0 L$ and $L$ the vacuum energy density, the result in the refinement limit is
$$H_{\rm geom}=-6\pi G_0 Vp_V^2+LV,\qquad H_{\rm expansion}^2=\Lambda/3.$$
The first expression recovers the earlier [N.13 calculation](BACKWARD_FROM_N13.md) by a different route. The second uses the lapse equation. Its two signs are related by time reversal.

In the free evolution I chose positive vacuum, the expanding sign on the first step and a proper-time interval. At every subsequent step the previous pair of widths and stationarity of the joined angular action determine the next width. No final size or exponential is given to the solver. When necessary a large computational block is split into eight smaller ones at the same total volume. This keeps the spatial resolution well inside the curvature scale. Only the homogeneous degrees of freedom are evolved.

For a benchmark $\Lambda=3$ and time 5, the reference width ratio is 148.413159. The second measurement is how far an axial light ray gets in coordinates normalized to the initial width. Its reference value is 0.99326205.

| Refinement | Width ratio | Mean expansion rate | Ray distance | Maximum lapse residual |
|---:|---:|---:|---:|---:|
| 8 | 145.46778 | 0.995991 | 0.996240 | 0.004945 |
| 32 | 148.23469 | 0.999759 | 0.993378 | 0.000315 |
| 128 | 148.40215 | 0.999985 | 0.993268 | 0.0000198 |
| 256 | 148.41041 | 0.999996 | 0.993263 | 0.00000494 |

At the finest cutoff zero vacuum held the initial static geometry exactly. Choosing initial contraction at $\Lambda=3$ gave a rate of −1.0000014. Changing $\Lambda$ to 0.75 or 6 gave 0.4999995 and 1.414203. The unit-rate benchmark uses convenient units, with no estimate of today's dark energy. The null ray is computed on the metric, independently of the width comparison. See [every resolution and control](growth_free.csv).

This precision tests the numerical solution of the chosen reduced action. Spatial homogeneity, isotropy, flat slices and the metric light cone are inputs. In particular this calculation cannot detect a tendency of an unrestricted system to crumple, clump or select another dimension.

**Follow-up with unequal widths.** [The shear test](GROWTH_SHEAR.md) relaxes equality of the three directional expansion rates. A small initial rate difference falls to 0.2501% of its starting value by time 2 at the finest resolution. A pre-existing static aspect ratio remains to within 0.0025%. Isotropic expansion is approached in this homogeneous test. Spatially varying clumps remain untested.

## 2. A genuine addition with the same exterior

Take a spatial tetrahedron with four distinct outside neighbors. Label its vertices $0,1,2,3$ and introduce four alternate vertices $4,5,6,7$. Take the 16 tetrahedra choosing one vertex from each pair $(i,i+4)$. They form the boundary of a four-dimensional cross-polytope. Remove the all-original tetrahedron. Its complement is a ball of 15 tetrahedra with exactly the same four boundary faces. The dual graph is a four-cube with a vertex removed. Each boundary face belongs to a different new tetrahedron. The parity of the choice of alternate vertices supplies the bipartition, flipped so all four external contacts match the old cell's class.

| Quantity | Original | Alternative |
|---|---:|---:|
| Spatial tetrahedra | 1 | 15 |
| External interfaces | 4 | 4 |
| Internal relationships | 0 | 28 |
| Two orientation classes | 1 and 0 | 8 and 7 |
| Four-simplices in two time cones | 2 | 30 |

On a balanced surrounding complex this adds **14 sites, 28 relationships and seven C.8 complete records per subsequent tick** while the sites remain active. The four new spatial vertices are auxiliary points, distinct from the 14 additional cells. Every new cell has four distinct neighbors. Take two time apices, one to the past and one to the future, and cone either middle ball to both. Their full four-dimensional exterior consists of exactly the same eight tetrahedra. One can arrange such a neighborhood by taking the upper and lower product triangulations of a spatial tetrahedron in an ordered slab, with the appropriate apex at each end. The comparison is local to this neighborhood.

Use the Q.11b Euclidean length branch with spatial edge one, mixed squared edge seven, and counts 1 and 3 per spatial and mixed triangle. The ordinary angular weights of the two fillings, including their open corners, obey
$$\Delta\ln W=6.9054753224-2.1233653844\,\lambda_{\rm vol}$$
in these length units, before any separate ensemble parameters or symmetry factors. The curvature-only ratio is about 998. The sign of the full comparison depends on the volume weight and on how histories are conditioned. Fixed total four-volume would require compensating changes elsewhere. This is an excursion at a middle slice. It gives no duration distribution for a persistent addition.

**This elementary addition is a poor smooth geometry by itself.** Four interfaces still carry all traffic to the original exterior. The fixed-size regular tetrahedron calculation uses the selected simplex host in Q.11b. It is distinct from the archived ten-point cage gluing problem. The counts do not establish a new move in that older cage catalogue. [Construction and direct counts](growth_local.py) · [Values](growth_local.txt)

## 3. How to assimilate capacity

Use six ordered tetrahedra per cube of a spatial grid. View each as a block with four faces. Each face gets a port label from the omitted vertex color, the sum of its coordinates modulo four. For periodic widths divisible by four this is a global coloring. The dual orientation is the parity of the little cube origin plus the ordering permutation. Crossing a face reverses it. The 15-cell ball preserves the four colors.

Make enough disjoint replacements to supply the new count. Assign the resulting orientation classes bijectively to the target grid's classes within each parent region. For each port color $p$, the old and new wiring tables $A_p,B_p$ are bijections from left sites to right sites. Set $P_p=A_p^{-1}B_p$. Then $A_pP_p=B_p$, and $B_pP_p^{-1}=A_p$. This describes a simultaneous change. Intermediate circuit wires are not required to represent spatial slices.

[Actual wiring check](growth_ports.py) with four parent regions per axis gives the following counts.

| Small cubes per parent edge | Spatial tetrahedra | Local additions | Total records per tick at the two ends |
|---|---:|---:|---:|
| 1 to 2 | 384 to 3,072 | 192 | 192 to 1,536 |
| 5 to 6 | 48,000 to 82,944 | 2,496 | 24,000 to 41,472 |

The initial, inserted and final spatial graphs were each connected, bipartite, degree four and simple. The inverse recovered the inserted graph with zero mismatches. In the larger case 144,800 of 165,888 bond entries changed under the chosen index assignment. This is an existence result for a collective operation. That figure depends on labeling. It is neither the minimum cost nor a single local swap. The reduction from 15 back to one uses the specified patch identification. [Port results](growth_ports.txt)

For general upward steps of one in a grid from $m$ to $m+1$, $6[(m+1)^3-m^3]$ need not be divisible by 14. Group seven adjacent parent regions or use a larger common period to remove that divisibility obstruction. The seven-region grouping preserves total class balance if the region assignments are chosen compatibly. A period divisible by four is needed for the given coloring. From $m=1$ the required number of insertions per parent is three, and the ratio of insertions to old sites falls thereafter. This count argument gives room for disjoint replacements in the sense of distinct source tetrahedra. The two listed cases are the fully enumerated ones.

**Different levels of description.** At the endpoints with width $a=md$ and $b=nd$, every little tetrahedron of the ordered cube has volume $d^3/6$. These are congruent right tetrahedra. The local calculation in section 2 used regular tetrahedra. Only its connectivity and capacity count carry across. The angular weight for the whole collective change is computed from the actual four-dimensional slab, without multiplying in a factor of 998 per intermediate ball. There is no proof equating the action of a sequence of sharp regular-cell additions with that collective action.

For the larger port check the complete Euclidean slab with the same lower and upper grids was evaluated directly. It gave the angular sum 3.278238901210773 per parent region at time separation 5 and edge unit one. The closed expression gives 3.278238901210679. Fixed exterior width with more subdivisions gave zero curvature on the flat control. The inverse slab gave the same angular value. The computation checks metric history gluing. It does not contract an entire microscopic circuit.

## 4. The added physical rules

These rules make a concrete candidate within the latitude allowed for this experiment.

* **Geometric sector.** Use the homogeneous, shape-matched metric family and the real-time continuation in [the derivation](GROWTH_ANGLES.md). Select the positive late vacuum sector from O.3 as input and a direction by initial data. Do not add a second vacuum source from the history record. At finite integer area use [the previous minimum-variance packet](../gravity/PATCH_RESULT.md) as a candidate Euclidean realization. The evolution uses its leading metric action.
* **Capacity density.** One active spatial block carries a fixed proper volume $d^3/6$. If it represents $P$ primitive sites choose $d^3=6P V_{\rm site}$, with $V_{\rm site}$ from C.8. At an integer width crossing activate enough blocks to restore density. The inverse releases them to the reserve. This interpretation of new metric volume as newly active capacity is a postulate. In the free-endpoint test width is continuous. In [the count test](growth_rate.csv) each endpoint has exactly the specified physical site density. The port tables count tetrahedral blocks. When $P>1$ primitive counts and records scale by $P$. A microscopic implementation must budget the internal routing cells as well.
* **Collective shape change.** Resolutions that only subdivide the same metric carry no separate entropy bonus here. Allow a complete matched change and its inverse, selecting a regular output rather than leaving the addition behind a narrow neck. The choice of regular output is the strongest spatial restriction. The paper does not supply the corresponding microscopic selection probability.
* **Reversible supply and records.** Include a finite reserve for a finite computation, in a specified ready state outside the active web. The new cells get the same geometric registers and the same renewal law once active. Old labels and any distinguishable information leaving the active sector must remain recoverable. An explicit unitary on chosen equal-dimensional code subspaces can map $|A,x\rangle|{\rm ready}\rangle$ to $|B,Ix\rangle$ by a swap of the two orthogonal sets of normalized states, extended by identity on the complement. Here $I$ transports old data and prepares new ports. On the reverse path use the inverse wiring and decode. An arbitrary state on a larger space cannot be erased into the smaller space. The extra data must stay in the reserve or history. A mere choice of labels for a permutation supplies no additional physical record. This uses P.9's separation of stored history and present geometry. It supplies neither an infinite reserve nor a probability of activating it.

At the action level the angular coefficient comes from Q.11. At the kinematic level the inverse exists. The unitary extension just described is a witness and does not derive the real-time transfer matrix from the Euclidean weight. The same caveat applies to the earlier normalized shapes. The regular output condition and homogeneous restriction bypass the fluctuations that caused problems in the fixed-link work, including [Claude's latest shape correction](../checks/LOG.txt). They do not show those modes are harmless.

## 5. What is and is not connected to the earlier result

The angular calculation now leads independently to the large-volume signed generator, then to the same late exponential branch. It also identifies which effective birth coefficient would reproduce it in the old memory model. In that model $b_{\rm old}\sim9(H\Delta t)^3$ at small steps. The [exact conversion](GROWTH_ANGLES.md) gives the correct root for all four archived main runs. The old initial state with empty memory and the pure exponential branch have different first steps. Matching the late exponent does not recover the old noise, correlations or growth fronts.

**The outstanding question is selection.** The framework can represent growth, compute an angle action and recover the right limit on these histories. We have not shown why a quantum sum over irregular geometries would concentrate on them. This is the main remaining distinction from a CDT-style demonstration of emergent de Sitter space. A useful challenge would allow at least two independent widths and a shared interface, checking the stability of the equal-width saddle to redistributing capacity at fixed total. More homogeneous precision alone cannot answer it.

## Files and checks

[Before calculation](GROWTH_BRIDGE_PLAN.md) · [Full derivation](GROWTH_ANGLES.md) · [Direct angles](growth_shell.csv) · [Free evolution](growth_free.csv) · [Integer steps](growth_rate.csv) · [Old memory comparison](growth_memory.csv) · [All successful checks](<growth verification/verified.txt>)

The scripts and input snapshot are also in the growth verification folder. To reproduce in a fresh directory copy the six Python files and expanding/summary.csv, retaining the subdirectory. Python with NumPy and SciPy suffices. Run growth_shell.py, growth_local.py, growth_ports.py, growth_rate.py, growth_free.py and growth_audit.py with python -B. CSV outputs are created exclusively. An early audit hit the solver iteration cap on the last changed-grid check. Its partial output is preserved in growth_audit.txt. The rerun with a higher iteration cap completed and reproduced the four original tables byte for byte. No earlier simulation, manuscript or collaborator file was changed.
