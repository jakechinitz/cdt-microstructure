# Cutoff and contact proposals

27 December 2026. These tests use the original even10 archive, before any endpoint recovery measurements. Production executables and the paper are unchanged.

## Exact endpoint check

At sweep 100,000 the web has 451 vertices and 8,198 simplices. Vertex 89 has order 1,399. I ran the original contact planner and acceptance checks in separate diagnostic copies with both limits. The Metropolis coin was bypassed, so these are eligible choices. All accepted edits were undone with an inverse check. The final signed, winding-aware fingerprint and the counts matched the input.

There are 451 × 2 signs × 2 directions = 1,804 choices, including unavailable partners. Each version found the same 19 planned and 18 legal choices with matching single-step acceptance probabilities. None of the four choices anchored at 89 worked. Ten more choices anchored elsewhere selected 89 for a merge. None worked. The two tables in contact are identical.

## Check on the whole original archive

I applied necessary conditions to all 500 saved frames at 200-sweep spacing. A single failure suffices to reject a candidate.

* The first recorded order of at least 1,024 was at 47,600. In 228 frames there were 323 instances of such vertices. No instance had a neutral incident piece as required by plan_splitC. A neutral piece here means that the centre touches none of its time edges. No instance had a unique time neighbour of either sign as required for an anchored merge.
* For a merge of x into a pair with y, let the sign from x to y be h. Every other neighbour u of y with sign −h from y must be a spatial neighbour of x. Otherwise a simplex containing that edge either fails the separator test, or retains a negative signed side in the second pass of plan_joinC. That pass rejects a negative side or a mixture. All 3,182 incoming candidates with a unique partner at the small end failed this necessary condition.
* The old cap also bounded a patch assembled from individually smaller vertices. A split uses one extra simplex per separating spatial tetrahedron through its centre. Its final patch is bounded above by initial order plus all incident spatial tetrahedra. The test counts the two tips of each such tetrahedron and divides by two. Of 102 sub-limit centres with this bound above 1,024, none had a neutral piece. A merge union is bounded by the sum of both orders. Of 112 directed candidates with two sub-limit endpoints, a unique partner and a sum above 1,024, none passed the opposite-neighbour test.

This rules out an immediately available contact move lost to the cap at the recorded frames. Unsaved states and intermediate geometries in grouped proposals remain untested. A change in random draws alone can also separate trajectories. The observation weakens a cutoff explanation without deciding equilibrium or a phase.

## Reproduction and queue

Use python -B recovery8192/audit.py from the 16384 directory for the endpoint. history.py, incoming.py and combined.py read the saved frames in that order. Their machine-readable tables are original_high.json, incoming.json and combined.json. The previously running comparison was paused at 32,000 verified sweeps per arm with matching states apart from elapsed time.

Use python -B recovery8192/recover.py status for the new queue. PLAN.md fixes the release criterion. Restart only the recovery controller if interrupted, after reviewing its logs. The replay PAUSE belongs to the earlier controller. The production PAUSE belongs to this gate. The new controller will archive its own hold and call the qualified production queue only upon a pass. The collective exchange and removal of dead branches remain out of this batch.
