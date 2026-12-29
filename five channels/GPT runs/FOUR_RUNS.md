# Four trajectories at five channels

27 December 2026. The two runs documented in RUN.md continued uninterrupted. The two additional runs started around 16:24 Eastern time. Each target is exactly 200,000 sweeps beyond the associated 800,800 pilot checkpoint. All four use the same geometry-only engine, r = 5, target N41 = 64,000 and 80 layers. No other runs are queued by these launchers.

| Initial geometry | Original stream | Added stream |
|---|---|---|
| Smoother C40 | C40 restored from pilot, initial seed 59121 | C40B fresh seed 59123 |
| More alternating C15 | C15 restored from pilot, initial seed 59122 | C15B fresh seed 59124 |

The added streams use the same pilot file bytes and the same initial feedback coefficient as their originals. Only seed and reseed differ in the configuration. The engine clears the residual history on reseeding. Each pilot ends on an update boundary. The next update, 40 sweeps later, uses the final 20 new observations only, so no update needs a residual from a pilot.

Use `python four_status.py --hash` to verify all four inputs, first ten profiles, run headers, audit records and current progress. Compare trajectories within each pair before comparing the two starts. Separate random streams test reproducibility conditional on the two initial geometries. The four trajectories still represent two starting geometries at one volume. Their stored profiles and old pilot sweeps do not represent independent observations.

Files for the added runs are under C:/cdt_phase_test/r5_200k_2026-12-27/C40B and C15B. The second read-only measurement process uses the original observer code with replicas.json and a separate lock. All runs retain a rolling checkpoint every 200 sweeps and measurements at the same interval, plus a full archive every 10,000 sweeps. Verify measurement coverage after completion.
