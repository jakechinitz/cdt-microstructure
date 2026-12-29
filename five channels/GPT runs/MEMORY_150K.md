# Why a persistent vertex does not settle the phase question

28 December 2026. Offline comparison of the first 150,000 sweeps per trajectory. The active runs continued unchanged. All windows here are diagnostic. The R5 decision window remains the last half at the scheduled look.

## Identity and geometry

The single highest-order vertex at the start was also highest at 150,000 in all four new runs, both archived 64k runs and all four H runs. This compares endpoints only. An ID tracks a vertex in a Monte Carlo history. It says nothing about an individual physical object surviving in time. The engine allocates fresh vertex keys, and the IDs alone can overstate physical turnover when an undo recreates a vertex.

Of 10,415 starting vertex IDs in the rough starts, 172 and 164 remained at 150,000. Among the 10,638 in the smooth starts, 162 and 165 remained. In all four, the final ten busiest vertices all existed at the start. Five to seven of those ten were in the initial top ten. The leading vertex in the two rough starts fell from 5,516 incident pieces to 3,024 and 2,983. The decline in crowding is real even though the vertex survives.

The old H4 result reproduces exactly at 550,000. Of 40,733 vertices present then, 236 had starting IDs, including the ten busiest. In M64 at 300,000, 105 of 10,225 vertices had starting IDs, also including the ten busiest. H4 still had high local alternation (L = 0.249 over 350–550k). M64 had L = 0.103 over 100–300k. Vertex persistence alone cannot distinguish them.

## Alternation in successive 50,000-sweep windows

| Trajectory | N41 target | 0–50k | 50–100k | 100–150k | First layer of strongest span, in order |
|---|---:|---:|---:|---:|---|
| Smooth 1 C40 | 64k | .043 | .004 | .043 | 56, 59, 59 |
| Smooth 2 C40B | 64k | .123 | .106 | .090 | 62, 63, 60 |
| Rough 1 C15 | 64k | .139 | .146 | .164 | 62, 57, 66 |
| Rough 2 C15B | 64k | .160 | .197 | .184 | 59, 59, 59 |
| Old rough M64 | 64k | .162 | .131 | .109 | 58, 58, 58 |
| Old H3 | 260k | .173 | .159 | .180 | 64, 61, 64 |
| Old H4 | 260k | .245 | .235 | .215 | 57, 57, 57 |

The strongest span is the eight-layer window selected on the pooled observations within each block. A change in that location can also mean a different region became strongest. The local score cross-checks halves. For C15 the score over the entire 150k falls to .035 even though its mean strongest instantaneous amplitude is .154. This illustrates why the moving-region safeguard matters.

M64 started from the same C15 control as the two new rough runs, before their 800-sweep pilots. Its old couplings, feedback history and random stream differ. It is one comparison, not a replicated size test. The H runs grew from smaller starting webs. The runs differ in size, couplings and initial preparation. No second volume at r = 5 is included. The fixed-size evidence supports testing slow loss of initial conditions. It cannot isolate a finite-size effect, identify the equilibrium phase, or determine the de Sitter exponent.

## Files

The endpoint counts are in memory_150k.json, H4_memory_550000.json, M64_memory_300000.json and R64_memory_300000.json. The Rule 71 reader outputs are in memory_windows.json, including a common 5,000-sweep stride check. Table values use all available observations at each run's own cadence (200 or 2,500). The scripts read the archives and use exclusive output creation.
