# Active 16,384 schedule, 27 December 2026

This replaces the schedule in LARGE_QUEUE.md. Use queue_stress.py for the controller and report_stress.py for results. The archived queue_large.py still supplies the engine, validation and controller lock. Running it directly would select the old starts.

The gate waits for all four 8,192 chains to reach 100,000 verified sweeps. There are four 16,384 chains total, all from sweep zero, each for 100,000 sweeps. The previously planned plain humps have been replaced. Blocks contain 800 sweeps. The engine, weights, moves, recording and target are unchanged.

| Layers | Start | Initial pieces | Busiest point | T | Alternation rank |
|---|---|---:|---:|---:|---:|
|20|even|15680|140|0|0.380|
|20|stuttering hump|16380|530|−0.362|1.000|
|30|even|14520|110|0|0.247|
|30|stuttering hump|16380|520|−0.338|0.997|

The initial totals differ because the even products use integer cycle sizes. The common soft target applies from the first sweep. The even profiles are constant, so their ranks reflect floating point noise only.

stress_start.py builds the two stress states from products of a spatial join of two cycles with periodic time. A stellar subdivision splits one spatial tetrahedron with its two adjacent four-simplices into four tetrahedra with eight four-simplices, preserving the outside and the time direction. Each split adds three pieces to each neighbouring interval. Near the centre, alternating levels concentrate the first subdivisions around one point. The net even minus odd interval volume vanishes for all four starts. No such selection occurs during sampling.

seed_check.py checks the starting states at zero sweeps. Reference and wide loads agree byte for byte apart from the elapsed time field. The detector reconstructs the intended busiest point sequence up to cyclic rotation. stress_starts/seeds.json contains seed hashes, initial volumes and detector values. The wrapper verifies its hash and all four state hashes. No production blocks were used for these checks.

Compare early and late T, amplitude and rank within each start, then compare late distributions between starts at each period with autocorrelation errors. Negative T means immediate neighbours of a busiest layer have lower combined maxima than its second neighbours. A decay in the seeded signal alone does not establish the absence of spontaneous stuttering. Different shapes and initial vertex counts prevent a causal attribution of any difference to stutter alone. An unresolved difference leaves equilibration open.

Use `python -B queue_stress.py status` and `python -B report_stress.py` in this directory. Only if the controller has exited, check the logs and use `python -B -u queue_stress.py start` in a hidden background process to resume verified blocks.
