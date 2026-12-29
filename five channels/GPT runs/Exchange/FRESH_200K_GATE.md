# Conditional continuation of the two fresh ordinary runs

28 December 2026. Defined before the 30k to 50k test windows, with about 23k measured sweeps available. This is a scheduling decision only. It does not change the phase or stuttering criteria.

At the audited end of the ordinary zero-bias 50k control, read fresh8171 and fresh3299 by original ID (0 and 2). Per saved round use E = (sum V)^2 / sum(V^2) for the 80 N41 layer counts. E falls as volume concentrates. Each round represents four reference sweeps. Exclude the 250 warmup rounds.

For each geometry compare the average E in measured sweeps (40,000, 50,000] to (30,000, 40,000]. Each window has 2,500 observations. Continue both if and only if both later means are strictly smaller. No minimum effect size is assumed. Correlation makes this an exploratory trend check. Also record the fullest contiguous 20-layer share and the normalized first Fourier amplitude, without using them to select the runs. Concentration can include multiple peaks.

If enabled, continue exactly those two ordinary geometries and their own random streams from epoch 12,750 to epoch 50,250 (200,000 measured reference sweeps per geometry). Keep the frozen couplings, move kernel, four reference sweeps per block, no swaps and zero helper biases. No inherited geometry or exchange extension. Log all checks and preserve checkpoints. A HOLD_fresh200k file here cancels the pending launch. During the extension, a STOP file in its run folder requests an audited stop at the next epoch.
