# Using the spatial measurements

The observed engine is net3_observed.c. It preserves the original proposals, weights and update code. It writes the full network to the path in NET3_FRAMES at the original report times. Omit that environment variable to disable capture. Use a fresh path for each run. The original input order and optional preparation weight remain unchanged. Supply 2 ≤ L ≤ 8, 2 ≤ T ≤ 32 and at least eight measurement sweeps. The report schedule comes from net3.c. Use sweep counts divisible by eight for equally spaced reports and the endpoint.

The reproducibility files here cover the paired 4 × 4 × 4 box with 12 time slices. Run the scripts with ordinary Python and assertions enabled. All analysis scripts use the standard library. The engine was built with Zig 0.13.0 as a C compiler, with -std=c11 -O2 for all three sources. The private compiler folder for this analysis is %LOCALAPPDATA%/CodexNet3Tools. NET3_BIN can point to a separate binary directory. Place the original net3.c in the adjacent Native network toy 2026-12-23 directory as for this review.

- instrument.py generated the standalone source from the original and capture.h. It refuses to replace an existing source. The original SHA-256 is checked.
- pilot.py check compares the original executable, the observed copy with capture off, and the observed copy with capture on. It uses 24 measurement sweeps after 24 preparation sweeps. The additional end_check.c runs the original main unchanged and reads the final network only after it returns. Its output is pilot/after_only.jsonl. Both snapshot paths hold the same final state. The original stdout also matched exactly in this check.
- pilot.py ran the eight histories. Each console output is in a .txt file. Each .jsonl row holds one report, with the absolute sweep index w including preparation. For A site a, port p and slice t, divide ports[t][4*a+p] by 12. The quotient is the B node index. The remainder is the lexicographic index of the even permutation of four labels. The partner's port is that permutation applied to p.
- growth.py check runs the static references at 128 and 1,024 cells. growth.py computes the spatial tables for finished trajectories, skipping existing files. The growth JSON files include per-slice values and A-layer breakdowns. CSV files summarize the entire series. The origin_error column averages the absolute deviation of individual ball volumes from diamond at radii 1 through 8, divided by 128. The mean_error column compares the averaged curve instead.
- audit.py checks the final state replay, paired starts, temporal loop counts, connectedness and independent set expansion for slice zero at initial and final reports. Run it from this directory with python -B audit.py. chart.py generates the local HTML view once.

To repeat the run, work in a fresh copy of the code with a new output directory. Preserve the original raw histories. A matching first snapshot includes the geometry, rotations and generator state. Because Metropolis accepts different proposals at different weights, later proposals need not match.

## Equilibrium check for future runs

Let F be the total number of spatial loops across the history. With fixed finite history space and time weight, write the weight as W(h) = c(h) 2^(b F(h)), where c(h) is independent of the space weight b. Differentiating the normalized sum gives

    d E_b[F] / db = ln(2) Var_b(F) ≥ 0.

Thus the equilibrium *mean loop count* cannot decrease as the space weight increases on a common state space. Use the existing “space loops/cell” log column for this check. The identity does not imply monotonicity of the six-loop share, recovery speed, a single endpoint, or spatial dimension. A persistent inversion of sufficiently precise mean counts would motivate checking equilibration, accessible sectors and sampler correctness. An increasing sequence alone cannot certify equilibrium.
