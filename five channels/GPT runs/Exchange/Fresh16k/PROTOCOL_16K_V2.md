# Two fresh 16k webs on 40 layers, 29 December 2026

This supersedes the 800-sweep validation in PLAN.md. Keep the previous pilot and its frozen16.json as rejected history. The last 400 sweeps averaged 14.055 and 12.15 below target. In the actual action, recentering epsilon (N41 - target)^2 at the sample mean shifts the linear N41 coefficient by 2 epsilon times the offset and changes the spring center. That local shift was -0.02811 and -0.02430. The bare r did not change. Changing k4 also weights N32.

## Before production

Use fresh16171 and fresh16399, independent reserved seeds 43016171 and 43016399. Keep the verified ordinary H engine, no helper or exchange, 28,160 proposals per reference sweep. Keep k0 = 3.4215623928143537, Delta = 0.5849849021308499, epsilon = 0.001, target N41 = 16,000. Use one common k4 starting at 1.0201344462762552. Read N41 and N32 after every sweep.

Discard at least 20,000 sweeps per web. Leave k4 unchanged for the first 5,000. At 6,000 through 10,000 in steps of 1,000 add 0.0005 times the two-web mean N41 offset during the last 1,000, clipped to +/-0.0005 per update. No shape, L, profile or width enters calibration.

From 10,000 onward test nonoverlapping 5,000-sweep blocks. Both webs must each have absolute mean offset at most one in each of two successive blocks at the identical k4. For N32/N41 use ten 500-sweep batch means per web per block. Compare the first five to the last five, and separately compare adjacent full blocks. Require each difference within 2.5 combined batch standard errors and at most 1% of the pair mean. This operational trend screen cannot prove equilibrium.

If an offset fails, update the shared k4 by 0.001 times that block's pooled offset, clipped to +/-0.001, and clear the streak. A ratio trend alone only delays measurement. Stop for review at 80,000 discarded sweeps if no qualifying pair. Freeze a common k4 in a separate file before either web advances to measurement. Keep the states and random streams continuous.

## Measurement and interpretation

Run 200,000 additional ordinary sweeps per web with the frozen value. Save profiles every four sweeps, audited checkpoints every 1,000. Repeat and record the offset and ratio checks every 5,000. Flag each violation, never retune a measuring web. Withhold a positive reading for any offset violation in the scoring half or unresolved drift. Review the first half separately.

Use the last 100,000 sweeps sampled every 200. Use the same width as the 64k references, the interpolated circular width at half maximum of each layer vertex-count profile above its minimum, measured around its highest layer. Report the mean and the larger batch standard error from 10 and 20 equal batches. Report largest-layer vertex fraction and largest-point order divided by N4. Require starts within three combined standard errors on all three. Check first versus second halves of the scoring interval for drift using the same three-error screen.

Require one contiguous above-half-height arc in the mean peak-aligned vertex profile and at least eight consecutive thin layers in at least 95% of frames per web. Thin means N41 per layer minus 10 at most 5% of its frame's maximum excess. Report 1% and 10% sensitivities. Require the revised circular L reader on unaligned chronological profiles, one eligible arc, L at most 0.135 for each and no veto. L at least 0.165 is a high reading. Indeterminate readings cannot pass.

The preliminary width expectation is 8.3 to 8.6 layers from 11.7 and 12.2 divided by sqrt(2). Report raw widths and whether each mean is inside that band or compatible within two batch standard errors. Width alone cannot establish scaling. The registered 32k comparison still decides marks 3 and 4. No extension or adjustment based on shape.
