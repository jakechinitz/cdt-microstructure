# Both fresh ordinary runs continue to 200,000 sweeps

28 December 2026. Jake removed the 50k concentration condition at about 29,000 measured sweeps, before the first comparison window. This schedule supersedes FRESH_200K_GATE.md. The old conditional watcher has its own retirement file.

After the four ordinary runs finish and their 50,000-sweep checkpoint verifies, continue fresh8171 and fresh3299, original IDs 0 and 2, for 150,000 more measured reference sweeps each. Neither width nor any physical observable selects the continuations. The inherited runs finish at 50,000. Replica exchange remains complete.

Preserve the exact fixed-coupling ordinary kernel, original seeds and checkpoint random streams, zero helper bias, 80 layers and 64,000 target N41. Epochs 1–250 are warmup. Epoch 12,750 is 50,000 measured sweeps. Epoch 50,250 is 200,000. Use the first 100,000 measured sweeps to assess relaxation and the last 100,000 for the main reading, checking for residual drift. Elapsed sweeps alone cannot establish equilibrium.

The active launcher is ordinary200k.py and the log is ordinary200k.log. HOLD_ordinary200k here or STOP in the output directory requests a stop. The earlier HOLD_fresh200k applies only to the retired launcher.
