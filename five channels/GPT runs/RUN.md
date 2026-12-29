# Two r = 5 continuations

Started 27 December 2026 at 16:19:53 Eastern. Each run starts at its own pilot endpoint, sweep 800,800, and stops at 1,000,800. The requested 200,000 sweeps exclude the pilot. No subsequent production runs are scheduled by this launcher. The 8,192 recovery and 16,384 production queues remain paused.

C40 came from the smoother control and C15 from the more alternating control. The H engine restored each checkpoint's random stream, feedback history and k4. The exact couplings, input hashes, engine hash and settings are in manifest.json. The geometry gate remains off for capacity labels, as in the pilots. Geometry audits remain on. The volume target is N41 = 64,000 on 80 layers.

The local working directories are C:/cdt_phase_test/r5_200k_2026-12-27/C40 and C15. Each has its own pilot.json, cfg.json, rolling state.json, per-sweep profile.jsonl, k4.csv and log.jsonl. The observer records the order and vertex count of every layer every 200 sweeps in the two metrics files beside this note. It stores full checkpoint copies every 10,000 sweeps in each local archive directory. Verify coverage against engine logs before interpretation.

Use the archived Rule 71 local statistic with its circular windows and moving-region safeguard for stuttering. Keep the central q separate. Report dependence on the start, trends in both halves and volume drift. Adjacent checkpoints are correlated. The first 200,000 sweeps can contain relaxation and the old thresholds arose from different runs. Neither common phase membership nor de Sitter scaling follows from one volume.

Only two independent trajectories are active. Additional replicas would require distinct random streams. Identical restarts would duplicate trajectories. No inference about equilibrium follows solely from two similar outcomes.
