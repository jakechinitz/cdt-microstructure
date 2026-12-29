# Fresh 16k continuation, 29 December 2026

Jake authorized freezing the common k4 at the held 80,000-sweep endpoint and continuing each ordinary web for 200,000 additional sweeps. The earlier two-window criterion was not met. The entire adaptive run stays discarded. Both chains continue from their own saved geometries and RNGs. The initial production state at sweep zero is the held endpoint. Sweep 200,000 ends at cumulative sweep 280,000.

Fixed k4 = 1.018461446276255 for both. All other settings, proposal counts and the engine remain as in PROTOCOL_16K_V2.md. No exchange or helper bias. Audit and checkpoint every 1,000 sweeps. Keep the original 5,000-sweep diagnostics and their flags. They never feed back into sampling. Additionally report mean volume offsets and N32/N41 trends over consecutive 20,000-sweep blocks using ten batches of 2,000 sweeps and the same comparison formula. No automatic extension.

Keep the last-half shape, stuttering, clearance, cross-start and scaling checks unchanged, including reporting any violations of the original monitoring criteria. A long-window diagnostic cannot turn a prior failed gate into a pass. The original 32k tests remain separate. All new output is in C:/cdt_phase_test/ordinary5_Fresh16kFrozen01. The held run remains intact.
