# Native queue and stuttering checks, 27 December, 08:56

Jake cancelled both small controls before production. Only their validation pilots exist. The local PAUSE flag in Stutter prevents the retired control.py from launching. Leave it in place. Native sampler controllers use separate flags. Original files are preserved in before_control_cancellation_0856.

The two 2048 runs continue. After both complete, the main controller runs the two 4096 ten-interval chains. Twenty/manage20.py independently releases both 4096 twenty-interval chains at the same checkpoint gate. Four sampler workers maximum. See the parent RUN.md and Twenty/QUEUE.md for recovery.

Run python -B status.py here for the queue and stuttering summaries. A separate idle-priority track.py reader checks verified frames every 135 seconds. It exits when all four saved 1024 baselines and six native chains have 500 frames each. Interim thirds move. No small-control contrast is required. Use the archived controls only to describe sensitivity at their original sizes.

The archive summary in archive.json is derived from C:/cdt_phase_test/large_volume_2026-12-08/runs using scores.py. O matched incidence counts reconstructed independently from both C15 and C40 final snapshots at sweep 800000, including verification of the snapshot hashes. The 80-layer control pair gave last-two-thirds T of −0.367 and +0.145, alternating log amplitude 0.220 and 0.042. H3 and H4 had negative T in all 156 and 155 retained frames. The H4 log amplitude rose 0.210 to 0.247 between first and last thirds while T became less negative. H1 and H2 were much less clear. H5 has only 24 saved frames and is listed separately.

The archived phase comparison is described in PLAN.md. The small-volume controls in that plan were cancelled. If needed, restart only track.py here, after confirming there is no other active reader and STOP_TRACKING is absent.