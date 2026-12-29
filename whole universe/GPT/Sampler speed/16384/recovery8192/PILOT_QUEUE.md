# Active queue from 27 December, 16:09 Eastern

This scheduling update supersedes the direct handoff in PLAN.md and CONTACT_RESULT.md. The recovery definition and all simulation kernels are unchanged. The earlier controller paused cleanly after 7,200 additional sweeps in each lane. Each resumed input matched its committed state by SHA-256.

1. Finish limited, free1, free2 and free3 at 100,000 additional sweeps each. Verify all blocks and compute the original verdict.
2. Run only C40 and C15 at r = 5, both from sweep 800,000 to 800,800. Each has its own directory in pilot5. Both run even if the recovery test fails. No longer H runs are authorized.
3. Wait for both pilot processes to exit and verify their audits, records and final states. A failed technical check holds production for inspection. No pilot physics threshold was added. Release the existing 16,384 even and stuttering starts at periods 20 and 30 only when at least two of the three freed trajectories recover. The limited control does not vote.

The three stages use separate sequential pools of four, two and four workers. The shared production lock and gate remain active. pilot5/queue.json fixes the pilot configuration hashes. The preceding measurement plan and source templates are in Ratio from premises. The pilot is a short check, with no claim of stationarity or measured gravity.

From the 16384 folder, python -B recovery8192/pilot_queue.py status reports the queue. The active launcher is recovery8192/pilot_queue.py start. Do not use recover.py start or the old direct handoff. If interrupted, inspect the controller logs and any live engines before restarting. Committed recovery blocks and verified pilot results are reused. Any interrupted unverified pilot is preserved and a new attempt gets a fresh directory. After successful handoff the separate queue_whole.py manages production.
