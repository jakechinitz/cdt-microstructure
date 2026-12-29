# Accelerated production, December 27

The 10 and 20 interval controllers stopped using their normal checkpoint protocol. Each resumed from the last verified state with the corresponding tested build from Sampler speed. Original controllers, executables and checkpoints are preserved. stage_fast.py records the version hashes. New manifests also record source checkpoint hashes and the sampler executable hash.

Use python -B check_fast.py here to check the handoff, or python -B Stutter/status.py for the overall status. The existing reader still follows the same manifests. Keep the retired small control controller disabled.

The two production controllers now use manage_fast.py, one in this directory and one in Twenty. If a restart is needed after a shutdown, use the existing respective RUN.md and Twenty/QUEUE.md recovery procedures with manage_fast.py in each and distinct log names. Confirm existing controllers and their children are no longer running before restarting. Both retain 800-sweep blocks, a 100,000-sweep target per start at 4,096, and the original measurement schedule. No extension or larger-size job is scheduled.
