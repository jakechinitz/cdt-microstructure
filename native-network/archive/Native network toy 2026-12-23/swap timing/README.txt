SWAP TIMING RUNS. Made 24 Dec 2026.
1_START.bat   starts everything, or resumes after a pause. Self test first; if that fails nothing starts.
2_PAUSE.bat   saves and stops. 3_STATUS.bat or STATUS.txt shows progress.
RULE_SWAP_TIMING.txt   the question, the rule and the pass marks, written before the runs.
runs\<name>\data.csv   numbers every half tick. webs.txt  one full web every tick. save.bin  resume point.
Uses half the processor threads (at most 12) at below-normal priority. Source: tools\web.c. Separate from the old CDT runs and touches none of them.
preview\  two short runs done by Claude in the cloud before these (K = 2, seed 11, 40 copies). Not part of the test.
