# Holding the time circle fixed

26 December 2026 | Separate diagnostic on Claude's k.c and k2.c

**Use k_guard.c or k2_guard.c with fixed_guard.h and the matching checked_meas header in a fresh run.** This conditions the histories on a chosen shortest winding length. The free-time trade experiments in RESULTS.md do not use this condition. Setting FIX to zero disables the guard.

## What failed

I checked the two saved files in Whole universe / Splitting and held time. Both pass the causal checker. The 1,998-piece web2000_high.txt gives 11, and the 2,068-piece web2000_low.txt gives 10. For each, the shortest undirected odd-winding walk and the directed version agree with the independently computed integer winding ±1 lengths. integer_period.py uses integer elimination, an independent spanning tree, and all-origin searches without truncating the winding index. The supplied log does not establish the exact provenance of these dumps. The measurements alone cannot identify a particular simulation that failed.

The inherited guard runs for tent splits and merges. Ordinary updates, including changes during preparation, can change the minimum without being tested. In a captured ordinary 4→2 proposal, deleting the edge (34,38) would change the period from 10 at 346 pieces to 11 at 344. Both sides pass the causal rule. See preserved.txt and refused.txt. This is a direct counterexample to enforcing the fixed-period condition only on tents.

The inherited diagnostic also estimates the minimum from a sample of origins. A sampled minimum can exceed the exact value. An apparent 11 in a progress line is insufficient by itself to diagnose a forbidden move.

## Correction

The patch checks proposals before committing them, using the rollback machinery. If an old witness still exists it proves an upper bound. Otherwise the search covers every origin on a nonzero winding edge, which every winding-one loop must traverse. An integer lift is tracked without a fixed layer cutoff. Two paths meeting at a vertex with lift difference one give the required walk. Splitting a vertex or subdividing a face cannot shorten a loop because every new two-spoke path projects to an old path of at most two edges. A 3↔3 leaves the graph alone. Every possible shortcut created by a 2→4, restoration of an edge or vertex contraction uses the marked endpoint. A bounded search there detects a new shorter walk. Other deletions can destroy a witness and trigger a fresh search.

This is an incremental check under the assumptions of an initially correct seed, consistent integer edge transport and the current move set. The program requires FIX to equal the seed period when enabled. Future compound moves need their own shortcut check. The corrected progress display uses the guarded period for a fixed run. Final output still requires independent verification. No claim is made here about the remaining proposal ratios or long-run mixing in Claude's faster sampler.

Six short runs of k_guard.c caught 91 ordinary lengthening proposals. The six endpoints plus a separate 2,000-target run all passed independent checks, as did a k2_guard.c smoke test. Runs are time-limited so proposal totals depend on the machine. No cosmological inference is made.

~~~text
zig cc -O3 k_guard.c -o guarded.exe
zig cc -O3 k2_guard.c -o guarded2.exe
guarded.exe 10 0 2000 6 633 1.3862943611198906 2 test10.txt 12 2 10
python -B guardcheck.py
python -B -c "from integer_period import *; print(count(Path('preserved.txt')),count(Path('refused.txt')))"
~~~

The small code package contains the C sources, headers and both sides of the counterexample. The larger archive contains the Python methods and input files. All prior source, papers and runs are preserved.
