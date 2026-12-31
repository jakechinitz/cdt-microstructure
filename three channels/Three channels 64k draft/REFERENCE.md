# Reference for the proposed 64k check

Both original geometry files, their manifest and the complete measurement profile matched the hashes for ordinary3_Grown32k01. The final 100k scores reproduced exactly. The following table was computed after writing the proposed effect thresholds. The earlier parent outcomes and interim fork data were already known. This is a draft, with no production registration.

| Original 32k lineage | High blocks | Median L | Longest high stretch | Final 100k L | Coverage |
|---|---:|---:|---:|---:|---:|
| 312558 | 0/10 | 0.06884 | 0 | 0.08480 | 100% |
| 332639 | 4/10 | 0.16210 | 40,000 sweeps | 0.15955 | 100% |

At 64k the corresponding warning levels would be 2 and 6 high blocks, median L of at least 0.09884 and 0.19210, or longest observed runs of at least 40,000 and 80,000 sweeps, respectively. Compare using unrounded values. These are relative-change warnings, separate from the absolute low and high marks. A relative increase from a low baseline can remain in the low band. The longest run and frequency statistics are correlated.

The four follow-up paths forked 20,000 sweeps before these checkpoints. Their final reports belong to C:/cdt_phase_test/ordinary3_Opposite32k01. They cannot supply four independent starts. The original 32k comparisons remain fixed regardless of those results.

[Draft protocol](RULE_64K_DRAFT.md) · [Physical input](POSTULATE.md) · [All reference blocks](BASELINE_32K.json) · [Read-only calculator](baseline.py)
