# Locked review of the four 32k continuations

31 December 2026. All four paths finished at sweep 200,000. The opposite-start queue reported completion at 14:19 Eastern with an empty error log. The signed-off design and on-disk PLAN.json both hash to 9e7db3369a72f7e1febb4e44c875b8029c5851fda3795f139bcbfc2713d062d6. All registered input hashes, the completed profiles hash, the last checkpoint manifest and its four packed state hashes checked out. The locked scorer saved all 40 short blocks and both halves per path.

| Path | First to last 100k L | Final class | Mean width | Shape drift | J.11 R | Gravity exclusions |
|---|---|---|---:|---|---:|---|
| LowA | .069 to .014 | low | 12.650 | width, layer, point | 1.280 | s0t, xi |
| LowB | .098 to .185 | high | 9.942 | width | 1.011 | k1 |
| HighA | −.037 to .040 | low | 11.740 | width, layer, point | 1.149 | none |
| HighB | .080 to .084 | low | 11.466 | width, layer | .990 | s0t |

Each final window had one hump, 100% thin stretch clearance at the 5% threshold and full classification coverage. Exclusions refer to the gravity fit half comparisons. Only HighA has an eligible gravity estimate, with sigma ln R of .064. Its separate width drift remains. There is no eligible high group for a high versus low gravity and width comparison.

All four confirmed low by 40k. LowA and HighB stayed low for all ten blocks. HighA ended with a single intermediate block. LowB went from three low to three intermediate to four high, confirmed high by 160k and still high at the end. Its final shuffle fraction was .037 and the veto flag prevents a clean reading. No within-path sustained return from high occurred. The lower parent produced 4/20 high blocks and the higher parent produced 0/20. Short blocks share memory. The divergent siblings show why these two histories cannot set equilibrium odds.

The two original 200k parents remain the 64k references. For 312558 the warnings begin at 2 high blocks, median L .09884 and 40k consecutive high sweeps. For 332639 they begin at 6, .19210 and 80k. Use unrounded values in the [locked rule](../Three%20channels%20grown%2064k/RULE_64K.md) and [baseline](../Three%20channels%2064k%20draft/BASELINE_32K.json). No parent substitution or score change.

[Plan](../Three%20channels%20opposite%2032k/PROTOCOL.md) · [Original report](file:///C:/cdt_phase_test/ordinary3_Opposite32k01/REPORT.md) · [Raw diagnostics](file:///C:/cdt_phase_test/ordinary3_Opposite32k01/results.json)
