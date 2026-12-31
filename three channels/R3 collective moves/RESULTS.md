# r = 3 collective moves and ordinary speed

30 December 2026. Use the accelerated ordinary implementation for a future separately registered run after validating its launcher. Keep the collective transfers experimental. No production settings or files changed.

## Results

Each number is movement per second relative to accelerated ordinary moves on the same data, except the ordinary speed row. Larger is better. The first screen used two completed 16k starts, each reset 16 times for 12 ordinary sweeps. The second used two saved 32k states, each reset eight times for 32 ordinary sweeps.

| Size and addition | Broad volume | All layers | Layer peaks | Original 30 |
|---|---:|---:|---:|---:|
| 16k spatial | 0.86 | 0.90 | 0.91 | 0.91 |
| 16k temporal | 0.79 | 0.86 | 0.90 | 0.85 |
| 16k both | 0.76 | 0.77 | 0.92 | 0.83 |
| 32k both | 1.08 | 0.71 | 0.66 | 0.66 |

The two transfers at 32k completed 361,519 spatial and 33,956 temporal relocations. The 95% paired bootstrap intervals for the combined relative rates were 0.62–2.13, 0.50–1.01, 0.48–0.88 and 0.46–0.89 respectively. Neither the 1.5× broad-profile threshold nor the peak and profile safeguards passed. All 30 initial giants survived every short trial across all arms. This leaves long-time memory open. The cost of many accepted relocations mostly buys changes away from these giant vertices.

## Ordinary acceleration

The first implementation ran 1.35× as fast at 16k, 95% interval 1.14–1.61. The second implemented extra early rejection certificates. It ran 1.96× as fast at 32k, 1.74–2.24, across 16 timing pairs. The separate per-input speedups were 2.21 and 1.77. These are proposal-loop timings with normal system load. The two versions were tested at different sizes. No speedup at 260k has been measured.

The final shadow tests checked 1,689,600 ordinary proposals across four inputs. Forced inverse trials checked 12,075 spatial pairs and 782 temporal pairs, with full geometry audits. The final 32k benchmark also verified ordinary random-state and observable agreement for every timing pair.

A second test replayed ordinary3_Grown32k01 settling sweeps 30,001–31,000 on each input with the saved 30,000 geometry, stream and logged settings. All 112,640,000 proposals in the two paths led to matching per-sweep counts, every four-sweep profile and move table, both final RNG states, and both complete packed geometry arrays. Both audits passed. Compute times were 60.45 and 65.24 seconds versus 107.99 seconds on the original simultaneous production block. This comparison includes the production checkpoint overhead only on the original side and job contention differed. It is a cross-check, not a controlled end-to-end speed estimate.

## Scope

The new ordinary code uses the same Markov transitions and therefore retains the same memory measured in sweeps. The increase is in sweeps per wall second. The live runs continued on the registered executable. Extra test workers temporarily shared CPU time with them. No causal conclusion about stuttering or de Sitter follows from these timings.

See [plan](PLAN.md), [method and reproduction](METHOD.md), [ordinary adapter](fast.py) and [checkpoint replay](replay32.jsonl).
