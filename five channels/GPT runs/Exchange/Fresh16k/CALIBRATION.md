# 16k frozen pilot result

Both 3,200-sweep calibration histories completed, including all link and geometry audits. No 16k production was launched. The validation scripts in this directory reproduce the reported numbers from blocks.jsonl. All 64k settings and running files were left alone.

The two-stage protocol in PLAN.md gave κ₄ = 1.0451969462762551. The earlier 64k setting was 1.0201344462762552. κ₀ = 3.4215623928143537, Δ = 0.5849849021308499, ε = 0.001, gate off and both helper coefficients zero. A 16k reference sweep uses 28,160 proposals. A four-sweep block uses 112,640.

| Quantity | fresh16171 | fresh16399 |
|---|---:|---:|
| Average applied κ₄ in calibration | 1.033959 | 1.056434 |
| Average N41 over subsequent 800 sweeps | 15,986.09 | 15,989.61 |
| Deviation from target | −0.087% | −0.065% |
| Mean N32 in first 400 validation sweeps | 12,974 | 13,899 |
| Mean N32 in last 400 validation sweeps | 12,075 | 13,061 |

The engineering tolerance for holding the volume passed. Both measured means lie below 16,000, with a systematic offset larger than the roughly one-piece batch standard errors. Nonstationarity makes those errors descriptive. The calibration itself was moving. The first and last 400-sweep pairs of estimates averaged 1.05832 and 1.03246. The measured drift is recorded without changing the estimator after looking.

The action contains κ₄ times (N41 + N32). At fixed N41 a change of 0.02506 in κ₄ changes the log weight difference between two configurations differing by 100 N32 pieces by about 2.51. This does not predict the equilibrium shift. It explains why holding N41 tightly is insufficient evidence that the 16k and 64k ensembles represent the same physics.

Use frozen16.json as the recorded pilot input. Before interpreting a production comparison, check whether independently calibrated, later blocks stabilize at a common volume coefficient and whether the N32 fraction stops drifting. Do not choose the coefficient by looking at the hump. The two new seeds are untouched by the calibration, which read them into memory with separate random streams.
