# 32k local alternation history

Independent context for the two ordinary r = 3 lineages. Each 20k block uses 100 saved profiles. The locked verdict uses 500 profiles in the final 100k of measurement. Windows resetting at each phase are disjoint within a given duration. Different durations and offsets overlap. The rows remain correlated.

**Interim through 240k settling.** The frozen measurement window is still ahead.

## How much the 20k readings wander

| Phase | Web | Available | Min L | Median L | Max L | L above .135 | Moving-pattern veto |
|---|---|---:|---:|---:|---:|---:|---:|
| settle | 1 | 12/12 | 0.005 | 0.040 | 0.121 | 0 | 0 |
| settle | 2 | 12/12 | -0.019 | 0.078 | 0.116 | 0 | 0 |

L checks whether alternation found in one half of a block repeats in the other. A negative L indicates poor matching across halves. It does not establish that alternation is absent. The shuffle fraction compares the strength of the strongest local region with shuffled layer residuals. It is not the probability that the web is smooth. Layer numbers are zero-based and both endpoints included. A dagger flags the moving-pattern veto. All short readings are descriptive.

## Matched duration, 100k blocks

| Phase | Sweeps in thousands | Web 1 L | Layers | Shuffle | Web 2 L | Layers | Shuffle |
|---|---|---:|---|---:|---:|---|---:|
| settle | 0–100 | 0.012 | 15–22 | 0.9870 | 0.085 | 32–39 | 0.3060 |
| settle | 100–200 | 0.033 | 17–24 | 0.7160 | 0.068 | 36–3 | 0.5035 |

## Fixed 20k blocks

| Phase | Sweeps in thousands | Web 1 L | Layers | Shuffle | Web 2 L | Layers | Shuffle |
|---|---|---:|---|---:|---:|---|---:|
| settle | 0–20 | 0.011 | 15–22 | 0.9875 | 0.091 | 32–39 | 0.1860 |
| settle | 20–40 | 0.015 | 16–23 | 0.9670 | 0.107 | 33–0 | 0.2765 |
| settle | 40–60 | 0.014 | 15–22 | 0.8800 | 0.066 | 32–39 | 0.6895 |
| settle | 60–80 | 0.005 | 17–24 | 0.9410 | 0.093 | 33–0 | 0.2570 |
| settle | 80–100 | 0.024 | 12–19 | 0.9850 | 0.110 | 33–0 | 0.1440 |
| settle | 100–120 | 0.066 | 17–24 | 0.4520 | 0.116 | 36–3 | 0.1180 |
| settle | 120–140 | 0.055 | 17–24 | 0.7020 | 0.100 | 36–3 | 0.1140 |
| settle | 140–160 | 0.016 | 16–23 | 0.9465 | 0.066 | 36–3 | 0.5970 |
| settle | 160–180 | 0.073 | 20–27 | 0.3975 | 0.010 | 34–1 | 0.9640 |
| settle | 180–200 | 0.088 | 13–20 | 0.4910 | 0.044 | 34–1 | 0.9325 |
| settle | 200–220 | 0.121 | 13–20 | 0.1345 | 0.031 | 36–3 | 0.9290 |
| settle | 220–240 | 0.112 | 12–19 | 0.2200 | -0.019 | 33–0 | 0.9655 |

## Claude’s 20k offsets at a 239k cutoff

| Phase | Sweeps in thousands | Web 1 L | Layers | Shuffle | Web 2 L | Layers | Shuffle |
|---|---|---:|---|---:|---:|---|---:|
| settle | 19–39 | 0.016 | 16–23 | 0.9615 | 0.109 | 33–0 | 0.2450 |
| settle | 39–59 | 0.014 | 18–25 | 0.9010 | 0.062 | 32–39 | 0.6965 |
| settle | 59–79 | 0.002 | 17–24 | 0.9660 | 0.092 | 33–0 | 0.2710 |
| settle | 79–99 | 0.026 | 12–19 | 0.9890 | 0.108 | 33–0 | 0.1505 |
| settle | 99–119 | 0.039 | 17–24 | 0.8535 | 0.113 | 36–3 | 0.1260 |
| settle | 119–139 | 0.056 | 17–24 | 0.6965 | 0.101 | 36–3 | 0.0900 |
| settle | 139–159 | 0.033 | 16–23 | 0.9335 | 0.068 | 36–3 | 0.5600 |
| settle | 159–179 | 0.073 | 17–24 | 0.4035 | 0.014 | 34–1 | 0.9730 |
| settle | 179–199 | 0.061 | 13–20 | 0.5330 | 0.044 | 34–1 | 0.9295 |
| settle | 199–219 | 0.120 | 13–20 | 0.1445 | 0.031 | 36–3 | 0.9245 |
| settle | 219–239 | 0.116 | 12–19 | 0.1935 | -0.029 | 35–2 | 0.9910 |

The 239k reading shifts the block boundaries by 1,000 sweeps relative to the 240k reading. These are two views of much the same data. The first 60k of settling includes volume calibration. The signed history, exact shuffle fractions, U, U2 and any missing readings are saved in the companion CSV. The locked marks and the production files are unchanged.
