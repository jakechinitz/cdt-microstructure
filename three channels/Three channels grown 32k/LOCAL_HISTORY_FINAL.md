# 32k local alternation history

Independent context for the two ordinary r = 3 lineages. Each 20k block uses 100 saved profiles. The locked verdict uses 500 profiles in the final 100k of measurement. Windows resetting at each phase are disjoint within a given duration. Different durations and offsets overlap. The rows remain correlated.

## Locked results

| Web | L | Veto | Width | R estimate | Gravity exclusion | Overall pass |
|---|---:|---|---:|---:|---|---|
| 1 | 0.085 | False | 9.678 | 0.820 | none | True |
| 2 | 0.160 | True | 12.226 | 1.052 | none | False |

Source file C:\cdt_phase_test\ordinary3_Grown32k01\score_20261231_014014_954857\results.json. An excluded R has no gravity verdict. See the source file for all checks.

## How much the 20k readings wander

| Phase | Web | Available | Min L | Median L | Max L | L above .135 | Moving-pattern veto |
|---|---|---:|---:|---:|---:|---:|---:|
| settle | 1 | 15/15 | 0.005 | 0.066 | 0.131 | 0 | 0 |
| settle | 2 | 15/15 | -0.019 | 0.066 | 0.116 | 0 | 0 |
| measurement | 1 | 10/10 | 0.007 | 0.069 | 0.155 | 2 | 1 |
| measurement | 2 | 10/10 | 0.064 | 0.162 | 0.206 | 6 | 6 |

L checks whether alternation found in one half of a block repeats in the other. A negative L indicates poor matching across halves. It does not establish that alternation is absent. The shuffle fraction compares the strength of the strongest local region with shuffled layer residuals. It is not the probability that the web is smooth. Layer numbers are zero-based and both endpoints included. A dagger flags the moving-pattern veto. All short readings are descriptive.

## Matched duration, 100k blocks

| Phase | Sweeps in thousands | Web 1 L | Layers | Shuffle | Web 2 L | Layers | Shuffle |
|---|---|---:|---|---:|---:|---|---:|
| settle | 0–100 | 0.012 | 15–22 | 0.9870 | 0.085 | 32–39 | 0.3060 |
| settle | 100–200 | 0.033 | 17–24 | 0.7160 | 0.068 | 36–3 | 0.5035 |
| settle | 200–300 | 0.039 | 17–24 | 0.2595 | 0.043 | 38–5 | 0.7160 |
| measurement | 0–100 | -0.004 | 18–25 | 0.9055 | 0.116 | 33–0 | 0.0130 |
| measurement | 100–200 | 0.085 | 14–21 | 0.0850 | 0.160† | 32–39 | 0.0035 |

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
| settle | 240–260 | 0.097 | 19–26 | 0.2710 | 0.063 | 38–5 | 0.4800 |
| settle | 260–280 | 0.112 | 18–25 | 0.0990 | 0.049 | 38–5 | 0.6370 |
| settle | 280–300 | 0.131 | 17–24 | 0.0145 | 0.050 | 38–5 | 0.7145 |
| measurement | 0–20 | 0.102 | 18–25 | 0.2660 | 0.075 | 33–0 | 0.0595 |
| measurement | 20–40 | 0.007 | 16–23 | 0.8535 | 0.178† | 32–39 | 0.0020 |
| measurement | 40–60 | 0.039 | 18–25 | 0.7385 | 0.177† | 36–3 | 0.0080 |
| measurement | 60–80 | 0.010 | 14–21 | 0.8610 | 0.082 | 37–4 | 0.1885 |
| measurement | 80–100 | 0.074 | 15–22 | 0.4890 | 0.130 | 33–0 | 0.0720 |
| measurement | 100–120 | 0.133 | 15–22 | 0.2295 | 0.206† | 32–39 | 0.0180 |
| measurement | 120–140 | 0.155† | 14–21 | 0.0480 | 0.163† | 32–39 | 0.0035 |
| measurement | 140–160 | 0.143 | 14–21 | 0.0125 | 0.180† | 32–39 | 0.0020 |
| measurement | 160–180 | 0.056 | 14–21 | 0.5780 | 0.161† | 32–39 | 0.0520 |
| measurement | 180–200 | 0.063 | 14–21 | 0.5085 | 0.064 | 33–0 | 0.5635 |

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

![20k history](LOCAL_HISTORY_FINAL.png)
