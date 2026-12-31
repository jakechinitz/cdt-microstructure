# How strong is gravity in the simulated universes?

31 December 2026. Every reading we have at r = 3 and r = 5, including the ones that do not count.

## What is measured

The theory gives a strength of gravity by counting: one bit per channel on a face. Call it G₀. The simulation gives a second value, from how strongly neighbouring layers of the universe resist having different volumes. Call it G_vol. **The test is whether the two agree:**

R = G_vol / G₀, passing between 0.80 and 1.25.

- The conversion is fixed in the paper (appendices J.11 and J.14). Nothing is tuned to make R = 1.
- The paper records the guess made before the first test: about 1.4, with disagreement thought more likely.
- A reading counts only if the web has one hump of allowed width that fits the expected shape, and the two halves of the window agree. Readings that fail these are shown and marked.
- This measures the stiffness of **volume**. It is not a force between two masses, and it does not detect gravitational waves.

## r = 3

| Web | Pieces | R | Error in ln R | Counts? |
| --- | ---: | ---: | ---: | --- |
| November A4 | 32,000 | **1.064** | 0.089 | **Yes. AGREE** |
| November A3 | 32,000 | 1.198 | 0.059 | No, drifting |
| November A6 | 32,000 | 1.027 | 0.062 | No, drifting |
| November A2 | 16,000 | 1.060 | 0.065 | Passes the checks, reported only |
| November A1 | 16,000 | 1.164 | 0.061 | No, drifting |
| November A5 | 64,000 | 0.893 | 0.054 | Passes the checks, reported only |
| Flat start, web 1 | 16,000 | 0.933 | 0.075 | No, drifting |
| Flat start, web 2 | 16,000 | 0.970 | 0.141 | No, drifting |
| **Flat start, web 1** | 32,000 | **0.820** | 0.079 | **Yes** |
| **Flat start, web 2** | 32,000 | **1.052** | 0.063 | **Yes** |
| **Both flat starts together** | 32,000 | **0.929** | **0.125** (spread) | **AGREE** |
| Low A | 32,000 | 1.280 | | No, drifting |
| Low B, stuttering | 32,000 | 1.011 | | No, drifting |
| High A | 32,000 | 1.149 | 0.064 | Yes |
| High B | 32,000 | 0.990 | | No, drifting |
| H1 | 260,000 | 1.046 | 0.058 | No, too wide for the rule |
| H2 | 260,000 | 0.958 | 0.023 | No, too wide for the rule |
| H3, stuttering | 260,000 | 1.062 | 0.054 | No, too wide and drifting |
| H4, stuttering | 260,000 | 0.860 | 0.029 | No, too wide for the rule |

The flat-start pair is the cleanest test: no hump was put in. The November webs were started from older webs. Low and High A and B were forked from the 32k flat pair, so they are not independent of it.

## r = 5

| Web | Pieces | R | Error in ln R | Counts? |
| --- | ---: | ---: | ---: | --- |
| November pilot | 16,000 | 1.51 | | Pilot |
| November pilot | 32,000 | 1.97 | | Pilot |
| Flat start, web 1 | 32,000 | **1.660** | 0.059 | Too wide for the first rule (NOT EVALUATED). Under the later width rule: **DISAGREE** |
| Flat start, web 2 | 32,000 | 2.632 | 0.083 | No, poor fit and drifting |

The later width rule was added after early widths had been seen, and is labelled a sensitivity test. The layer stiffness k₁ was about 0.020 to 0.023 in the r = 5 webs, against about 0.047 at r = 3.

We looked for a way out and did not find one: [diagnosis](<../five channels/GPT analysis/SECONDARY_GRAVITY_20261229_193936_098185/diagnosis/REPORT.md>), [bare and effective gravity](<../five channels/GPT analysis/Bare and effective gravity/RESULT.md>), [area against volume](<../five channels/GPT analysis/Area versus volume/RESULT.md>). November had already found the same: [fallback host](<../five channels/November/FALLBACK_HOST_R5_2026-11-19.txt>).

## How to read this

- **At r = 3 gravity agrees with the count to within about 20% in every window that counts.** r = 5 shows that the test can fail.
- **r = 3 was in the paper before gravity was tested** (16 October against November), as the smallest odd number above 1. The later return to r = 3, after r = 5 failed on gravity, was made knowing these results. So the November test was a test of the choice, and the December agreement confirms it from new starts.
- **Every formally counted reading is at 32,000 pieces.** A limit of large size has not been taken.
- The errors come from windows with slow memory. They may be too small.

Sources: [`Locked results`](<Locked results>) for the December r = 3 runs, [`H coarse gravity`](<H coarse gravity/REPORT.md>) for H1 to H4, the paper's table in J.14 for November.
