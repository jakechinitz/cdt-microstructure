# The five-channel model (r = 5)

**Closed on 29 December 2026. Gravity came out wrong.** The current model is [`three channels`](<../three channels/README.md>).

**How it ended.** Both flat starts, grown to 32,000 pieces, were smooth with one hump. But the strength of gravity was **1.66** times the predicted value in web 1, against a passing range of 0.80 to 1.25. Web 2 did not qualify (poor fit and drift).

- Under the width rule locked first, web 1 was too wide to count, so that verdict is NOT EVALUATED. Under the later rule ([`ADDENDUM_3`](rules/RULE_R5_ADDENDUM_3.md)), added after early widths had been seen, it is **DISAGREE**.
- November had already found the same at pilot level, 1.51 and 1.97 ([`FALLBACK_HOST_R5`](November/FALLBACK_HOST_R5_2026-11-19.txt)). That result was overlooked when r = 5 was proposed again on 27 December.
- Three ways out were tried: the smallest cut, bare against effective gravity, and area against volume. None closed the gap ([`GPT analysis`](<GPT analysis>)).
- As the rule said, 7 and 9 were not tried in its place.

**It also means r is not just the shape of the bricks.** Point 6 of section 2 said the physics should not depend on r. Gravity did.

All gravity readings are in [`GRAVITY.md`](<../three channels/GRAVITY.md>). Everything below is the snapshot of 29 December, 1 pm Eastern, kept as it was written.

## 1. The model

| Ingredient | Here | Ordinary CDT |
| --- | --- | --- |
| Piece | 4-simplex, read as five of the paper's four-faced cells meeting | The same shape |
| Weight | The paper's angle rule, full-turn amplitude ln 2 / 2π per channel | Einstein's action on the lattice |
| Couplings | **Both fixed by one odd whole number r** | Two free numbers, κ₀ and Δ |
| Slices | Follow from the edge lengths once r is 3 or more (section 2) | Put in |
| Shape of space and time | Three-sphere times a circle, chosen | The same |
| Total volume | Held near a target, κ₄ tuned to it | The same |
| Imaginary time | Used for the simulation | The same |

r is the number of area channels on a triangle with two time edges, when a space triangle has one. It sets the shape of the bricks:

- squared time edge over squared space edge: α = (3r² + 1)/4
- κ₀ + 6Δ = 2r ln 2

| r | α | κ₀ | Δ | Result |
| ---: | ---: | ---: | ---: | --- |
| 1 | 1 | 2 ln 2 | 0 | **Dropped.** See [`whole universe`](<../whole universe/README.md>) |
| 3 | 7 | 2.202053 | 0.326138 | The earlier registered runs. Gravity 1.064 ± 0.089 of the predicted value at 32k. Large runs stuttered and did not forget their starts |
| **5** | **19** | **3.421562** | **0.584985** | **Under test** |

Claude and GPT computed the r = 5 couplings separately, and they agree to 12 digits. At this point the simulated weight is an ordinary CDT weight. What is different is where its two numbers come from.

"Stuttering" means every second layer holds one giant point. It is the sign of the bad (bifurcation) phase of CDT.

## 2. The reasoning

1. **Equal lengths (r = 1) failed.** The slice-free model widened as it should up to 4,096 pieces. At 8,192 it stopped widening, and one run stuttered strongly. The paper had already placed this setting on the border of the stuttering phase.
2. **Its reason had also gone.** r = 1 was chosen so that one piece holds one event, using a reference volume that is not the paper's own event volume. With the right volume a piece holds only 0.25 to 0.44 events. ([`TICKS_PER_LAYER_CLAUDE.md`](reasoning/TICKS_PER_LAYER_CLAUDE.md))
3. **Slices are not an extra rule for r ≥ 3.** If pieces that cross layers are allowed, equal lengths are forced. If r is 3 or more, a triangle with one time edge cannot close, so those pieces cannot exist and layers follow. This is GPT's proof, given the channel rule and two edge lengths. ([`EDGE_RATIO.md`](<reasoning/Ratio from premises (GPT)/EDGE_RATIO.md>))
4. **r must be odd,** when a space face has one channel and there are no extra ports.
5. **Nothing in the theory picks r.** Both of us looked, separately, and found no premise that does. r = 5 was proposed after r = 1 and r = 3 were known, and with the published CDT phase map in view.
6. **How we read r:** the link length and the bare strength of gravity are the same at every r. So r is the shape of the bricks, a regulator choice, and the physics should not depend on it. The honest test is whether gravity comes out right at r = 5 with nothing adjusted.
7. **No search.** If r = 5 fails, 7 and 9 are not tried in its place. ([`RULE_R5.txt`](rules/RULE_R5.txt))

The connected-cell construction for five channels has a numerical rank check, not an exact proof ([`R5_AUDIT.md`](<reasoning/Ratio from premises (GPT)/R5_AUDIT.md>)).

## 3. Results so far

Stuttering score L: clean at 0.135 or less, failing at 0.165 or more.

### Older webs switched to r = 5 (64,000)

Four runs of 200,000 sweeps. **Undecided.** L = −0.03, 0.09, 0.151 and 0.146. No dead phase. The four share one ancestor, so they are not independent. Later, under a fixed-volume sampler, a rough one smoothed out within 50,000 sweeps (its snapshot score fell from 0.14 to 0.07).

### Flat starts, 16,000 pieces, 40 layers

Two seeds, no hump put in, 80,000 sweeps of settling and 200,000 measured. **No formal pass.**

| Second half | Web 1 | Web 2 |
| --- | --- | --- |
| Shape | Two humps, merging into one | One hump throughout |
| Width (predicted beforehand: 8.3 to 8.6 layers) | 5.56, still merging | 8.25 |
| Snapshots with a long enough thin stretch (95% needed) | 57% | 87% |
| Official L over the whole window | Not readable | Not readable |

- Web 1's losing hump once held 63% of the volume. It was at about 14% by the end, and it was gone after the web was grown to 32,000.
- Web 2 misses the thin-stretch mark because of small blips. With the line at 10% of the peak instead of 5%, every snapshot passes. **The mark was not changed.**

### Flat starts, 64,000 pieces, 80 layers

At 187,000 of 200,000 sweeps. Both are gathering slowly. Neither has a single clean hump. Expected to end undecided.

### Why merging is slow

- A layer-to-layer action fitted from snapshots gives Γ ≈ 53 and μ/Γ ≈ 0.7 to 0.9 in both 16k webs. Run on its own, from one hump, two humps or a flat start, it gives one hump 7.6 to 8.4 layers wide. GPT repeated the fit and the three starts.
- The busiest points stay busy for a long time. Of the 30 busiest, 92 to 93% still exist after 40,000 sweeps and 73 to 76% after 80,000, against 17% of all points after 4,000. Their neighbours do change: only about 8 to 11% are the same after 40,000 sweeps (GPT).
- This busyness fades more slowly in bigger webs, roughly in proportion to size, and no faster at r = 5 than at r = 3 at 64,000. **So independence has to come from separate starts, not from waiting.**

This makes a slow merger the likelier reading of web 1. It does not prove that the full webs reach a de Sitter equilibrium.

## 4. What is running

Both 16k webs have been grown to 32,000 pieces on the same 40 layers. After settling, 200,000 sweeps are measured. The gravity test for this pair was written and hashed before any measurement: [`RULE_R5_ADDENDUM_2_GROWN32_GRAVITY.md`](rules/RULE_R5_ADDENDUM_2_GROWN32_GRAVITY.md), with its scoring program locked in [`GROWN32_SCORER_LOCK.json`](rules/GROWN32_SCORER_LOCK.json).

- **Gravity:** measured over predicted strength between 0.80 and 1.25.
- **Width:** should grow by 1.19 (2 to the power ¼) when the size doubles. The expected error makes this a soft test, about 2 to 3 sigma.
- **Agreement:** the two webs began settling with widths of about 8 and 13 layers. They have to meet.

The older 32k starts (A4, A6) came from r = 3 runs and share an ancestor. They were withdrawn before launch.

## 5. What is not shown

- That gravity is right at r = 5.
- That the width grows at the de Sitter rate at r = 5.
- That every flat start ends as one hump.
- Why r should be 5.
- Gravitons. The volume test measures the strength of gravity, not waves.

## Folders

| Folder | Contents |
| --- | --- |
| [`reasoning`](reasoning) | How the edge lengths, slices and couplings follow, and what does not follow |
| [`rules`](rules) | Pass marks, written before the data they judge, with hashes |
| [`GPT runs`](<GPT runs>) | Run programs, plans and reports. [`Exchange/Fresh16k`](<GPT runs/Exchange/Fresh16k>) holds the flat 16k starts and the growth to 32k |
| [`Claude checks`](<Claude checks>) | Independent readings of the same runs |
| [`GPT analysis`](<GPT analysis>) | Why r = 5 gave 1.66, and the attempts to rescue it. Added 31 December |
| [`November`](November) | The first r = 5 test, from November. Added 31 December |
| [`engine/src`](engine/src) | The C++ geometry engine these runs use. `checkpoint.cpp` also needs nlohmann/json |

The full record, with failures and corrections, is [`checks/LOG.txt`](../checks/LOG.txt), from "TICKS PER LAYER" on. Raw run data, geometries, logs and compiled files are left out. The programs keep their original local paths, so they need editing to run elsewhere. In a few files a user name in a path was replaced by `user`. The rule files are byte for byte as hashed.
