# The three-channel model (r = 3)

**This is the current model.** Snapshot of 31 December 2026, evening. A pair of 64,000-piece runs is still going, so nothing below includes them.

**Where it stands:** universes that start completely flat form one hump by themselves, with about the right strength of gravity. One of them has passed every check we wrote down in advance. The model sometimes "stutters". So far we have found no large-scale harm from that. **r = 3 is an assumption, not a derived number.**

"Stuttering" means every second layer holds one giant, over-connected point. It is the sign of what CDT calls the bifurcation phase.

## 1. The model

It is the same as [`five channels`](<../five channels/README.md>), with a different whole number.

| | Value |
| --- | --- |
| Channels on a space triangle | 1 |
| Channels on a triangle with two time edges | **r = 3** |
| Squared time edge over squared space edge | α = (3r² + 1)/4 = 7 |
| Couplings that follow | κ₀ = 2.202053, Δ = 0.326138 |

At this point the simulated weight is an ordinary CDT weight. What differs is where its two numbers come from: one whole number instead of two free dials. We still choose the size, the shape of space and time (three-sphere times a circle) and the way the volume is held.

**The postulate:** a face with time edges carries three channels, the smallest odd number above that of a space face. Six ways of deriving it were tried on 31 December, and none worked. They are kept in [`Deriving r/NOTE.md`](<Deriving r/NOTE.md>), with GPT's three audits beside it. What survived is why r must be odd: r = 1 + 2g, where g counts the extra cells per time face.

It should be called a postulate and not a regulator choice, because gravity came out differently at r = 5.

## 2. Gravity

Measured over predicted strength. The passing range, 0.80 to 1.25, was fixed before measuring. All the numbers, with every exclusion, are in [`GRAVITY.md`](GRAVITY.md).

| r | Webs | Result |
| ---: | --- | --- |
| **3** | Two flat starts, 32,000 pieces | **0.82 and 1.05. Together 0.93, spread 12%. AGREE** |
| 3 | November run, 32,000 pieces | 1.06 ± 0.09. AGREE |
| 5 | Flat start, 32,000 pieces | 1.66. DISAGREE |

## 3. Flat starts, r = 3

Stuttering score L: clean at 0.135 or less, failing at 0.165 or more. Width is in layers.

| Web | L | Width | Gravity | Verdict |
| --- | ---: | ---: | --- | --- |
| 16k, web 1 | −0.01 | 8.0 | 0.93, not counted (drift) | No pass |
| 16k, web 2 | Not readable | 7.8 | 0.97, not counted (drift) | No pass |
| **32k, web 1** | **0.085** | **9.7** (9.5 expected) | **0.82, counts** | **Passes everything** |
| 32k, web 2 | 0.160 | 12.2 (9.3 expected) | 1.05, counts | No pass, stuttering |

The two 32k webs disagree on width, so this is not yet proof that they sample one equilibrium. A fitted layer model suggests that single snapshots of one web wander by about ±1.8 layers.

**Four more paths** were then forked from those two webs, two from a calm moment and two from a stuttering one ([report](<Locked results/four_paths_32k_REPORT.md>)):

| Path | Started | Final L | Gravity |
| --- | --- | ---: | --- |
| Low A | calm | 0.014 | 1.28, not counted (drift) |
| Low B | calm | **0.185** | 1.01, not counted (drift) |
| High A | stuttering | 0.040 | 1.15, counts. The width still drifts |
| High B | stuttering | 0.084 | 0.99, not counted (drift) |

Both stuttering starts calmed down. One calm start began to stutter and kept it for the last 80,000 sweeps. So r = 3 can build stuttering by itself, and at this size it can also lose it.

## 4. Does stuttering matter?

Four older webs of 260,000 pieces, all at r = 3. H1 and H2 are calm. H3 and H4 stutter. Marks were written before each new test marked *.

| Check | H1 | H2 | H3 | H4 | Reading |
| --- | ---: | ---: | ---: | ---: | --- |
| Our stuttering score L | 0.106 | 0.111 | 0.214 | 0.264 | |
| CDT's own number, OP₂ over N₄₁ | 1.09% | 1.15% | 1.61% | 2.79% | Same order |
| Gravity (none formally counts) | 1.05 | 0.96 | 1.06 | 0.86 | No consistent shift |
| Spectral dimension, from inside the hump * | 4.04 | 4.25 | 4.04 | 4.14 | Same |
| Unevenness between layers, staying in a layer * | 4.9 | 4.9 | 8.7 | **13.1** | **Warning** |
| The same points, through all of spacetime * | 0.7 | 0.6 | 0.6 | 0.8 | Washes out |
| How much the view differs from place to place * | reference | reference | 0.99 to 1.03 | 0.99 to 1.03 | Same |

Unevenness is in log percentage points, first set of four snapshots. The place-to-place row is the ratio to the calm webs, with paths in both time directions. Following forward time links only, it reaches 1.09 in H4, against a limit of 1.25. Second sets of snapshots gave the same verdicts.

**What this shows:** in these webs, stuttering changes the small-scale pattern and leaves the large-scale measures we tried about the same.

**What it does not show:**

- That stuttering is harmless. The four webs share ancestors, had not forgotten their starts, and are only four.
- That they are "in the bifurcation phase". OP₂ has no pass line, and we have not located the transition for this ensemble.
- A four-dimensional limit. The dimension is a peak at one range of scales, not a plateau.
- That giant points are harmless. With paths in both time directions, a start near one reaches 1.5 to 1.6 times more of the universe, in calm and stuttering webs alike.
- Anything about signals. Paths may run both ways in imaginary time.
- OP₂ and L use the same input, so their agreement checks our score and not the physics. They can also disagree: the two 32k parents had L = 0.10 and 0.18 with OP₂ = 2.80% and 2.85%.

**The moving border.** Published CDT fits put the edge of the stuttering phase at Δ ≈ 0.20 for 32,000 pieces, 0.28 for 64,000, 0.33 near 112,000 and 0.39 for 260,000. Ours is fixed at 0.326. So bigger webs should end up past the edge. Whether they are still good universes there is the main open question.

Older 64k webs at other values of Δ give OP₂ = 4.2% (0.15), 3.2% (0.21), 3.1% (0.27) and 1.8% (0.40). At r = 3 they gave 2.4% and 2.2%.

Reports: [`H coarse gravity`](<H coarse gravity/REPORT.md>), [`H1-H4 archive reassessment`](<H1-H4 archive reassessment/REPORT.md>), [`H spectral dimension`](<H spectral dimension/REPORT.md>), [`H hump and distance`](<H hump and distance/REPORT.md>) with [`ROUTES.md`](<H hump and distance/ROUTES.md>) and [`OBSERVERS.md`](<H hump and distance/OBSERVERS.md>), [`CDT bifurcation comparison`](<CDT bifurcation comparison/REPORT.md>).

## 5. The microscopic labels

The runs leave out the seven-valued labels on cell faces. In the paper's selected vacuum rule their sum is already inside the weight, so nothing is missing. If neighbouring cells were made to share labels as a further assumption, the geometry would change, but not in a way that suppresses stuttering in our saved webs. See [`Label trace and geometry`](<Label trace and geometry/REPORT.md>) and [`Matched label weights`](<Matched label weights/RESULT.md>).

## 6. Gravitational waves: not measured

There is **no detection of gravitational waves or gravitons here.**

- A first detector on spherical webs failed: its map of space worked on 0 of 24 slices. A local version could not reliably name a planted wave ([`Spherical wave check`](<Spherical wave check/REPORT.md>)).
- A detector on torus-shaped webs passed its offline checks: directions on 48 of 48 layers, all five shape changes, and known stiffness ratios ([`Torus shape stiffness`](<Torus shape stiffness/CHECKS.md>)). It has not been used on webs with the right density. The next step is to see whether torus webs reach that density at all.

## 7. What is running

Both 32k parents are being grown to 64,000 pieces: 600,000 sweeps of settling, then 200,000 measured. The question is whether stuttering becomes more frequent, stronger or longer lasting. The marks were written before any 64k data: [`RULE_64K.md`](<Three channels grown 64k/RULE_64K.md>). Two warnings, also written beforehand: 64,000 is still on the calm side of the published edge, so a clean result does not test the crossing. And gravity may be excluded because 40 layers is tight for that size.

## Folders

| Folder | Contents |
| --- | --- |
| [`Locked results`](<Locked results>) | The scorer's own output for the 16k pair, the 32k pair and the four paths |
| `Three channels flat pair`, `... grown 32k`, `... opposite 32k`, `... 64k draft`, `... grown 64k` | Rules, run programs and readings, in order |
| [`Deriving r`](<Deriving r>) | The six attempts to derive r = 3 |
| [`R3 collective moves`](<R3 collective moves>) | A faster version of the same engine, checked move by move against the old one |
| Other folders | Named in the sections above |

Files that start with `claude_` are Claude's checks. Most of the rest is GPT's. The full record, with failures and corrections, is [`checks/LOG.txt`](../checks/LOG.txt).

Raw data, geometries, large tables, run logs and compiled files are left out, so some links inside the notes point to files that are not here. Programs keep their original local paths. A user name in paths was replaced by `user`. That changes the text of a few locked plan files, so the hashes of `PRELAUNCH.json` and `PLAN.json` in the `Three channels` folders refer to the originals.
