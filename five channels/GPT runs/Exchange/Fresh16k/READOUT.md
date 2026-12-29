# Fresh universes, 16k preparation and 64k cross-checks

29 December 2026. The two 64k ordinary continuations keep their existing protocol. The new 16k check changes size and period at once. It can test sensitivity to the smaller ring and provide a preliminary scaling comparison. It cannot replace the registered 32k to 64k comparison or isolate the effect of period alone.

## Do rival peaks explain the slowdown?

The same layers were followed in the ordinary data, using three adjacent nine-layer windows centered separately at 2, 21 and 50. These locations were suggested after viewing data. Results are descriptive.

| Fresh 1 interval | Near 2 | Near 21 | Near 50 | Fullest 20 layers anywhere |
|---|---:|---:|---:|---:|
| 50–75k | 14.4% | 20.9% | 9.0% | 37.5% |
| 75–100k | 16.5% | 20.5% | 10.0% | 35.7% |
| 100–125k | 13.2% | 22.4% | 11.8% | 36.4% |
| 120–125k | 11.4% | 24.1% | 10.1% | 38.3% |

A local peak got stronger. There is still a lot of volume elsewhere. No unique merger mechanism or eventual winner follows. Fresh 2's fullest 20 grew from 40.7% to 53.9% comparing 50–75k with 100–125k. The latest 5k reached 55.6%. See peaks64.py and peaks64.json. Stuttering remains a separate test.

I also checked the old data in Main continuation/data/even4096_*.vol. Normalizing columns 6–15 and computing 1/sum(p²), the mean effective layers went from 9.57 over 40–50k to 8.43 over 60–70k and 5.98 over 70–80k. A late transition happened there. Main continuation/RUN.md identifies a different weight, equal lengths, paired contacts and ten intervals. This is an example of delayed concentration, with no quantitative prediction for the current dynamics.

## Room on the ring

The projected 16k span assumes the scaling under test. With the threshold fixed in PLAN.md, all 125 sampled profiles of each inherited reference leave at least 17 layers spare, with medians 22 and 23. The ten-piece minimum is subtracted. The 1% sensitivity check includes isolated small peaks across most of the original ring and fails. A clean thin region must be verified on the real geometry after it concentrates. A uniform start intentionally has no thin region.

## Fresh data

Two distinct boundaries of four-dimensional boxes, triangulated, subdivided and extended periodically by the same construction as the 64k starts. Original audit reports, seed hashes, disposable calibration streams and reference sweep definitions are saved here. All 40 layers have N41 = 400. Seeds fresh16171 and fresh16399 have 2,480 and 2,160 vertices respectively. The ordinary validated geometry library supports 40 layers. The old 80-layer driver.init convenience wrapper rejects them. Load the geometry through driver.load_start as in build16.py. No production histories were requested here.

Use the fixed numbers and independent measurement seeds in frozen16.json only with the qualifications in the calibration report. Recompute checks with python -B verify16.py. Do not use a smoothness or gravity result to choose the volume coefficient.
