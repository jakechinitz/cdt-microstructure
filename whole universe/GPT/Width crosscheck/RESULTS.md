# Concentration and the width of the main peak

December 27, 2026. Independent diagnostic using the saved period-ten histories. No changes to the larger experiment.

**Finding.** The volume is more concentrated at 1,024 than in the available 512 runs. The contiguous peak at half height does not show the same narrowing. The saved data leave the de Sitter scaling question open.

## Why the measurements can disagree

For interval volumes V, background b and ten intervals, the participation count is

    W = (Σ(V−b))² / Σ(V−b)² = 10 (mean(V)−b)² / ((mean(V)−b)² + variance(V)).

This is a concentration statistic. Shuffling the ten volumes preserves W exactly. A change in peak contrast can change W at fixed peak width. In particular, the interpretation as an effective number of occupied intervals requires nonnegative weights.

The registered background of 20 is above the observed minimum. In the original Long mixed run file thin_0033340.bin at sweep 34,000, the signed mesh gives the ten counts

    296   239   76   71   50   25   16   34   41   176

The counts sum to 1,024 and equal the .vol record. The reconstructed period is ten. The independent signed cone, orientation and paired incidence checks passed. This establishes that 16 is possible. The theoretical lower bound remains open. About 17–20% of retained snapshots have at least one count below 20. Retain the prespecified statistic for comparability and label 20 as a reference. Clipping negative excesses to zero changed W by at most 0.023 in the three group averages.

## Comparison

Last two thirds per chain, equal weight per chain, four chains per row. Peak width is in intervals. For each snapshot take the connected arc around the largest peak above the midpoint between the maximum and minimum, interpolating at both crossings on the circle. Average widths over tied global maxima. No centring or fixed background enters. Adjacent correlation is the cyclic lag-one autocorrelation of the ten volumes after subtracting their mean.

| Saved group | W at b=20 | W at b=16 | W at b=0 | W at each snapshot minimum | Peak width | Shuffled width | Adjacent correlation |
|---|---:|---:|---:|---:|---:|---:|---:|
| 512 ordinary | 6.85 | 7.32 | 8.49 | 6.20 | 2.66 | 1.93 | 0.30 |
| 1,024 mixed | 5.40 | 5.62 | 6.39 | 4.97 | 2.86 | 1.63 | 0.60 |
| 1,024 relocation | 5.62 | 5.84 | 6.58 | 5.17 | 3.02 | 1.72 | 0.58 |

Using only the last half changes the peak widths to 2.68, 2.89 and 3.00. Shuffled adjacent correlations are between −0.12 and −0.11. A synthetic ten-bin cosine-cubed peak with support half-widths 2.5, 3.0, 3.6 and 4.32 gives measured half-height widths 2.18, 2.58, 3.07 and 3.65, averaged over sub-interval offsets. This is a direction check, with no calibration to simulation results.

The available 512 data are the four roughly 14,000-sweep chains from Start agreement check/data.tar.gz, reconstructed from every twentieth sweep. The 1,024 runs use 100,000 sweeps per chain, saved every ten. I cannot reproduce the quoted 512 value of 6.27 using b=20 on this archive. Check which 512 records and window were used before quoting a size ratio. The runs differ in sampling and length and missed their full convergence gates. The small upward difference in connected width is descriptive and does not establish a growth exponent.

For the two larger starts, keep the original W test. Check agreement separately for connected width and adjacent correlation before interpreting their size trends. A rise in spatial ordering can coexist with increasing concentration. No result for the larger sizes is inferred here.

Files are comparison.csv, read_histories.py, width.py and witness.py. The first script reads the signed 512 archives into small.csv and checks sample phases against the other reader. The second computes the table and controls. The third verifies the low-volume example. Use a fresh sibling folder for a full replay to preserve existing outputs.
