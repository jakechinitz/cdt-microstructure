# Can a growing web carry a wave and retain the input?

[Separate follow-up on Claude's forward-birth proof, with an exact two-channel example](BIRTH.md)

26 December 2026 · [Method and assumptions](METHOD.md) · [Original plan](PLAN.md) · [Confirmation](CONFIRM.md) · [Extension](EXTENSION.md)

**Yes in a model with extra local memory.** The split can preserve the full amplitude norm and be reversed locally. The visible field still develops excess short waves. The longer filter met the 5% tests on one new layout under both growth rules. It uses all 1,050 forward communication rounds in the proposed schedule.

Growth times, activation patterns and the scale history were supplied. The background comes from the earlier classical solver with Λ = 3. These tests address wave transport through a changing web. They leave open the origin of expansion, the availability of memory and the dynamics of the geometry itself.

## What comes back

The input of each splitting pair is spread over 54 child sites, using two orthogonal spatial patterns. Local rotations and exchanges then separate a visible wave from nine retained amplitudes per signal and site. Each release gets fresh empty slots. In real arithmetic the combined transformation is an isometry. Only the visible wave continues to propagate. [The circuit](circuit.py) and [the inverse test](rewind.py) implement this directly.

I ran a diagonal wave through four releases at width seven, layout 1201. I reversed the classical time steps, undid the local circuits and reconstructed the parent values, with the geometry sequence known. The same inverse was then applied with the records zeroed. Errors are relative to the starting array for each signal.

| [Reversal](rewind_20261226_134534_270099/) | Field, records kept | Momentum, records kept | Field, blank | Momentum, blank |
|---|---:|---:|---:|---:|
| Thresholds | 2.90 × 10⁻¹⁴ | 2.84 × 10⁻¹⁴ | 36.83% | 39.85% |
| Spreading seeds | 4.01 × 10⁻¹⁴ | 3.50 × 10⁻¹⁴ | 35.78% | 38.74% |

Blanking tests the specified inverse. It does not prove that every inverse of the visible field fails. The [first-split singular values](worst_20261226_134118_195822/) give minimum visible amplitude gains 0.00470 and 0.00162. For some inputs the record carries over 99.99% of the incoming squared norm. A visible-only decoder would amplify some perturbations substantially. The local construction is a replacement for the global polar transfer and differs strongly on those inputs.

## What travels

The width-45 tests evolve the visible projection of the circuit in double precision. The initial 182,250 sites end at 4,920,750 or 4,453,738 sites on layout 1209. The field is classical and passive. The narrow pulse starts at rest. The plane wave is a separate run.

| [New layout 1209](longer_20261226_134006_062298/), degree 31 | Thresholds | Spreading seeds |
|---|---:|---:|
| Pulse energy against matched fixed control | +3.72% | +3.14% |
| Smooth-band energy against fixed smooth band | −4.69% | −4.93% to −4.45% |
| Excess fast-band energy as share of fixed total | +8.42% | +7.59% to +8.07% |
| Diagonal field error at endpoint | 4.10% | 3.42% |
| Peak sampled diagonal error | 4.36% | 3.86% |

The excess fast energy partly cancels the smooth deficit. The fixed control has 0.368004 total energy, of which only 0.0000189 is fast. The threshold run ends at 0.381707, including 0.030991 fast. The new rule still creates appreciable short-wavelength structure. The target on smooth energy was met narrowly.

![Visible energy and stored fractions](signals.png)

The bars share the fixed total denominator. Whiskers show numerical spectral brackets for the mixed graph, not sampling uncertainty. On the right, each release starts a fresh record. The plotted fractions follow from the drop in squared field norm and momentum norm at the instant of transfer. They are not additive over time.

For the [mixed endpoint diagnostic](mixed_20261226_134424_838817/), 576 Lanczos steps bracketed the smooth energy between 0.349857 and 0.351623. At 384 steps the bracket still crossed the 5% limit. The fully refined control bracket contained its Fourier value at every tested order. Roundoff is outside the mathematical bounds. These are post-run measurements and cost no simulated propagation rounds.

## Keep the failed trial

| Degree | Layout | Threshold total error | Seed total error |
|---|---|---:|---:|
| 29 | 1207 | +4.77% pilot | +4.77% |
| 29 | 1208 | **+5.11% fail** | +4.43% |
| 31 | 1208 | +3.88% retry | — |
| 31 | 1209 | +3.72% | +3.14% |

The [pilot](sweep_20261226_133611_828860/) informed the design. After the [confirmation miss](confirm_20261226_133752_179043/), I used the maximum degree that fits this schedule, shortened the first interval by one integration step within the calculated limit, and reran the fixed reference. The stop angle and flatness conditions stayed fixed. Layout 1209 was held out until this decision. Two growth rules on one new layout give limited evidence.

## Where the assumptions enter

- [Eight small individual splits](checks_20261226_134031_933815/) gave maximum full norm error 1.12 × 10⁻¹⁴, inverse input error 2.22 × 10⁻¹⁴, and projected field disagreement 5.33 × 10⁻¹⁵. Constant-input discrepancy including the auxiliary slots was under 1.46 × 10⁻¹¹. The JSON key energy_fraction_hidden refers to squared amplitude.
- The 64-bit port schedule needs paired FP32 transfers during synthesis and filtering. [Small packet emulation](packets_20261226_134053_279821/) differed from full precision by at most 1.10 × 10⁻⁷ in relative forward norm. Packet rounding gives approximate recovery. Large runs used the double-precision projected recurrence. End-to-end packet accuracy at width 45 remains unverified.
- Keeping all nine complementary outputs for each of q and p at every release on layout 1209 would take about 1.39 GB for thresholds or 1.31 GB for seeds in FP64, before working memory. An original site can accrue 72 real record values in four releases. This is a sufficient construction. No minimum is claimed. The large runs inferred the stored norm without writing all these arrays.
- The split rule, memory, filter, scale history, starting geometry and calibrated weights are model inputs. There is no derivation here of a quantum spacetime or an emergent de Sitter phase. A decisive next test would cap the per-site record storage and charge the cost of any local redistribution while retaining the same wave and inverse criteria.

## Reproduce

Keep the archive tree together. Use Python 3.13 and Adaptive diamond/requirements.txt. Run from Irregular/Retained/Persistence/Records/Local with assertions enabled. For comparable thread settings use OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. The source contains the archived filter paths so that follow-ups evaluate the frozen choices. The scores and chart read the saved data. New numerical runs write their own timestamped directories.

```
python -B scores.py
python -B chart.py
python -B testpolar.py
python -B limit.py
python -B verify.py longer_20261226_134006_062298/coeff.json
python -B implementation.py longer_20261226_134006_062298/coeff.json
python -B worst.py longer_20261226_134006_062298/coeff.json
python -B rewind.py
python -B evaluate.py 29,.25,3 29,.285,3
python -B confirm.py pulse,seed,1207 pulse,threshold,1208 pulse,seed,1208 plane,threshold,1208 plane,seed,1208
python -B maximal.py pulse,fixed,1209 pulse,threshold,1208 pulse,threshold,1209 pulse,seed,1209 plane,threshold,1209 plane,seed,1209
python -B mixed.py seed threshold
```
