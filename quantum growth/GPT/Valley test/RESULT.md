# Does the history weight favour smoothing?

26 December 2026 · [Decision rule](PLAN.md) · [All comparisons](contrasts.csv) · [Method and checks](RUN.md)

**The tested angular weight does not supply the preference for filling low places used in the growth calculation.** In the cleanest case, an event connecting two earlier neighbours receives 0.99060 times the Euclidean weight of extending a tip. With a pure phase per candidate the two individual magnitudes are equal. I would stop tuning the growth simulator here.

![Matched comparisons](valley.png)

## The clean comparison

One layer starts at O. Its first two continuations P and L are in different forward directions. There are two places for one extra event on the next tick.

- Fill the gap by joining the two continuations at P+L, measured relative to O.
- Extend one of them by the same step again, to 2P.

These two moves are compared per specified place. The other possible tip is not multiplied into the result. I kept the starting patch, ending condition, number of events and outer geometry fixed. Both new events occur at longest-path tick 3. The cells on the web are the same type. A valley here is the place with two incoming side connections. This gives a local measure of filling a gap without choosing a smooth spatial embedding as the target.

| Test | Outer walls compared | Valley weight / tip weight |
|---|---:|---:|
| Stop after the insertion | 3,756 | 0.990603 |
| Continue to the same next event | 3,756 | 0.990603 |
| Enlarge the window | 6,528 | 0.990603 |

All three comparisons agree to within 3 × 10⁻¹³ in that ratio. Each pair had identical oriented outer walls, vertex ticks and induced boundary edge lengths. The standard construction gave valid pieces on both sides without local repair. When all metric edges of each of those constructions are retained, enumerating replacements leaves exactly one filling on each side in this test domain.

The Euclidean diagnostic is exp(κ C − λ V₄). C is the sum of area times the interior deficit or boundary exterior angle. The table uses κ=0.0459 and λ=0. Using κ=0.0768 gives 0.98433. With the sign convention of the earlier paper-based runs, the extra incoming connection reduces the angular score. This also follows from the local increments found earlier, −0.16376079 for two earlier neighbours compared with +0.04194235 for one.

The four-volumes differ slightly. Equal counts do not imply equal metric volumes. With valley minus tip differences in the build's units,

    ΔC = −0.205703139
    ΔV₄ = −0.083969302
    log(W_gap/W_tip) = −0.009441774 + 0.083969302 λ.

The crossover would occur at λ≈0.11244. This number is a diagnostic in these units, not a fit or a prediction of the vacuum price. An ensemble with exactly fixed four-volume would have to supply the compensating volume elsewhere. I did not equate this Euclidean coefficient to the previous real-time price q.

## The two-height comparison

I also compared (1,1) with (2,0), each one insertion away from (1,0), using actual stacked units. I held the common predecessor at height 2 to match the delay that propagates into the background. The tempting height-1 comparison changed 85 boundary clock readings, so I rejected it. Stacked events have different tick assignments from side-by-side events. This test compares complete patches and does not replace the same-tick check above.

Each accepted pair matched on 2,320 exterior walls. I kept the ordered rank continuations fixed. The first search favoured retaining existing simplices when a repair was needed.

| Ending | First filling ratio | Fillings on each retained edge set | Ratio of summed Euclidean weights |
|---|---:|---:|---:|
| Both branches end | 0.954630 | 4 and 4 | 0.954215 |
| Both can reach a common following position | 1.001150 | 16 and 16 | 0.999594 |

**The small apparent smoothing signal reverses sign when the other fillings are counted.** A single replacement of three simplices by three others on the valley side changes C by −0.05625 while keeping every edge. That exceeds the original +0.02504 difference. The alternative changes metric four-volume, so the sign test is at zero volume price.

Changing the search objective also changes which extra metric edges appear. On the alternative, separately selected edge sets the allowed counts became 256 versus 589,824 with separate ends and 8 versus 49,152 with a common continuation. The resulting sums are dominated by that selection. These are sensitivity tests, not estimates of the universe's odds. The objective was a solver choice. It carries no authority to decide which edge sets are physical.

## What the counts do and do not establish

Each sum exhausts the oriented simplex selections on a **specified set of metric edges**, fixed embedding for orientation, fixed outside and local signature and gluing tests described in [RUN.md](RUN.md). The four directed ports alone do not specify all those metric edges. Repeated search orders contribute no factor. The labels are marked by the boundary and the ordered split relations. This is a finite conditional sum. It does not cover all webs, prove global Lorentzian causality or construct the complete measure on a new host.

The comparison uses the angular form of Q.11b from the full paper, especially lines 20228–20277. H.10 at lines 9131–9141 leaves a premise for the geometric domain. Q.11a at lines 20089–20113 supplies its count amplitudes through a selected metric action and ordering. A Euclidean score need not equal the magnitude of a real-time off-diagonal matrix element. If I instead sum trial unit phases exp(i κ C), the same-tick magnitude ratio is exactly 1 in the restricted test. With 16 fillings each it is 0.99999945. That calculation assumes common final records and uses no volume phase. It cannot establish coherence in the full theory.

## The specific hole and how to work backwards

The neighbouring-line experiment needs the **relative one-event transition strength** when the new unit has two continuing neighbours versus one. Call this ratio R. The old reversible probe used strengths g(1+d) and g(1−d), hence

    d = (R−1)/(R+1).

The microscopic calculation must say which internal relations are allowed, which different fillings of those relations count physically, and which amplitudes end in the same record. The number of possible places measured on a slice does not give R.

For scale, if the zero-price Euclidean ratio were used directly as a strength, it would give d≈−0.00472. A missing factor must exceed 1.00949 just to reach neutral. The old illustrative d=0.10 would require R=1.22222, an additional factor about 1.234 relative to the measured 0.99060. There is no evidence that 10% is required. These figures quantify what an explanation would have to accomplish under that reading.

The cleanest inverse question is whether the two incoming side links supply one joint local renewal channel or two distinct microscopic routes to the same renewed state. Interchanging the order of drawing the two arrows does not create a second history. Any proposed extra route must change a physical incidence, a microscopic intermediate state or a record, and the reverse process must use the adjoint. Once that matrix element is specified independently of the target, this same two-neighbour versus one-neighbour test can reject it quickly. A larger cosmology run would currently inherit an answer supplied by the builder.
