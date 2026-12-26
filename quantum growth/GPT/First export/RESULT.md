# The first record and the cost of writing it

26 December 2026 · [Proof and paper passages](DERIVATION.md) · [Scripts and checks](RUN.md) · [Earlier boundary calculation](../Record%20root/RESULT.md)

**Free renewal can record the old tetrahedral information while remaining silent about the geometry.** This is already how the paper's common-frame construction works for a shared schedule. P.2 explicitly leaves unequal event counts open. The new result restricts how we can fill that gap while keeping the same growth operator.

## The restriction

Suppose a separate reset preserves each geometry basis state, starts with a common auxiliary state and conserves the same additive energy for every input superposition. If x and y are connected by a legal move, the energy matrix element between them must be unchanged. For complement states b_x and b_y this gives

    H_xy = H_xy ⟨b_x|b_y⟩ .

Hence their overlap is one. On the connected stack graph **no discarded system can carry a readable label of which geometry was present** under these conditions. This is also necessary if the reduced geometric channel must stay exactly unitary. Global reversibility by itself is weaker.

The paper's energy-conserving reset applies to its closure code. Treating the reduced growth generator as an additive energy through that reset is an additional assumption. If the physical vertex both records and changes geometry, this restriction need not apply. Such a model needs its joint dynamics specified.

## What one extra renewal would reveal

I reconstructed all 1,680 label weights. H.14's specific unequal-schedule example leaves a coherence multiplier of 0.0006036303 for one extra reset. For a separate P.9 test with an untouched idle input and a stationary old register, even the best pure blank gives at most 0.000608334. Neither implementation hides the extra reset by making the label probabilities agree.

The two directions from the earlier filtered preparation initially have identical probabilities on all configurations. An occupancy flag cannot distinguish them at that time. I then tested a single address, rank 49 on the first stack, in the earlier 98-unit input. The table uses the larger cutoff. The first two numerical columns test two separately prepared sign components with equal priors. The last two compare coherent evolution of the full state with copying and retaining the flag at half time.

| Setting | Direction accuracy at 0.5 | At 1 | Change in final volume distribution | Final mean, free → copied |
|---|---:|---:|---:|---:|
| Original r=0.99 | 74.21% | 82.97% | 15.53% | 99.70 → 100.64 |
| Comparison r=0.85 | 99.78% | 99.99% | 0.32% | 150.47 → 150.48 |

Change means total variation distance. Recording one fixed rank is a diagnostic. Its implementation as a truly local observable in an unlabelled web is open. The two sign components need not be classical alternatives in the original preparation.

## A false signal of growth

In a smaller control I let every occupied rank leave a distinguishable record, then evolved without reading those records. The complete list determines the two stack heights. I used a ten-unit shell before filtering and held total model time fixed at one. The last recording always occurs at the end when it cannot change size probabilities.

| Recording intervals | Original final / initial mean | Comparison final / initial mean |
|---:|---:|---:|
| 1, no intermediate copy | 0.9911 | 1.2593 |
| 2, one midpoint copy | 1.3167 | 1.4135 |
| 4 | 1.2588 | 1.2817 |
| 8 | 1.1489 | 1.1542 |
| 1,024 | 1.0013 | 1.0013 |

![Full occupied-set record test](cadence.png)

A midpoint copy can mimic expansion. Frequent records suppress volume motion. In the original setting, changing the cutoff from 66 to 88 extras changed the ratios by at most 0.0000062. An independent rapid-record calculation reproduces the leading approach to one. Recording the occupied set changes the expectation of the growth generator, so this signal cannot be attributed to its isolated dynamics. The physical renewal period in the model's time units is unknown.

## Decision for the build

Keep the shared-schedule, common-frame evolution as the coherent control. The previous coherent runs already implement its reduced dynamics. Adding another simulation of the identical channel would duplicate those results. Do not select expansion by recording occupancy or tuning the reset cadence.

One finite extension is to renew the same reference capacity slots on every branch, even when a slot is unconnected. An active bond is encoded in the retained geometry. Inactive slots need fresh history space too. This is an extra assumption. The next discriminating question is whether the vacuum reference register can be supplied with the same export without counting a dormant slot as a physical spacetime event or hiding extra history capacity. If every real reset must count toward spacetime volume, the proposed implementation needs a different microscopic accounting.

This calculation gives no preference to the expanding direction. The initial energy filter and smooth seed remain assumptions, and neither the large three-dimensional limit nor de Sitter spacetime is established by these two-stack tests. No earlier run or manuscript was modified.
