# What the 0.66 measures

25 December 2026 · Sol and Fable · [Native volume test](TETRAHEDRAL_VOLUME.md)

**Resolve the units now. Leave the overlap factor empirical.** Claude's comparison applies to [the additive front simulation](../../../growth/EXPANDING_WEB.md). The [reversible operator](../../../growth/REVERSIBLE_VOLUME.md) uses no classical birth rate. Multiplying its amplitudes or Newton's constant by 0.66 would mix different calculations.

## Count the same thing on both sides

Let $K_t$ be the number of links crossing the time cut divided by four, $E_t$ the number of events processed at tick t, and $B_t$ accepted births. In the additive model all K units can host births. In Claude's constant-birth rule A, the trials occur at E events. At the same b the means are $bK$ and $bE$. Another mode F uses missing inputs instead.

Let $m_a$ be the isolated increase in K at age a. It starts 0, 3, 3, 7 and equals $3(a-1)$ from age 4 under the isolated unwrapped rule. With $M_a=\sum_{j=0}^a m_j$ and $P_t=\sum_{s\le t} B_s M_{t-s}$, measure

$$\kappa_t=(K_t-K_0)/P_t,\qquad \rho_t=E_t/K_t.$$

The first measures the net departure from isolated addition for the *actual* births. It includes interactions, delays, finite-box and age effects. It need not be the same for every birth. The second measures the number of trials per cut unit. If one defines the input rate per cut unit, the second factor is already absorbed.

I reconstructed P from [Claude's constant and feedback histories](<../Space from bits 2026-12-25/live_histories.txt>) and [fresh-input histories](<../Space from bits 2026-12-25/fresh_histories.txt>). Following the saved estimator, keep $K<0.15(L+\sum B)^3$ and $P>K_0$ with L the initial width. Take the median of the last eight eligible ratios per history, and the average E/K over eligible ticks. Then average histories equally.

| Mode | Runs | Mean overlap factor | Mean E/K |
|---|---:|---:|---:|
| A, constant chance per event | 2 | 0.6142 | 0.7247 |
| B, initial seeds only | 2 | 0.6979 | 0.7570 |
| C, expansion feedback | 2 | 0.6662 | 0.7279 |
| D, density feedback | 2 | 0.6606 | 0.7313 |
| F, missing inputs | 8 | 0.6599 | 0.7260 |

Mean 0.6598, range 0.6098–0.7109. The A+B value 0.6560 agrees with the F mean, with individual F deviations up to 7%. These are small samples with shared starts.

## Reconcile the expansion coefficients

For constant b, slowly varying ratios, small expansion per tick and an exponentially growing K, the leading response $M_a\sim 3a^2/2$ gives $K'''\simeq 3\kappa b\rho K$. Write $K\propto\exp(3ht)$ and $C=h/(b/2)^{1/3}$. Then

$$C\simeq(2\kappa\rho/9)^{1/3}.$$

| Conversion | C |
|---|---:|
| Additive model with one trial per K | 0.606 |
| Applying 0.66 alone | 0.527 |
| Both measured A factors | 0.4625 |
| Measured from the two A histories, ticks 45–52 | 0.4608, 0.4618 |

Keeping the discrete kernel gives $1=b\kappa\rho \sum M_a z^a$ with $z=e^{-3h}$ and $\sum M_a z^a=[3z/(1-z)^2-3z^2/(1-z)+z^3]/(1-z)$. This gives C = 0.4562. The continuous estimate's closer match is no evidence for discarding discrete time. Both estimates use the same histories that supplied the two factors. This is an accounting check.

**Independent check.** On the earlier separate implementation in [front_check.py](front_check.py), I used the same window and excluded cuts with boundary stubs. Of 28 random histories, 25 supplied at least three eligible ticks. The three omitted had b = 0.0001. The estimate averaged 0.595, ranging from 0.363 to 0.809. Using 0.656 instead of 1 reduced the mean signed width error from +17.9% to +3.9% on the same recorded births, with individual errors still reaching 20.4%. Box, speed and age vary together. This check rules out a precise common conversion for these finite runs. It leaves a possible common limit open.

## Why tetrahedral ticks matter

If a cut is itself a closed four-port graph of sites, there are $2N$ links and $K=N/2$. By C.8 this would also be the number of complete records in a full synchronous tick. In the live construction, a tick is a layer of events whose predecessors are ready. For a padded cut after startup,

$$4(K_t-K_{t-1})=\sum_{u\ \mathrm{in\ layer}\ t}(4-d_{\rm in}(u)).$$

Each event adds four outgoing links and removes its incoming links. Exactly four incoming and four outgoing everywhere would conserve K. Growth here explicitly uses incomplete incoming sets. A cut can also have links spanning several layers, so a crossing endpoint need not have all four of its links on that cut. In the 25 independent histories the mean late fraction of crossing endpoints of degree four was only 0.369. Endpoints are not necessarily the physical cells. A mapping to complete C.8 records needs a rule for grouping or completing them, or a different time variable. A scalar multiplier cannot provide that mapping.

For F, the chance at an event after the first three ticks is $p(4-d_{\rm in})/4$. Conditional on the ready layer the expected birth count is $p(K_t-K_{t-1})$. Summing through the last recorded tick gives the accumulated conditional means $p(K_T-K_2)$. The archived fresh.py uses the penultimate K while including the last birth total. With consistent endpoints the eight histories give 6,182 post-start births against a summed conditional mean of 6,102.15, compared with 5,379.68 using the penultimate K. This check concerns event bookkeeping only.

[Reproduction script](overlap_check.py) · [16 histories](overlap_check.csv) · [Independent script](independent_front.py) · [25 histories](independent_front.csv)
