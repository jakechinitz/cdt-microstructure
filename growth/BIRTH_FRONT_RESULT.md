# Why 0.47 is plausible and what the unfinished sheets do

Independent check of [Claude's test 40](../checks/LOG.txt) and steady2.cpp. **The expansion signal survives counting events. The numerical coefficient remains open. Slow growth reduces local defects considerably faster than it removes time delays.** These are finite experiments with an imposed birth probability on an initially regular torus.

## What I checked

I implemented the four next-maps independently in Python with Numba. One accepted birth copies the forward sheet of each family in cyclic order starting at a random family. New events get independent birth trials. I recompute longest-path levels between batches, retain boundary stubs and check the input deficit, family uniqueness, topological ordering and missing-input ancestry. Tie order, random generator, padding and seeds differ from Claude's. Results measure this implementation, not a replay of the same random draws. The arrays have a safety limit. All 28 random validation histories and the isolated history finished without hitting it.

Let $E_t$ count events at longest-path level t and $K_t$ be one quarter of links crossing from levels at most t to levels above t. Every link counts once at every cut it spans. For $t>0$,

$$4(K_t-K_{t-1})=D_t=\sum_{v:\ell(v)=t}(4-d_{\rm in}(v)).$$

Every retained tick satisfies this identity. I count links leaving the retained buffer as still crossing the measured cut. In steady2.cpp the final count ignores terminal stubs. The padding controls the difference. I do not know the size of this effect in Claude's histories.

In a first set of three seeds per rate starting 10 wide, the last-third log growth of width from K was 0.05775 at b=0.004 and 0.03643 at b=0.001. From E it was 0.05596 and 0.03574. Both K coefficients $C=h/(b/2)^{1/3}$ were about 0.459. The two slower short tests gave coefficients 0.391 and 0.296 in small boxes. These are poor estimates of a late-time asymptote.

I also scaled L, the initial width, holding $bL^3=0.864$ and $T=4L$. This varies the lattice resolution at similar nominal expansion in a **finite** domain. Four seeds per row. The measured rates use the final third, with one log slope per run. Other ratios pool counts over that interval within each run, then average seeds. The diagnostic bounds for noncommuting steps assign every unavailable second step to either outcome.

| L | b | h from K | h from E | C | Missing inputs | Two-step order disagrees | Crossing links spanning >1 tick |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | .004 | .0534 | .0530 | .424 | 20.7% | 15.0–16.1% | 45.0% |
| 9 | .001185 | .0369 | .0360 | .439 | 14.3% | 10.1–10.3% | 43.1% |
| 12 | .0005 | .0282 | .0279 | .447 | 11.1% | 7.6–7.7% | 42.2% |
| 15 | .000256 | .0231 | .0227 | .458 | 9.0% | 6.2–6.3% | 40.7% |

No extrapolation to a large box is warranted. At L=15 the four C values span 0.436–0.478. Initial width times h is only about 0.35. Matching the proposed scaling parameter in the design precludes using these rows as an independent determination of the exponent. I did not test whether the rate is a stable attractor.

## 1. The tempting derivation and why I would withhold it

Assume a smooth expanding sheet with a transverse past cone of width $(1-e^{-hA})/h$ truncated at age A. Applying Claude's rate equation to this cone would give $C^3=\langle(1-e^{-hA})^2\rangle$. If ages have density $\lambda h e^{-\lambda hA}$, integration gives

$$ C^3=1-\frac{2\lambda}{\lambda+1}+\frac{\lambda}{\lambda+2}=\frac{2}{(\lambda+1)(\lambda+2)}.$$

At constant h, births per tick proportional to $e^{3ht}$ give $\lambda=3$ when every origin is counted once, hence **$C=10^{-1/3}=0.464159$**. This assumes exponential growth while calculating its coefficient. It supplies no stability proof. More importantly, random trials are attached to events. A large old sheet can host many more trials than one fresh copy.

For example, weighting each origin by an expanding patch area proportional to $(e^{hA}-1)^2$ changes the age density to a multiple of $e^{-hA}(1-e^{-hA})^2$. The same formula now gives $C^3=3/5$. This is an illustration of sensitivity. It is not a proposed replacement constant.

I tagged the first half of a split bond as newly born, kept the second half's previous identity and inherited transverse labels. This convention gives a uniform random crossing link a precise age. At L=15 the average of the squared cone factor in the displayed formula was **0.097 for birth origins**, **0.296 for tagged new links**, and **0.171 for missing inputs** assigned to the birth that first lost the port. The initial web still accounted for 46% of crossing links and was excluded in the tagged-new group. Even among noninitial links the birth average is substantially biased. No argument yet identifies any one of these measures with the actual rate of arrivals at an expanding front.

## 2. An exact isolated birth

Before wraparound, place a birth at the origin of the directed integer lattice. Within its nonnegative future orthant, the four sheet copies map each old coordinate n to $f(n)=n+\mathbf1_{n>0}$. The newly created events fill all positions with at least one coordinate equal to 1. To see this, apply the copy operation in one direction. The zero plane remains, its copy fills level 1 and all strictly positive coordinates move up by one. The next operation acts on this entire enlarged orthant. After all four operations the interior has ordinary unit steps. The exterior remains unchanged.

A link from outside across the i face now enters at the image of its old target. The other three coordinates there cannot equal 1. The ordinary interior provides a longest path of the new coordinate sum, so the incoming shortcut can span multiple levels. The count of events per layer stays exactly unchanged while the front is isolated and unwrapped.

* **Missing inputs.** At level s on a face, a missing input means at least one of the three transverse coordinates equals 1. By inclusion-exclusion for $s\ge4$ there are $3s-3$ such triples per face. The four faces give $D_s=12(s-1)$. The first four values are 0, 12, 12, 28.
* **Order of two steps.** Taking direction i then k or k then i leads to distinct events precisely on an entering edge from $x_i=-1$ with $x_k=0$ and the two remaining coordinates nonnegative. There are $12(s+2)$ disagreements on layer $s\ge0$.
* **Long edges.** A departure on layer $s\ge0$ crossing an entering face has three coordinates summing to $s+1$. It spans one plus the number of strictly positive coordinates, up to four ticks. The count is $4{ s+3\choose 2}=2(s+2)(s+3)$.

All three formulas and the unchanged event count were checked on a 24-wide web through age 19. This explains why growth in K from a *single* birth is inadequate evidence for growth in E. The many-birth experiments above show that both counts can increase together.

## 3. A more useful coefficient equation

Use $m_s=D_s/4$ for one isolated birth. Its generating function follows from the counts above,

$$M(u)=3u+u^3+\frac{3u^2}{(1-u)^2}.$$

If births at tick t number $B_t$, the isolated-front estimate for $\Delta K_t$ is $\sum_s B_{t-s}m_s$. Define q as total observed $\Delta K$ divided by that estimate over the same interval. It captures the net departure from independent unwrapped fronts, including effects of finite size, age, overlap and the clock. Let $\rho$ be total E divided by total K. In a stationary exponential approximation with $B_t\simeq bE_t$, a single effective q, and $u=e^{-3h}$,

$$1-u\simeq b\rho q M(u),\qquad h^3\simeq b\rho q/9 \quad(h\to0).$$

The coefficient 0.47 would require $\rho q\simeq0.467$ at small h. At L=15 I measure $\rho=0.750$ and $q=0.577$. In the unexpanded equation these give C near 0.454, versus 0.458 measured. **This is a consistency calculation.** The numerator of q already contains the growth. A predictive derivation would compute the response to a tagged birth in the surrounding web and the clock conversion independently, before measuring h. Averaging origin ages alone does not do that.

## 4. Which roughness could survive?

An isolated front makes a number of missing inputs and open squares proportional to age, while its delayed departures scale as age squared. In a crude superposition with an age cutoff proportional to $1/h$ and $b$ proportional to $h^3$, the first effect scales as $b/h^2=O(h)$, while the second scales as $b/h^3=O(1)$. Overlap, stretching and scheduling can change this estimate. It supplies a mechanism for persistent disagreement between the longest-chain clock and local links, with no positive lower bound proved.

The scaled runs distinguish these effects. Broken squares fell by more than half, while the share of long links in the cut dropped only about four percentage points. Long links are overrepresented in a cut because they span multiple cuts. Their fraction is neither a wave attenuation nor an invariant curvature. A locality defect of order h per step can also accumulate over order $1/h$ steps. The sign and correlation matter.

**A discriminating next experiment** compares a wave on a growing history with the same wave on an ordered reference at the same measured expansion, over a fixed fraction of one expansion time. Use multiple increasing wavelengths in link units, fixed wavelength relative to the expansion length and boxes large enough to avoid wrap. Report amplitude loss, phase speed and directional spread, with both the longest-chain clock and a clock defined by the signal. If the delay is mainly a slicing effect, its apparent roughness can remain while physical dispersion falls. A decision about real-time de Sitter needs such a probe. This test does not follow from the earlier Euclidean fit.

## Files and audit trail

[Plan](<../old/first networks, December 2026/Boundary growth 2026-12-25/BIRTH_AGE_PLAN.md>) · [Second plan](<../old/first networks, December 2026/Boundary growth 2026-12-25/FRONT_CHECK_PLAN.md>) · [Simulator](<../old/first networks, December 2026/Boundary growth 2026-12-25/front_check.py>) · [Run list](<../old/first networks, December 2026/Boundary growth 2026-12-25/front_replay.py>) · [Analysis](<../old/first networks, December 2026/Boundary growth 2026-12-25/front_summary.py>) · [Balance](<../old/first networks, December 2026/Boundary growth 2026-12-25/front_balance.py>) · [First statistics](<../old/first networks, December 2026/Boundary growth 2026-12-25/front_ok_stats.csv>) · [Scaled statistics](<../old/first networks, December 2026/Boundary growth 2026-12-25/front_scaled_stats.csv>) · [Slice counts](<../old/first networks, December 2026/Boundary growth 2026-12-25/front_scaled.csv>) · [Age data](<../old/first networks, December 2026/Boundary growth 2026-12-25/front_scaled_age.csv>).

Use Python with NumPy, Numba and SciPy in a new directory with the four scripts. Run front_replay.py, front_summary.py and front_balance.py in that order. Outputs use exclusive creation. Blank or NaN complete-tick diagnostics mean the corresponding subset was empty. The bounds and all-cut columns remain available. A terminal stub necessarily spans more than one tick at the measured cuts because of the padding. The long-link column includes these stubs. Endpoint degree uses only completely resolved cuts. The primary rates retain all cuts using the exact deficit ledger.

Development runs age_pilot, age_check and front stopped at checks for counter ordering, reused workspace indices or unpropagated labels during compaction. Those files and the exploratory age_short run are retained separately and excluded from the results. Only front_ok and front_scaled are used. The work does not alter Claude's files, the papers or previous simulations.
