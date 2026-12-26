# From local renewal to growth

Companion to [the working simulation](../../../growth/EXPANDING_WEB.md). References below are to the [full paper](<../../01 Current Papers/Full/Entropic Scalar EFT.tex>), with source lines for navigation.

## What the paper supplies

* The finite budget is local to the medium. The replacement channel at lines 2423–2432 concerns the output of an existing register. It can replace every label on a fixed graph without adding a spatial cell. Supplying a fresh ancilla for that operation does not imply persistent new physical volume.
* H.10 and the summary at 19736–19744, 20323 explicitly leave a choice of geometric host. Q.11b supplies the Euclidean history weight on a chosen host. The domain, volume treatment and Lorentzian continuation require additional specifications.
* Q.11b at 20248–20273 counts physical histories with symmetry factors. It distinguishes a simulation update sequence from a physical history. A forward branching program is not automatically the paper's history sum.

## A useful reduction

In the effective model the sum over the whole web commutes with conservative exchange. Write $V_t$ for total accessible capacity and $B_t$ for total births. Only the conditional first moment $E[B_t\mid\mathcal F_t]=bV_t$ is needed for the mean growth equation. Correlations can change the fluctuations and individual histories. With additive persistent volume increments $m_s\ge0$ per birth at age s, no other losses and empty initial memory,

$$v_t-v_{t-1}=b\sum_{s=1}^t m_s v_{t-s},\qquad v_t=E[V_t].$$

For example if the increments have at most polynomial growth and some increment is positive, then $1-u=b\sum_{s\ge1}m_su^s$ has exactly one root in $(0,1)$. The left side starts at one and strictly decreases. The right side starts at zero, increases, and has a positive or infinite limit. The generating function of the expected volume is $v_0/[1-u-b\sum m_su^s]$. The root is a simple pole and no other pole has that modulus, since equality in the triangle inequality requires the term u itself to point along the positive real axis. Analyticity inside the unit disk then gives asymptotic exponential growth in the mean. If volume scales as length cubed, $H=-\log(u)/3$.

Thus the precise Poisson law, diamond connectivity, exchange prescription and isolated-sheet coefficients are unnecessary for this particular mean-growth conclusion. They remain relevant to noise, dimension, spatial regularity, wave propagation and the numerical rate. The proof of typical-history growth in [LIVE_PROOF](../../../growth/LIVE_PROOF.md) assumes more. Equal treatment of old and new volume would explain why the same b applies once a new region has become physically equivalent to the old. It neither proves that b is positive nor that an insertion persists.

## Why the growth-only update cannot simply be the Euclidean transfer

At the symmetric finite cutoff of Q.11b, let $S$ be the real symmetric normalized transfer, restricted for this argument to nonnegative weights. Use $S^2$ when a nonnegative symmetric two-step description is appropriate. Positive semidefiniteness alone does not ensure entrywise nonnegativity.

If a complete microscopic transition has positive weight, the reversed transition also has positive weight. Multiplication by positive factors or positive row normalization preserves that support. For any two bins of physical volume, a positive sum over transitions between them gives a positive sum in reverse, provided both bins sample their entire support with strictly positive weights. This conclusion concerns support, not equality of conditional probabilities. With the positive Perron vector f on a connected finite block the kernel $P_{ij}=S_{ij}f_j/(\lambda f_i)$ even satisfies detailed balance with weights proportional to $f_i^2$. In stationarity mean volume drift is zero.

In the simulation V can strictly increase and cannot decrease. Hence it cannot be that full-support, time-independent Markov reduction using the same physical volume on both sides. A stationary reversible process with finite mean V cannot have a strictly positive mean increment either. This does not rule out an expanding sector, an arrow supplied by a boundary state, hidden records that distinguish reversal, a changing cutoff or separate real-time dynamics. A symmetric Euclidean history sum itself is not a classical clock law. Conditioning on a small initial state can give net growth while keeping reverse histories available. It does not by itself prove a persistent growth rate.

## The microscopic target

Identify a relational measure of **lasting** volume. The isolated-sheet example changes the cut count before it changes the layer count. A fast return must not be mistaken for a persistent addition. For a block with specified incoming records, sum over complete compatible histories of the same proper duration, retaining reverse and unchanged channels with the same counting convention. Compare the conditional expected net change across blocks and their disjoint unions, checking volume and clock calibration independently. The evidence needed is a positive, approximately extensive net response that repeats on newly assimilated capacity over a range of scales. Record correlations or an age-dependent response may replace an instantaneous rate.

The cleanest comparison uses the same local geometry and two allowed preparations, one young and one equilibrated, without fixing a large final volume. Reverse the boundary data as a check. If the response vanishes when returns are included, the effective growth assumption needs replacing. If it persists only with a selected initial record, that record is part of the cosmology. A successful result would close the growth step. Three-dimensional geometry, an operational clock, long-distance propagation and a continuum interpretation remain separate requirements.
