# Periodic experiment and controls

Read [AUDIT.md](AUDIT.md) for the geometry and [BRIDGE.md](BRIDGE.md) for the separate experiment with bit questions. [PLAN.md](PLAN.md) precedes the first reduced profiles. The research was exploratory. Later protocols including [JOINT_PLAN.md](JOINT_PLAN.md) and [HOLDOUT.md](HOLDOUT.md) follow earlier results. The fourth sequence was held out for a new size range. It tests one more geometry in a model already selected after experimentation.

## Transfer and clock

In each run a single random list of directions is fixed. A path is a periodic array of prefix lengths $m_t$ starting at four or higher. Level $m$ has physical three-volume $v_m$ from the geometry. For endpoints $i,j$ write $g_{ij}=B_4/(4\pi)$ for the swept four-dimensional bend and $C_{ij}=(v_i+v_j)/2$ for its imposed volume. Transfer tables contain both directions. Each possible filling has one entry. Forbidden transitions have infinite cost. A static tick costs $g_{ii}=i$. The joint cost uses the swept surface directly, including the hinges across time. It contains no fitted profile, extra swap term, explicit scale kinetic coefficient or inserted fractional power of volume.

The target law over labelled times is

$$
\log W=-\frac{\sum_t g_{m_t,m_{t+1}}}{2(0.9975)}
+\sum_t\log\mu_{m_t}
-\frac{1}{2s^2}\left(\frac{\sum_t C_{m_t,m_{t+1}}}{M}-1\right)^2 .
$$

Here $\mu_m$ is numpy.gradient of $\sqrt{v_m}$ with the array as stored, floored at $10^{-9}$. This is one measure choice. A constant-measure control gives a similar result. The budget width is $s=0.003$ or 0.00075 in the sensitivity test. On a periodic path the volume sum equals $\sum_t v_{m_t}$. The choice of unit volume clock is a genuine assumption. $M=(4/3)L^4 d$ with $d=\sqrt{9/(24\pi)}$ a size conversion left from the reduced model. For A, B and D, $T=\mathrm{round}(6Ld)$, while C uses 166 at every size. The clock unit in these four-dimensional runs is one. L is an index. Scaling regressions use measured sums. Neither volume nor duration is determined by the dynamics.

## Sampling

[direct.py](direct.py) makes $2T$ symmetric Metropolis attempts per sweep. Half choose a single time. The others use intervals with a distribution of lengths, including reversals or translations of the levels. Inverse proposals have equal probability. Out-of-range and forbidden changes are rejected. The action is recomputed every 20 sweeps with an incremental drift assertion. This samples classical positive Euclidean weights. Detailed balance has no implication of quantum unitarity.

Each setting starts with a constant array, a single tent and a double tent. Main runs used 24,000 sweeps with 10,000 discarded, D used 36,000 with 16,000 discarded. Every twentieth sweep is retained, giving 2,100 and 3,000 paths per setting. These paths are correlated. Basic split R-hat on width, maximum and action is a diagnostic. Strong trapping can evade this check. Raw differences across generator sequences are more informative than treating individual samples as independent.

The narrower budget initially failed at D, L=128. One chain remained nearly homogeneous. [tight_results.csv](tight_results.csv) has a maximum R-hat over 163. [anneal.py](anneal.py) separately pre-equilibrated all three starts at factors 6, 4, 3, 2 and 1.5 dividing the geometric and measure terms, 3,500 sweeps each, retaining the narrow budget. It restored the target for 38,000 sweeps and discarded 14,000. The worst split diagnostic was still 1.111. [extend.py](extend.py) continued each saved endpoint with new random numbers for 112,000 sweeps, discarding the first 12,000. [extended_results.csv](extended_results.csv) uses only this last stage. The worst split diagnostic fell to 1.023. All three stages are in the viewer. This supports the localized state, with no proof that metastability is exhausted.

Checks on the sampler and geometry include the following.

* [exact4.txt](exact4.txt) compares the direct routine to 15,625 short paths under two volume windows. The tested marginal differs in total variation by 0.00173 and 0.00179. [validation2.txt](validation2.txt) checks an earlier reduced model. These validate small computational cases.
* A, B and C use an upper level of 155. D uses 244. The largest observed levels on D are 217 in the holdout and 220 in the long narrow check. Only 0.011% of joint A–C transitions and 0.008% of D transitions touched jump size eight. [cutoff.csv](cutoff.csv) found no feasible jumps 9–15 from levels 4–28 in the four sequences. This does not exhaust all transitions on all possible geometries.
* The direct single-sheet checks are in [checked4.csv](checked4.csv). Selected joint quadratures with four times the angular samples differed by less than 0.006 in g units. The pyramid test in [pyramid_check.txt](pyramid_check.txt) uses an independent evaluation of a term. These checks do not provide a full error bar on the sampled observables.

## Observables

[compare.py](compare.py) and [analyze.py](analyze.py) subtract the smallest sampled slice in each ensemble. This is the true floor for the successful runs. Controls may have a different minimum. With excess $q_t$ and $U=\sum q_t$, define the first circular moment $D=|\sum q_t e^{2\pi it/T}|/U$ and width $U^2/\sum q_t^2$. Width is averaged over paths. The phase of the first moment sets the time origin for linear interpolation. Height is the peak of the centred ensemble mean. Width does not use this alignment. The relative fluctuation is the L2 norm of the pointwise standard deviation divided by the norm of the centred mean. Power estimates use unweighted log-log fits, with few sizes. They are descriptive.

The sphere prediction uses the ensemble mean U and $R=(3U/(8\pi^2))^{1/4}$. It predicts $2\pi^2R^3\cos^3(t/R)$ up to the poles and zero outside. Error is L2 distance divided by the observed norm across the full period. Separate fits use a single free width with fixed area for the cosine cubed and Gaussian. Another fit frees the cosine power. Keep this last diagnostic because different powers can fit closely. A check on single-region counts uses the unaligned circular paths with a threshold of 10% of the excess peak.

[secondary.py](secondary.py) swaps in the true count $96{m\choose3}$ for a separate volume readout. This leaves the geometric budget and measure intact. It also uses $B_*=16\pi^2 R^2$ for a round four-sphere. Raw bend includes an entire floor. Subtracting $4\pi\cdot4T$ is a separate convention. In the bulk $|t|<R$ the comparison includes the endpoint terms. For $a=R\cos(t/R)$, integrate $6(2\pi^2a^3)/R^2$ and add the endpoint difference of $6\pi^2a^2 a'$. This gives the integrated density $6\pi^2R\cos(t/R)(1+\sin^2(t/R))$. The bend is also in the action, so this is a consistency check. No curvature correlation functions or local Einstein equations were tested.

## Opposite sign without trusting a stuck chain

The reward sign replaces the minus on g by a plus. [SIGN_PLAN.md](SIGN_PLAN.md) selected the threshold 0.75 after seeing the main profiles. The event uses excess above the true floor. For a fixed clock orientation write $x_m=v_m/M$, $y_m=x_m-x_4$ and $c_t=\cos(2\pi t/T)-0.75\cos(\pi/T)$. If $D\ge0.75$, the nearest of T orientations has $\sum c_t y_{m_t}\ge0$. A union bound contributes a factor T by cyclic symmetry. For any $\alpha\ge0$ add $\alpha\sum c_t y_{m_t}$ to the log weight on that subset. For any real $\beta$ use

$$
-(X-1)^2/(2s^2)\le\beta (X-1)+\tfrac12(\beta s)^2,\qquad X=\sum x_{m_t}.
$$

This leaves additive transition costs. Drop the final closure condition. [sign.py](sign.py) searches for useful tilts, then sums the open paths in log space. A separate, looser verification in [certificate.py](certificate.py) rounds the tilts to integers, finds the single maximum by backwards recursion and bounds the number of walks by levels times maximum degree raised to T. It uses no optimizer or exponential. Lower-bound the full partition sum by one closed path alternating the two recorded levels and adding a self-step for odd duration. This gives the upper bounds in [certificate.csv](certificate.csv).

For A, B and C at L=80, the conservative base-10 log bounds are below −315, −438 and −650. At D, L=128 the bound is below −958. At A, L=40 the result is inconclusive. The margins concern the finite numerical tables, without interval arithmetic. They concern one defined strong localization event, not every possible shape or the microscopic paper. They do establish that poor mixing of the reward chains alone cannot explain the difference for this statistic.

## Running again

Tested with Python 3.13.2, NumPy 2.4.6, SciPy 1.17.1, Numba 0.65.1 and Matplotlib 3.10.1. Run from this directory. The following single command makes a fresh timestamped subdirectory, replays all three starts of C at L=80 and prints the reference beside the new values.

    python -B demo.py

For a full reconstruction, use a **fresh directory** containing the Python sources. Limit BLAS to one thread. The scripts protect many existing outputs with exclusive creation. The main run commands are below. holdout.py generates the large D table. If copying tables in advance include joint_3.npz with 245 levels including index zero. controls.py generates the A controls. The older ordered controls are already archived in the viewer.

    python -B joint.py 0 1 2
    python -B holdout.py
    python -B controls.py
    python -B compare.py main.csv together holdout switch4 motion4 bare4 unweighted4
    python -B secondary.py secondary.csv main.csv
    python -B sensitivity.py
    python -B anneal.py
    python -B extend.py
    python -B compare.py long.csv extended
    python -B sign.py sign.csv
    python -B certificate.py
    python -B bridge.py
    python -B bridge_mesh.py
    python -B metric.py

The CSV rows carry explicit L and T. compare.py groups filenames lexically, so use these columns for numerical ordering. The earlier exploratory measured.csv has an incorrect target conversion in some rows. Use joint_results.csv for the main and ordered comparisons. Invalid preliminary geometry tables are identified in AUDIT.md. No old run has been removed.
