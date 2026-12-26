# Methods for the duration and propagation tests

The geometric definitions, units and original restrictions are in [AUDIT](AUDIT.md). Protocols in order were [spatial transport](TRANSPORT_PLAN.md), [periodic time](TIME_PROBE_PLAN.md), [closure](CAP_PLAN.md), [spatial coordinates](CAP_SPATIAL.md), [fifth sequence](CAP_HOLDOUT.md) and [mixed directions](MIX_PLAN.md). This study is exploratory. Each subsequent test was chosen after earlier evidence.

## Ensemble

Use the previous joint sweeps between nested boundaries of four-dimensional zonotopes. Let $v_i$ be spatial volume, $g_{ij}=B_{ij}/(4\pi)$ the geometric cost before dividing by $2G$, and $G=0.9975$ in generator units. For a path of n slices $m_0=m_{n-1}=4$ there are $T=n-1\ge1$ slabs. The planar cap at each end has four-volume $c=|\det(u_1,\ldots,u_4)|$ and bend $B_c=2\pi\sum_{i<j\le4}\sqrt{1-(u_i\cdot u_j)^2}$. Opposite ridge angles in a parallelotope pair to π. The boundary exterior angles combine when sewing. The caps are constants at a given seed. Time is the existing volume clock between successive slices. No extra tick is assigned inside the caps.

$$
U=2c+\sum_{a=0}^{n-2}(v_{m_a}+v_{m_{a+1}})/2.
$$

Each ordered path receives weight
$$
\exp\left[-\sum_{a=0}^{n-2} g_{m_a,m_{a+1}}/(2G) -2B_c/(8\pi G)
-\frac{(U-M)^2}{2(sM)^2}\right]\prod_{a=0}^{n-1} \mu_{m_a}.
$$

The measure and implicit normalization are inherited from the [periodic run](METHODS.md). Sequence labels A through E correspond to seeds 0 through 4. The first four use s = 0.003. E uses s = 0.00075. The new duration variable makes a multiplicative constant in μ relevant. Half and twice in the data refer to scaling every μ. Direction sequences remain frozen inside each chain. The model has no sum over all rearrangements at fixed level.

[capped.py](capped.py) gives equal proposal rates to insertion and deletion. To insert c′ between neighbours a and b, use a uniformly chosen gap and propose with probabilities proportional to
$$
z_{c'}=\mu_{c'}\exp[(g_{ab}-g_{ac'}-g_{c'b})/(2G)] .
$$
The new path has exactly as many possible deletion positions as the old path had gaps. The Hastings factor is $\sum z_{c'}$ times the ratio of the budget factors. Deletion uses the reciprocal, and is impossible when the resulting neighbour transition is forbidden. Local level shifts, interval shifts and interval reversals are symmetric. There are $4L$ attempts per sweep independent of current duration. The allocation of $8L+100$ time nodes never saturated. Two opposite ramp slopes and a two-tent initial path give three starts.

The main 24,000 sweeps discard 10,000. E uses 48,000 and discards 20,000. Saving every twentieth sweep yields 2,100 or 4,200 correlated samples per size. Longer E runs at 96 and 128 continue each final stored path for 160,000 more sweeps with the first 20,000 discarded. R-hat refers to a simple split statistic for duration, action, volume, peak and width. It is a mixing diagnostic only. [cap_exact.py](cap_exact.py) compared the joint distribution of length and maximum level against all 87,381 paths with 2–10 nodes and levels 4–7. Total variation distances for the two examples were 0.00125 and 0.00501. [Check log](cap_exact.txt).

Width uses $(\sum v)^2/\sum v^2$ over nodes. The ensemble mean interpolates the node values on integer time around the exact midpoint between caps. Values beyond each history are zero. Height is the largest value of that mean. The reference is $2\pi^2R^3\cos^3(t/R)$ inside the poles and zero outside, with $R=(3\langle U\rangle/(8\pi^2))^{1/4}$. Relative error uses the L2 norm over the full common grid divided by the observed norm. The mean profile spread uses the same denominator for the norm of the pointwise standard deviations. Each individual spectral test uses that history's own U.

## Scalar quadratic forms

On a sphere with radius R the scalar radial operator on $y=\sin(t/R)$ is $[-(1-y^2)\partial_y^2+4y\partial_y]/R^2$. Its degree l polynomial eigenfunctions give $l(l+3)/R^2$. A separate smooth finite element test using 200 intervals returned 4.00002, 10.00098 and 18.00416 after scaling. Spatial coordinate trial functions span four further first harmonics on a perfectly round sphere.

[time_probe.py](time_probe.py) integrates a scalar constant on each instantaneous spatial section, linear in fractional time s inside a slab. Each moving facet has spatial normal n, normal displacement h and r incoming generators. Write $d^2=\tau^2+h^2$, with τ the slab's embedding separation. Its volume contribution is $w s^r d\,ds$ where w includes both antipodes. Projection of the embedding gradient of s onto the tangent plane gives $|\nabla s|^2=1/d^2$. Thus the stiffness weight is $w s^r/d$, whereas the mass weight is $w s^r d$. Four-node Gauss integration includes all required polynomial powers. The scalar extends constantly into each flat cap. A separate diagnostic artificially sets stiffness equal to volume for a unit tick.

The periodic test used 10 paths from each of three chains. The comparison in the graph uses D from the narrower periodic check and D from the ordinary capped run at the same nominal sizes. Their measured totals differ by up to roughly 6%. Each spectral value is scaled with its own measured radius. The periodic comparison is not an isolated single-parameter change. The endpoint construction and duration measure both change. The demonstration of a low mode on the old histories does not depend on the new runs.

[ambient.py](ambient.py) evaluates the four Cartesian spatial coordinates as trial functions directly on each lateral slab. The gradient Gram matrix is $I-\tau^2nn^\top/d^2$ in the spatial block. At s, the mean position on the positive facet is $C=C_0+s C_1$ from the signed sums of the generators outside the spanning triple. Its second moment equals $CC^\top+\sum_{j\in I}l_j(s)^2u_j u_j^\top/12$, with $l_j=1$ or s for inherited and incoming generators. The cap contributes $cI$ to stiffness and $c\sum_{j=1}^4u_ju_j^\top/12$ to mass. Central symmetry separates spatially odd trials from the radial trials. The trace of all five projected ambient gradient forms agrees with four times the volume. Reintegrating volumes directly over the used facets agreed with the binned clock tables to relative error below $2\times10^{-8}$.

[mixed.py](mixed.py) extends the spatial basis to $f=a(s)\cdot x$ with independent coefficient vectors at every time node and linear interpolation inside each slab. In increasing-level coordinates the unit normal of a moving facet is $(\tau n,-h)/d$. Orthogonally projecting the full gradient gives
$$
|\nabla f|^2=|a|^2-\frac{\tau^2(n\cdot a)^2}{d^2}
+\frac{2h(n\cdot a)(a'\cdot x)+(a'\cdot x)^2}{d^2}.
$$
The opposite facet gives the same quadratic form. Integrate using the same analytic moments of x and powers of s. Reverse the endpoints for contraction. [The six paths](mixed.csv) are a subset of the original E spectral sample. The constant spatial block is verified against the earlier matrices. These are variational subspaces, not a complete mode solve. These tests neither measure a Lorentzian wave speed nor establish gravitational polarisations.

## Removing the volume window

Define $T_{ij}=\sqrt{\mu_i\mu_j}\exp[-g_{ij}/(2G)]$ using allowed levels only. With spectral radius below one the total closed-path weight, up to fixed endpoint constants, is $Z=[(I-T)^{-1}]_{44}-1$. Let $h=(I-T)^{-1}e_4$. Summation over a marked slab yields mean duration $h^\top T h/Z$ and mean volume $2c+h^\top\mathrm{diag}(v)T h/Z$. The probability of staying at four is $T_{44}/[(1-T_{44})Z]$. [no_budget.py](no_budget.py) also sums first entrances to higher levels. Scaling the whole measure by a constant multiplies the spectral radius by the same factor. There is no normalizable duration sum at or above the critical value. A positive reward proportional to four-volume also cannot rescue an unbounded level limit with this cost. Even static transitions eventually exceed one because v grows cubically and static bend only linearly. A penalty per unit volume suppresses large volumes further.

## Spatial graph diagnostics

[signal_mesh.py](signal_mesh.py) matches section polygons by their three free bits and the remaining fixed signs. Comparing against the earlier explicit flag assembly on all 38 cuts at m=5,8,11,14 reproduced every neighbour. [signal_paths.py](signal_paths.py) uses 48 uniform landmarks, builds the cosine Gram matrix with inferred diameter twice mean landmark distance, retains the four leading coordinates and extends to independent query vertices by least squares. The error uses distances from 28 unseen sources to up to 1,600 unseen targets, normalized by inferred diameter. At m=37, calibrating only the central slice gave relative RMS radius errors of 2.93% against cube root of cell count and 8.01% against sine of polar time over the three smaller slices and three seeds.

[signal_waves.py](signal_waves.py) uses $4I-A$ on the actual cell graph. The grouped approximation restricts the field to be constant within each parent polyhedron, counting common triangular faces between parents and using the number of flags as mass. Only rows with full=1 are full graph eigenvalues. The grouped ratio at m=37 is 2.65, with quartet spread 4.2%. The absolute scale of its eigenvalues differs substantially from the direct problem. The direct results are more limited in size.

## Replay

Python package versions are listed in [METHODS](METHODS.md). In a fresh directory with copies of the Python sources and joint_0.npz through joint_4.npz the main commands are below. Use one BLAS thread. Several outputs use exclusive creation. Earlier sources and raw histories in the research directory are retained.

    python -B cap_exact.py
    python -B capped.py 3 40 64 96 128 24
    python -B cap_more.py
    python -B cap_data.py
    python -B ambient.py
    python -B cap_report.py cap_summary.csv cap_modes.csv
    python -B cap_holdout.py
    python -B cap_report.py cap_holdout.csv cap_holdout_modes.csv
    python -B cap_long.py
    python -B refine_check.py
    python -B mixed.py
    python -B no_budget.py
    python -B signal_mesh.py
    python -B signal_paths.py signal_paths.csv
    python -B signal_waves.py signal_waves.csv
    python -B signal_stats.py

The original periodic comparison requires the older together and extended folders. With those present run time_probe.py time_probe.csv, followed by checks_plot.py. The separate motion and routing tests are self-contained in radar_check.py, share.py, actual_share.py, walk.py, momentum.py and reversible.py.

## Directional control

[direction_check.py](direction_check.py) compares two trace-free matrices. The first is the mean outer product of the first m unit directions, less I/4, at the maximum level of a path. The second is the spatial coordinate mass matrix divided by its trace minus the stiffness divided by its trace. I use the Frobenius cosine, averaged over the 30 paths for each setting. This is a post hoc diagnostic. [frames.py](frames.py) generates two new sequences by QR of independent four by four Gaussian matrices with diagonal sign correction. The prefix still increments one direction at a time. [frame_probe.py](frame_probe.py) repeats the mixed test for A, F and G at L=80, with the same sample indices. Seeds 6 and 7 require the special generator binding in frames.py. Do not run the generic generator on these two seeds. The original control plan is in [FRAMES_PLAN.md](FRAMES_PLAN.md).

    python -B direction_check.py
    python -B frames.py
    python -B frame_probe.py
    python -B caps_view.py
    node check_caps.js

The HTML is standalone. The JavaScript check exercises 99 combinations using a simulated document. It does not assess rendering on particular monitors. In a copy with already populated runs the archived CSVs should be read directly. Replay scripts that create files exclusively need a fresh destination.
