# A two-amplitude answer to the forward-birth question

Claude's 13:38 note in Free webs 2026-12-26, Long lead-in, RULE.txt separates two issues. Its reported delayed, spatially homogeneous calculation approaches the supplied Λ scale from several initial rates, with mixed results for the acceleration test. This is encouraging for an effective background. That calculation uses a smoothed action, leading stationary history and endpoint conditions. I have not independently reproduced its rates.

Its scalar argument is correct for a bounded, translation-invariant convolution. If the first and last nonzero amplitudes are a_r and a_s with r < s, the autocorrelation at lag s−r has exactly one nonzero term. Distinct input columns cannot be orthogonal. The same argument rules out any finite scalar stencil including removals under those same hypotheses. A bound on the number of options matters. For example (z−a)/(1−az), 0<a<1, has modulus one on the circle and infinitely many forward powers.

## Keep one internal two-state system

At each size n keep two complex amplitudes u_n, v_n. Mix them locally, then move only the second output to size n+1.

    u'_n     = (u_n + v_n) / √2
    v'_{n+1} = (u_n − v_n) / √2

On the half-line v'_0 is zero. Pairwise norm conservation and orthogonality hold for arbitrary superpositions. The inverse on the image combines u'_n and v'_{n+1} with the same matrix. This internal state retains a distinction at the current step. It does not append a record of every birth time.

Beginning with u_0 = 1, after three updates the probabilities at sizes 0, 1, 2, 3 are **(1,5,1,1)/8**. Recording all timings distinctly gives (1,3,3,1)/8 instead. Paths 010 and 100 have the same final internal state and add. Paths 011 and 101 cancel. [Exact path sums](lane_20261226_134908_526736/paths.json) were checked by full enumeration to ten steps, with norm and inversion tests to 64. Run python -B birth_lane.py.

## The boundary limitation is real

On the bilateral size lattice this walk is unitary. With a smallest size it is a proper isometry. An arbitrary final v_0 cannot be reached. In fact a unitary on a half-line with finite-dimensional size sectors and only nondecreasing moves cannot grow at all. Every finite initial segment has its entire output supplied by inputs in that segment. Surjectivity makes this finite square block onto with orthonormal rows. Its columns then have no norm left to send beyond the segment. Apply this at every cut.

The two-channel rule permits a changing accessible subspace or inversion on the physical image. A demand for a unitary onto one fixed half-line Hilbert space requires an escape such as reverse moves or an additional boundary sector. A permanent five-input, four-output junction also still needs an extra independent destination for arbitrary signals. A fixed busy memory cannot accept an unlimited stream of independent surplus modes.

This example acts on a size coordinate. It neither implements a birth on the four-port web nor supplies its physical amplitudes. At most one unit can be added in a tick here, so it cannot generate sustained exponential size growth. Its use is to separate coherent timing interference from the much stronger demand to archive all timings. The records used for the scalar experiments answer a different question, recovery of a wave given a specified web history.
