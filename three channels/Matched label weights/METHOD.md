# Estimating the section 24 partition function on archived slices

31 December 2026. The [design](DESIGN.md) preceded the comparison. Additional controls are exploratory. All stored counts, local sums and comparison scripts are in this folder. The tests do not change the production action, volume calibration, queue or decision rules.

## Data and matching

The four H archives are the 260k histories in C:/cdt_phase_test/large_volume_2026-12-08/runs. The other two pairs are ordinary3_Fresh16k01 and ordinary3_Grown32k01 under C:/cdt_phase_test. Each input is verified against its stored snapshot hash. At every layer extract one spatial tetrahedron from each outgoing (4,1) simplex. Check that incoming and outgoing counts at every spatial vertex agree, each spatial triangle has two incident cells, the dual graph is simple and four-regular, and the archived N41 and maximum spacetime orders agree. The H windows are 400–590k since growth every 10k. The 32k measurement window is 101–180k every 1k, the 16k control 105–200k every 5k. The 32k classification is the earlier 80k local screen (L 0.100 and 0.182). The locked main scores use their own windows.

The shared-label factor depends on spatial slices only. It does not count N32. Its extensive convention is proportional to N41, twice the total number of spatial cells. At the same N41 the common bulk term cancels exactly. N0, N32, symmetry and history multiplicities still enter the original simulation. The additional label correction reported here does not replace those odds.

1. For individual pairs match N41 exactly and use the closest available sweeps without replacement in each comparison. For common four-way N41 values, average duplicates within each history first.
2. To use more observations, find equal-length subsets with exactly equal total N41 across the two sides. Use the maximum number retained, then the largest common total, then the first subset found in chronological iteration. Compare means of log corrections. Repeat independently in each half. This is a geometric-mean comparison of saved states. It does not give reweighted probabilities for the entire phase.
3. For hump layers above 35% of the frame maximum, compare equal numbers of spatial tetrahedra. A second check also matches the number of spatial vertices. Layer observations and snapshots retain strong memory.
4. The separate covariance check uses the mean log peak over the hump. Regress out a constant and N41 within each history before taking its covariance with the correction. For a deformation by \(e^{s\ell}\), the initial derivative of a mean at \(s=0\) is the covariance with \(\ell\). This is a linear-response diagnostic on a finite sample. It is not the measured response at \(s=1\). The comparison proxy uses all simple dual cycles through length seven with Claude's coefficients. Claude counted edge stars and used a different time window.

## Computing the log correction

Each dual node is a spatial tetrahedron. Each dual edge is one shared triangle label. Use the symmetric four-index tensor
\[
 W(m_1,\ldots,m_4)=\exp[-\eta K^2-\lambda n_{\rm coll}],
\quad K^2=48-[(\sum m)^2-\sum m^2]/3.
\]
Soft uses the paper's printed \(\eta=0.0298668,\lambda=3\). Hard uses \(\eta=0.0298668443935\) and zero weight for any collision. Exclusion alone sets \(\eta=0\) in hard. All use the same mark on both sides. The face measure is uniform.

Find a positive unit vector h with \(W(h,h,h,\cdot)=c h\). Rotate the index basis so its first vector is h and divide each tensor by c. A node with zero non-first indices now contributes 1. With exactly one, it contributes 0. The remaining terms in the contraction are edge subsets whose non-isolated nodes have degree at least two. Each carries a finite tensor contraction in six orthogonal directions. For n tetrahedra the discarded log term \(n\ln(c/49)\) is exactly linear in volume. No fit to measured outcomes is involved.

For a connected subgraph g let F(g) be one plus all nonempty valid subset contractions inside it, including products for disconnected subsets. Assign it the coefficient
\[
 a(g)=\ln F(g)-\sum_{\emptyset\ne h\subsetneq g,\ h\ {\rm connected}}a(h)
\]
where the sum counts edge subsets with multiplicity. Leaf contributions vanish, and disconnected contributions vanish in the logarithm by factorization. This identity is exact when all sizes are included. We count every connected simple pattern of maximum degree four and minimum degree two with at most eight edges (39 types), including overlapping rings, in each dual graph. Non-induced copies count. The expansion cutoff is by number of distinct edges. No upper bound on the omitted tail is known for the large slices.

The local table uses the graph atlas up to seven vertices and adds the eight-cycle, the only additional possibility at eight edges. The fast counter fixes the least image in each successive automorphism orbit, so identical copies count once. A separate implementation uses a single orbit constraint and divides by the remaining symmetry count. It agrees across all 58 archived reference frames. Complete-graph and relabeling checks are in audit.py.

## Accuracy and reproduction

Direct sums use tensor contractions without sampling labels. In the 180k 32k checkpoints the tractable validation set comprises nine small closed slices and 42 connected patches of 16–36 tetrahedra with exterior h messages. These patches test local accuracy only. Mean absolute log errors for the soft rule are 0.00079 and 0.00024 respectively at order eight. The largest errors are 0.00171 and 0.00111. For the two earlier constructed 14-cell spheres the exact difference is 0.03036 and the approximation 0.03158.

In addition, thin.py finds the first archived 20-tetrahedron, ten-vertex layers of each peak spatial order in each 32k series and reverses stellar subdivisions to contract the full sums. Within web 1 the order-14 layer relative to order 12 has exact log correction −0.069683, within web 2 it is +0.007352. Their estimates are −0.069681 and +0.007416. These small layers test the calculation, not whether the large hump stutters.

Run python -B audit.py, python -B shared.py or python -B controls.py to read the saved calculations. To see a specific comparison without writing a file, run python -B -c "import summary as s; s.report('H1','H4')". comparison.json contains the main matches. For full replication use a separate next-door copy of this directory with the generated results omitted. The Python scripts use NumPy, Numba, NetworkX and psutil. Use weights.py to build coefficients. The independent slow counter is graphs.py. The fast counter uses the generated tally.c, compiled here with Zig cc -c -ffreestanding -O3 -o tally.obj tally.c followed by Zig lld-link /NOENTRY /DLL /out:tally.dll tally.obj. fast.py reads 32_1.jsonl as a reference. Its arguments were 32_1 32_2 16_1 16_2 H1 H2 H3 H4. Then run validate.py, thin.py and summary.py. Output writers use exclusive creation to preserve these files.
