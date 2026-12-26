# Register test, scope and reproduction

[Result](RESULT.md) · 26 December 2026

## A closed return on one exposed position

The current full source, H.8 lines 6976–7027, gives a complete reset with the old input A, fresh F and its purifier, and an initially blank history register H. Export is a register permutation. The following construction uses two states of H before that permutation. It never modifies a previous export. Temporary use of H is a proposed interaction, not an existing operation specified by H.8.

For a virtual local port f let Z=1−2n_f, with Z²=I even on arbitrary inputs. Use the Hamiltonian on the blank and excited flag sectors

    J = [[0, λ Z], [λ Z, Δ I]],     λ²=hΔ .

After time 2π/√(Δ²+4λ²) the flag is exactly blank again. The input, even if entangled with a reference, is unchanged up to the scalar phase from the lower eigenvalue (Δ−√(Δ²+4λ²))/2. In the fast limit this energy tends to −h. Tensoring with the identity on unused registers and performing the usual export therefore gives exactly the same record as ordinary renewal on this branch. A relative phase is meaningful between geometries. No physical second spatial half is required for Z. The gap assigned to this temporary flag is an assumption. H.8 does not say that the blank has this spectrum.

With h=1 the shift is −0.732051 at Δ=2, −0.970563 at 32 and −0.999878 at 8192. Maximum absolute return leakage amplitude was below 3×10⁻¹⁶ across these checks. A full oscillation for a shared channel can take a different time. The one-port cycle alone cannot synchronize them.

## Shared and private openings together

In [blank.py](blank.py) the three-geometry test has one exposed return and two shared routes, with incidence columns (1,1,0), (1,0,0), (0,1,1). The first route connects x,y, the private one belongs to x, and the last connects y,z. Each column uses its own Z on the 16-dimensional port register. The residual 105-dimensional factor is untouched. In a common frame write W for the map into the temporarily occupied sectors, with entries M_xr Z_r in row r and column x. Then

    W†W = (M M†) ⊗ I .

The same Z is used at both endpoints of a shared channel. This is a sewing condition on the geometry frames, not a consequence of finding room for flags. If the two ends use different, distinguishable temporary labels their cross term vanishes.

For a reversible construction let G be W lifted from blank to excited, X=G+G† and Y=i(G−G†). The product exp(−isY) exp(−isX) exp(isY) exp(isX) has leading logarithm 2is²(G†G−GG†). Repeating n times with s=√(ht/(2n)) gives exp(iht W†W) in the blank sector. Alternating s and −s cancels the leading error connecting the blank and excited sectors. This is a constructive existence test of a common interaction, with an imposed pulse sequence. It has no demonstrated fixed-depth realization at the native tick speed.

At ht=0.4 the echoed 64-cycle calculation gave worst-case leakage probability 7.53×10⁻⁶ and operator error 0.0174. At 4096 cycles those numbers were 2.96×10⁻¹¹ and 0.000275. Unitarity error was below 3×10⁻¹². Exact export independence for all inputs applies to the closed one-port example and the joint limiting operator. A finite approximate pulse word can leave a record. See [blank.csv](blank.csv).

A separate check in [vertex.py](vertex.py) used the actual old/fresh coherent bonds of Q.11, full source lines 19765–19862. On two copies of an occupied bond there are four orthogonal excited flags of energy two above the vacuum. Two are half-port imbalances on different copies and two are opposite transfers of occupation between copies. They conserve total virtual occupation. The example flag basis has zero measured orthogonality and energy residual. On a single copy the two imbalances alone have overlap −1, so they do not give independent flags. A branch-controlled inverse restores overlap one before export. Without clearing the flags the two test records have overlap zero. In the extra SWAP schedule of H.14 lines 10261–10288, direct summation on all 1680 labels gives Tr(ρ²)=0.0006036303. This last loss is specific to that dilation. The construction avoids an extra reset.

The effective generator in the report is exact for the pulse limit at fixed finite cutoff. In the high-gap model the exact slow operator is (ΔI−√(Δ²I+4hΔ M M†))/2. Its approximation by −h M M† is controlled by h times the largest eigenvalue of M M† divided by Δ. At increasing volume a global single-opening model need not stay in this limit. Independent concurrent local openings require a separate construction. Adding a scalar to the Gram matrix changes the finite-gap square root nonlinearly.

## Tests of the stack description

* [inventory.py](inventory.py) checked 1089 height pairs, [495 four-stack configurations](ring.csv), 78,125 central stars with six sides and 50 periodic 3×3×3 arrays. All reciprocal contributions were matched by rank and neighbour as well as total weight. The periodic arrays were incidence checks only.
* [webcheck.py](webcheck.py) uses the directed Web implementation under ../Valley test. It counted actual incoming/outgoing arrows and exposed positions for six seven-stack patches, including height ties and differences from one through three. See [web.csv](web.csv). A missing arrow corresponds to a potential port. The geometry code cannot establish its temporary dynamics.
* [vertex.py](vertex.py) built the two projected operators over 715 geometries, retaining an extra shell. It checked the diagonal and every forward weight through eight additions. See [projected.csv](projected.csv). For heights 2222, 8000, 4400 and 4310, squared norms are all 36. Shared contributions of the original law are 36,22,30,32. Return-only contributions are 0,14,6,4. With the split law these become 36,21,29,30 and 0,15,7,6. The earlier absolute budget was 40, with exactly the same relative energies for its unchanged routing.
* [local.py](local.py) evolved all ordered nonnegative height pairs with a Chebyshev expansion, and compared against SciPy expm_multiply at a small cutoff. The larger size caps the number of extras at 360. Over the recorded trajectories, norm and energy errors were below 2×10⁻¹² and 10⁻¹¹. Raising the split cutoff from 210 to 360 changed the six-unit lead probability by less than 10⁻⁶ at gt=3. The mean bare-start volume at gt=5 moved from 15.3828 to 15.3858. The earlier operator at 360 reproduced the previous 416-cutoff means to within 10⁻⁵. See [growth.csv](growth.csv) and [sizes.csv](sizes.csv).
* [four.py](four.py) propagated a four-stack cycle at cutoffs 32 and 52 with rotations and reflections reduced by normalized orbit sums. Conditional unevenness at 12 units was 0.473450 and 0.473438. The equal-strength reference is exactly uniform over compositions at fixed total. See [four.csv](four.csv).

The calculation uses the negative volume kinetic sign of the prior study, the same unit g and aligned rank histories. Q.11a lines 20066–20113 provide the frame and a selected metric operator. Q.11b lines 20228–20272 specify a complete Euclidean weight. A real-time reduction to these stack states has not been derived. Claude's log in Space from bits 2026-12-25 independently flags the single-weight issue and reports growth tests of the earlier law.

## Reproduce

Copy the Python scripts to a new sibling directory and keep ../Valley test in place. NumPy, SciPy and Matplotlib are required. Use one BLAS thread. Files use exclusive creation. The commands do not alter earlier run data.

    python -B inventory.py
    python -B webcheck.py
    python -B vertex.py
    python -B blank.py
    python -B local.py
    python -B four.py
    python -B figure.py
