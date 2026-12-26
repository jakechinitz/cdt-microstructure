# Reproduce the matched comparisons

Use Python 3.13 with NumPy, SciPy and Matplotlib. The programs use local geometry routines adapted from the previous History counting folder. The only geometric change to multi.py here is the option of a common bounding window. No paper or prior run was edited. The package contains the seed triangulations, the scripts and the aggregate tables. Local expanded combination lists are redundant and can be regenerated.

## Quick check

From the extracted directory, use the following commands. The output names must be fresh.

    $env:OPENBLAS_NUM_THREADS='1'
    $env:OMP_NUM_THREADS='1'
    python -B inverse.py
    python -B inverse.py --target 0.10
    python -B partition.py replay

The last command takes the saved seeds and rebuilds the sums as replay.csv. Existing references to sums.csv in result.py use the original calculation. To repeat all comparison steps, put the Python scripts and the top-level seed JSON files into a fresh directory, then use

    python -B partition.py sums
    python -B result.py
    python -B picture.py

## Definitions and limits

In valley.py, O=(0,0,0,0), P=(0,1,0,0), L=(0,0,1,0) and D=P+L in the four forward directions. An extra event splits an existing family-0 link. samev0 and samep0 are O,P,L with either D or 2P. Suffix 1 adds 2P+L. Each accepted pair has identical boundary wall orientations, vertex clocks and squared lengths checked by ID, with the time contribution derived from the equal clocks. For the stacked cases the four digits give occupancies at O,P,L,D. The first comparison 1111 against 1201 is rejected, as shown in preliminary.csv. Tick differences there count the symmetric difference of keyed time pairs, twice the number of changed readings for the same wall set.

Seed 0 favours the initial Delaunay simplices. Seed 1 uses an explicitly different numerical search objective. These are algorithms to exhibit distinct metric edge sets. No probabilities are assigned to solver outcomes. To regenerate seeds, run these commands in a separate, empty working folder containing the scripts. Solver versions and available time can change the feasible selections, especially the second objective.

    python -B valley.py 1111_1.15_1.95_0 1201_1.15_1.95_0
    python -B valley.py 2111_1.15_1.95_0 2201_1.15_1.95_0 2110_1.15_1.95_0 2200_1.15_1.95_0
    python -B valley.py 2111_1.15_1.95_1 2201_1.15_1.95_1 2110_1.15_1.95_1 2200_1.15_1.95_1
    python -B valley.py samev0_1.15_1.95_0 samep0_1.15_1.95_0 samev1_1.15_1.95_0 samep1_1.15_1.95_0
    python -B valley.py samev0_1.15_1.95_0_4.0 samep0_1.15_1.95_0_4.0

The geometry checks on the seeds cover the central arrow set including all extra events, port cap, Euclidean positive and Lorentzian single-negative signatures, orientation and internal wall pairing, connectivity of hinge links, original external boundary and embedding volume. The metric four-volume is separately calculated and is not constrained equal between histories. The direct Regge calculation uses the boundary half turn and interior full turn of Q.11b. Areas come from the web metric. We have not proved that all these continuously valued areas and timelike separations belong to the paper's fixed-facet host.

## Two calculations of the fixed-edge sum

skeleton.py enumerates all five-cliques in the retained undirected metric graph. It keeps nondegenerate candidates with absolute embedding determinant above 1e−8 and both signatures passing the inherited 0.001 thresholds. Each candidate is a binary variable. Each tetrahedral wall is either empty or shared exactly twice with opposite orientations in the interior. Exterior walls appear once with prescribed orientation. Every retained edge must occur. The fixed marked boundary and directed ranks specify the vertices. Each allowed selection counts once. This is a finite combinatorial domain. Checks do not establish global Lorentzian causality or the equivalence of every such selection to a physical history of the paper.

partition.py evaluates the sum by eliminating Boolean variables. Each included simplex contributes its negative area-weighted dihedral angles and volume term. Each present interior hinge contributes its full turn once. Boundary contributions common to all fillings cancel in relative factors. Absolute values are restored from the directly scored seed. In sums.csv log0 is log count. log1 and log2 are the log Euclidean sums at κ=0.0459 and 0.0768. log3 and log4 are log magnitudes of unit-phase sums at those strengths. log5 and log6 use Euclidean four-volume prices 0.10 and 0.12 at the lower strength. log7 is the analogous phase diagnostic at 0.10. The coherence columns are absolute sums relative to the seed magnitude times count, which need not be bounded by one for real exponentials.

complete.py independently enumerates wall-compatible choices by backtracking within components of the same constraint graph, scores the local replacements with their boundary terms, and combines disjoint factors. For example the largest alternative has four two-option components and one with 36,864 options. Its 589,824 selections matched the elimination count and weighted sums. This verification is slower and creates a large optional cache. To reproduce, start from the supplied top-level JSON files and scripts in a new folder and execute

    New-Item -ItemType Directory sets
    python -B complete.py 2111_0 2201_0 2110_0 2200_0 2111_1 2201_1 2110_1 2200_1
    python -B complete.py samev0_0 samep0_0 samev1_0 samep1_0 samev0_0_4.0 samep0_0_4.0
    python -B partition.py verified

The last command automatically compares the eight sums per graph with any completed independent lists in sets. The separate flips.py test verifies the available single local replacements. Run it with arguments 2111 2201 2110 2200 in a fresh folder with the seeds and scripts. The contrast ratios, rule assumptions and decision are in RESULT.md.
