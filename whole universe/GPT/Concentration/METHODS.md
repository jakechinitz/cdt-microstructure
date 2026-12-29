# Update, checks and reproduction

## Rotation rule

The chosen cut has vertices a,b,c,d,e. All five tetrahedral subsets must be spatial walls, with no simplex on the five vertices. The exterior vertices of incident simplices must separate into two disjoint groups. Every opposite point across each spatial wall on the positive side must belong to one group, and all negative ones to the other. The code restricts the total incident patch to 1,200 pieces. This cutoff and the collar tests are symmetric under the permutation.

Replace a,b,c cyclically on the future side only. A 3-cycle preserves orientation and is an isometry on the shared spatial boundary. The permutation extends over its abstract four-ball. Relabelling one side preserves all individual simplex types and its internal incidence. The disjoint exterior groups avoid accidental identifications. The past side remains fixed. For potential offsets h on the cut, an edge from vertex i to an exterior point z keeps its arrow and receives winding W(i,z)+h(i)−h(πi) after i is sent to πi. Each boundary subface cone is checked. Every potentially new shortcut passes through one of the three rotated points. Search from all three for a shorter winding-one walk and require a surviving or replacement walk of length ten.

The proposal chooses a random simplex and ordering. The first three positions choose the rotation triangle, the fourth a spatial wall extending it. Draw another incident simplex uniformly at that triangle and choose one of its two remaining vertices uniformly to complete the set. Reject duplicates and ineligible cuts. Choose one of the two 3-cycles fairly. Each of the two relevant walls belongs to two simplices and the triangle degree is unchanged. The marked forward and reverse paths thus have the same probability, including the coin for the inverse. The target weight is unchanged because vertex and piece counts, arrows up to relabelling of the patch, and types are preserved. This is a Monte Carlo update. It does not add a physical torque to the action.

The guard accepted 4,599 out of 5,760 attempts on six saved probes. Each accepted attempt was inverted and compared to the original connectivity, labels and winding using two checksums. Independent Python checks verified 12 saved examples including global orientation, cones, winding, volume and type counts. This checks local balance and the implementation on examples, without an ergodicity proof.

## Statistical and geometric measurements

Production log weight before symmetry factors was V ln 4 − 0.8 N − 0.0005 (N−512)² for V vertices and N pieces. Per 96 attempts in expectation there were eight tent attempts, eight generalized triangulation attempts, two arrow-block attempts, one rotation and 77 other attempts. One sweep is 512 attempts. The control uses the extra slot for an ordinary attempt. No step discards rejected states when measuring. The 49,152,000 new production attempts exclude preparation. Time is periodic on S³ × S¹. The ten-edge graph circumference is an assumption.

For incidence nᵢ define pᵢ = nᵢ/(5N). The concentration of the remaining points is (Σ pᵢ² − p_max²)/(1−p_max)². Peak share is 5 p_max. The autocorrelation diagnostic uses adjacent-lag pairs with a running minimum and a positive cutoff. The chain estimates use 400 recorded samples per start. Slow drift can bias the comparison.

packing.py independently enumerates complete five-vertex spatial subgraphs with all five walls present. It verifies a potential for winding on the complement and opposite orientations on the two sides. To maximize disjoint cuts, choose a vertex shared by many remaining candidates. Branch on including any one containing it, or excluding all containing it. A candidate with no conflicts can be included without loss. Recursion and memoization give an exact maximum. One maximizing set is recorded. Removing dual edges across those cuts gives a cyclic sequence of components. Component volumes generally depend on the particular maximizing set. cuts.py also records greedy choices separately.

arcs.py tests oriented intervals between cuts of the chosen set with endpoints assigned constant clock values. Feasible intervals are combined into one periodic clock, with a positive affine rescaling of each interval. This is a search for existence. No rate or preferred phase spacing follows. Numerical failures and alternatives to the chosen pack leave upper bounds open. verify.py rechecks the final integer clock coefficients using cofactors of the signed Gram matrices and orientation along every arrow. The preimage test checks every translated clock level meeting each simplex. Each intersection must be a face of the cut and all five walls must appear with multiplicity two. The strict test uses all 4-simplices, including those far from the candidate.

## Reproduction

The archive contains the Concentration folder and selected dependencies beside it. For the supplied evidence, run the following from Concentration with Python 3.13. The first command needs only the standard library.

~~~powershell
python -B verify.py
python -B summary.py
~~~

For a fresh run, copy the source files with extensions .py, .c and .h into a fresh sibling folder alongside the packaged dependencies. Keep the results separate. Use Zig 0.13 on Windows and Python with NumPy, SciPy, Clarabel and Matplotlib. The programs use exclusive creation for most outputs. Do not disable assertions.

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -B build.py zig
python -B audit.py
python -B launch.py 0 1
python -B metrics.py
python -B cuts.py
python -B summary.py
python -B timecheck.py
python -B packing.py
python -B levels.py
python -B arcs.py
python -B verify.py
python -B picture.py
~~~

The original timecheck.py was also run while part of the sample was still in progress. The completed certs12.csv replaces the preliminary seven-row list. The clock searches may vary numerically across machines. Supplied .clk files store a denominator and integer potentials in global vertex order. The archive includes the 19 successful interval clocks and their source snapshots. A zero in arcs.csv means no multi-cut certificate found by this search. maxima.csv gives the geometric maximum. The labels turn and prior refer to the new proposal mixture and to the previous control.
