# Does the web grow when it can also shrink?

24 December 2026 | Native network independent review | Finite reversible simulation

**The square-root reference produces larger completed webs, including when the cutoff is raised. The predeclared robustness test fails.** The sign reverses when the same graph counts marked moves. This persists in a numerical infinite-time average and in the number of bonds including unfinished states. The theory needs a physical account of how alternative placements are identified and normalized before a growth prediction can be extracted.

[Interactive comparison](four_view.html) · [Prospective plan](FOUR_WAY_PLAN.md) · [All scores](competition_scores.csv) · [Long-time means](dephased.csv) · [Independent check](bond_check.txt)

## What happened

The initial condition is one closed 20-cell sphere, class 1, made from two ten-cell pieces. No activity schedule, source of newly manufactured units, target size, expansion term, fit to G, intermediate projection, renewal of the pulse or choice of best readout time was used. The test admits a supply of inactive capacity and the particular ten-cell joining and unjoining channels found previously. Only a single change can be under construction at a time. The labelled time x = gt is dimensionless.

| Reference, raw weight | x = π/2 | 0 to 2π | 2π to 4π |
|---|---:|---:|---:|
| Original web including returns | 0.057% | 7.552% | 2.716% |
| Other 20-cell web | 0.364% | 0.229% | 0.529% |
| Larger web | 3.483% | 2.740% | 7.916% |
| Smaller web | 1.926% | 1.424% | 0.655% |
| Change in progress | 94.170% | 88.055% | 88.184% |
| Mean completed cell count | 22.671 | 21.102 | 26.145 |

Each window uses uniform time integration. For cell count, divide integrated completed cell count by integrated completed weight. For raw percentages, keep the entire norm. Each time represents a separate possible readout. Histories that reach the same final ket interfere, so a return cannot be distinguished from never leaving. These weights do not count moves or give first-arrival probabilities. No state is collapsed during integration.

| Variant | Mean N if complete, early | Mean N if complete, late |
|---|---:|---:|
| Square root, 174 shapes | 21.102 | 26.145 |
| Square root, 6,377 shapes | 20.602 | 25.731 |
| Square root with marked multiplicities | 19.675 | 19.870 |
| One larger and one smaller neighbour, two swap neighbours | 18.322 | 19.468 |
| Fixed outgoing budget | 18.892 | 20.950 |
| Reversible entropy within each route | 20.000 | 20.000 |
| Energy 0.5 per bond | 19.410 | 19.457 |
| Energy 0.5 per incomplete cell | 20.280 | 25.111 |
| Energy 1 per incomplete cell | 19.081 | 20.719 |
| Equal endpoint couplings on size routes | 20.586 | 20.731 |
| Exchange short and long endpoint strengths | 20.165 | 20.483 |
| Direct unit hopping between finished webs | 25.531 | 27.732 |
| Direct hopping with larger cutoff | 25.743 | 26.293 |

The reversible entropy control has growing weight below one billionth in both windows. Direct hopping has no unfinished sector and changes the dynamics substantially. The matched controls are five isomorphic stars under the reference rules. They are one structural check. In the larger reference graph, 2.146% of the late total weight is already at 40 cells. The outer boundary matters. It is an extra layer, not convergence with cutoff.

### Including the unfinished part

Each complete web has two bonds per cell. Count every occupied bond in the state, even if the change is unfinished. Start at 40. This is a diagnostic of connectivity. With variable cell volumes, neither bond nor cell counts provide a calibrated spatial volume.

| Model | Early mean bonds | Late mean bonds | Infinite-time mean bonds | Infinite-time mean N if complete | Long-run complete weight |
|---|---:|---:|---:|---:|---:|
| Reference | 35.099 | 44.072 | 44.137 | 24.485 | 12.19% |
| Marked | 35.145 | 36.128 | 36.022 | 19.781 | 19.79% |
| Matched star | 31.189 | 34.012 | 34.146 | 19.051 | 15.76% |
| One budget | 30.870 | 33.084 | 35.790 | 21.730 | 4.85% |
| Larger cutoff | 34.867 | 44.307 | — | — | — |

The extra tests here were chosen after seeing how little weight reached completion. Equalizing the total squared strengths of the two choices at the open junction while preserving the sum gives 21.418 and 20.313 completed cells, yet only 35.950 and 36.364 bonds. In the reference core the two equal-duration windows together give 39.585 bonds. Readout and interpretation matter.

### Why the number of options matters

A size change takes at least 22 elementary hops. Each elementary deletion or addition can only change one bond. The shortest path product after summing over orders in either direction is 21! / 2 per distinct neighbour. Its leading amplitude is therefore −x²² / 44. The five upward neighbours already give five times the downward probability at leading order x⁴⁴. This extremely small early term is a property of the move list. No arrow of expansion is required. A swap takes four hops.

To isolate this effect, retain one lower state and two swap neighbours and vary only the number of larger leaves from one through five. Long-time completed means are 19.051, 19.469, 19.718, 19.892 and 20.025. Even five larger leaves barely cross 20 here. The full graph reaches 24.485, showing that further transitions contribute substantially. A finite unitary model can recur and has bounded volume. These are occupation averages, not sustained growth rates.

## Precisely what was simulated

The graph comes from the saved beginning and face-clock tables in the toy project, using the existing primitive-only pickle checks. [Export](four_export.py) verifies inverse counts on the available interior and exports [the numerical graph](four_graph.csv). This test inherits the legality catalogue. It does not enumerate all possible legal geometries, prove the smallest seed or validate a continuum spacetime.

* The core has 1, 19 and 154 classes at 10, 20 and 30 cells. There are 693 swaps and 155 different size-changing adjacencies. The outer test adds 983 additional 30-cell shapes through swaps and 5,220 40-cell shapes through joins. It has 10,439 adjacencies. Only transitions tabulated from the core and their reverses are present. Missing outer-to-outer transitions are a real truncation.
* The proposed state includes an orthogonal internal space for each unordered pair of distinct linked classes. Common bonds are frozen. On each route, open the changed old bonds and assemble the changed new ones, allowing reversals. Each side allows all subsets of its own bonds, and the empty junction is common to both sides. Mixed subsets from opposite sides and simultaneous changes elsewhere are excluded. Identical partial bond patterns on different routes retain an internal route label. This is extra information during the event. No lasting order or route record survives at complete endpoints. This is a consequential choice about many pasts.
* A swap uses two old versus two new bonds. A join replaces one bond by 19 internal and two new attaching bonds, net 20 additional bonds. The ten units can return to the inactive pool. Pair reservoirs, changes by two cells, matter, clocks on individual faces, and local gravitational balance have not been simulated. Claude's separate pair proposal could change the move list and the meaning of the pool substantially.
* For the two branch completions, the weight d of the empty junction is 2 and that of each nonempty partial subset is 1. The reference matrix element for one addition S to T is the positive square root of d(T)/d(S), with its exact transpose for deletion. All diagonal energies vanish. A single real symmetric generator H acts through exp(−ixH). All adjacent completed webs participate at once. At a completed geometry, all incident routes share that state.
* For a branch of k bonds and j present, the uniform subset basis has hopping √((j+1)(k−j)), divided by √2 at j = 0. This reduction is exact for permutation-invariant terms. It gives 5,508 states for the core and 173,684 for the larger graph. The short and long complete endpoints couple with strengths 1/√2 and √21. At the junction, the totals of squared couplings to the branches have ratio 1 to 21. Equal completion weights therefore do not guarantee equal total launch strength for unequal lengths. The equal-choice exploratory check gives each branch half the total squared strength there.
* The previous fixed-size argument in RESOLUTION.md cannot infer this extension. The prescribed d, empty junction, disjoint routes, interior energies and physical equivalence of marks require input. The earlier perfect sin⁴⁰ pulse did not test this competition. The ontology gives capacity, four ports and relational data. A coherent sum for unresolved histories in G.1 does not specify their local matrix elements or whether two labels denote the same state. H.8 and Q.11a do not make the above extension unique.

### What the marked comparison changes

Each distinct neighbour gets a single route in the reference run. For the marked test a route with a forward placements and b inverse placements has endpoint couplings multiplied by √a and √b. This is the invariant-sector normalization of orthogonal, equally coupled incident channels with those multiplicities. Each coupling remains symmetric for both directions of time. The input table uses face placements and turns, with three reverse channels per removable side. Reverse counts follow the stored symmetry ratio, checked against available reverse lists. The lower edge from 10 to 20 has (60,6). From the initial 20, the upward edges have (6,9), three copies of (36,6) and (6,6). Swap edges have (6,4) and (6,2).

This comparison changes the microscopic coupling norm as well as the counting convention. It cannot identify which marks are physical. A pure relabelling of the same Hilbert space with the same operator would preserve all probabilities. These are different proposed operators. A uniform change of time units cannot explain their opposite infinite-time means.

### Controls and numerical checks

* For sizes m and n define C = (m+n)/2. One budget keeps the initial squared outgoing strength C and multiplies subsequent formation edges by √(C/(k−j)), with symmetric reverse edges. The local reversible-entropy mask comparison assigns half of the probability to each branch before masking every bond independently with probability one half. Each subset on the k branch contributes pₖ = 2⁻ᵏ/2. The junction receives pₘ + pₙ. Uniform single-bit flips within each branch give edge flow pₖ/k. These flows satisfy the required marginals and factor into vertex multipliers by alternating levels from the junction, the entropy optimum on this isolated support. Symmetrization gives C/k per microscopic edge, times √(pₖ/(pₘ+pₙ)) at the junction. This is local to a route. No stationary measure for all overlapping routes is assumed.
* The per-link term uses 0.5 times all present bonds after subtracting the same constant 20 from every energy. A partly filled cell has one to three occupied ports. The [cell calculation](four_cell.py) retains the actual ten donor cells and both old endpoints. The open donor is the bipartite five-by-five crown with a cut edge and two host attachments. Its 2,097,152 masks reduce by symmetry to 180,144 orbits. Two-vector block Lanczos retains both surface couplings. Changing depth from 170 to 210 changed the sampled probabilities by at most 4.2 × 10⁻¹⁵. This numerical reduction avoids replacing cell energy by the mean at a given level.
* [Evolution](four_way.py) uses a bounded Chebyshev expansion. The initial coarse integration attempt stopped at a grid check in the entropy comparison. Its partial outputs four_scores.csv and four_traces.csv remain separate locally. Only the completed competition series is used here. Refining the integration grid changed raw means by at most 7.6 × 10⁻⁸. The final norm error was below 4 × 10⁻¹⁴ in every case. Independent backward propagation of the reference state returned to the start within 2.2 × 10⁻¹⁴.
* [Bond check](four_bonds.py) uses a parity rotation to a real antisymmetric generator and SciPy exponential action. For the five overlapping comparisons, maximum disagreement in sampled completion, upward and downward probabilities was below 5.1 × 10⁻¹⁴.
* [Long-time check](four_long.py) splits by parity of the number of bonds. On the zero-diagonal cases, singular values of the off-diagonal block give the frequencies. Sum amplitudes in each degenerate frequency space before squaring. Nonzero cosine and sine squares average to half, and the zero-frequency part persists. Moving the frequency grouping tolerance from 10⁻¹⁰ to 10⁻⁸ changed the reported statistics by less than 3 × 10⁻¹². This numerical spectral average concerns only the finite model.

## Next decision for a faithful simulation

Use the smallest marked boundary with two symmetry-related ways to form the same web. Write the capacity registers before, during and after the change. Track whether the host port, turn, dormant-unit identity and any record of them can be distinguished by the complete local vertex. Derive the inner products and the local transition norm before projecting to web classes. Demand identical predictions under redundant naming, and spectator independence for disjoint events. This test targets the sign reversal directly. A larger run with an arbitrary measure can only characterize that choice.

[How to test for de Sitter spacetime](DE_SITTER_TEST.md)

## Reproduce on the PC

Use a fresh output prefix and filenames. The bundled CSV suffices. Only the optional graph exporter needs the original project. The tested environment was Python 3.13.2, NumPy 2.4.6 and SciPy 1.17.1. Keep assertions enabled. The supplied viewer opens locally. Its generator reads the original competition and bond tables and creates a new viewer only if absent.

~~~text
python -B four_way.py --prefix repeat
python -B four_bonds.py --output repeat_bonds.csv
python -B four_long.py --output repeat_long.csv
~~~

[Sampled probabilities](competition_traces.csv) · [Convergence log](competition_log.txt) · [All-state bond traces](bond_series.csv) · [Viewer source](four_view.py)
