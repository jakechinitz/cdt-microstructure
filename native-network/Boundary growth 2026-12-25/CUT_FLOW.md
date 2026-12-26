# Where the extra spatial cells enter

Companion to [the lattice proof](HISTORY_CROSSINGS.md) · 25 December 2026

I checked a different construction where a changing spatial section has four neighbours per tetrahedron. This is the [rank-five bit construction](BRIDGE.md), distinct from the [capped history sampler](CAPPED_MODEL.md). The test uses fixed histories and no fitted weights.

## Exact identity

Each history edge e has an incidence $w_e$, the number of four-cubes touching it. Look at a half-integer cut of a single cube. Its four successive sections cross 4, 12, 12 and 4 edges. Each crossing is a vertex of a simple spatial polyhedron within that cube. There are three incident edges per vertex and two polygon choices for each such edge. Thus the vertex contributes six tetrahedra in the subdivision by nested faces. Each tetrahedron has four spatial neighbours by the mesh construction.

For the whole cut the tetrahedron count is $F_t=6\sum_{e:t\to t+1}w_e$. Differencing gives the following additive contribution per event v on layer t.

$$F_t-F_{t-1}=\sum_{v:t(v)=t}D_v,\qquad D_v=6\left(\sum_{e\ {\rm out\ of}\ v} w_e-\sum_{e\ {\rm into}\ v}w_e\right).$$

This does not require assigning volume to an old or a new cell by position. Under time reversal each D changes sign. It is an accounting identity for a specified subdivision. It does not establish an independent transition for each vertex or an amplitude for that transition.

Four incoming and four outgoing edges can have unequal incidences here. For example at 10 bits, seed 31, tick 5, one such event has total incidence 30 in and 34 out, giving +24 refined tetrahedra. Another has 34 in and 30 out, giving −24. In the regular cubical lattice each edge touches eight four-cubes and this effect vanishes.

## Numerical audit

Using the [advance plan](CUT_FLOW_PLAN.md), I regenerated 10 histories with 5 to 20 questions. I enumerated directed edges, counted four-cubes incident on each and summed their contributions on each side of every layer. All 147 layer checks including endpoints agreed with the independent section-count convolution. All 49 available explicit [mesh checks](bridge_mesh.csv) matched in both cut vertices and refined tetrahedra. Every event had a reverse partner with reversed totals.

For 20 questions, use the first nonempty cut through the cut just before the central tick, so the changes include ticks 1 through 9, excluding the origin. This extra subtotal was examined after the planned gross counts. The two central cuts have identical size by complement symmetry.

| Seed | First count | Central count | Net increase | Net from events with four in and four out | Their share of all positive contributions over both halves, excluding poles |
|---:|---:|---:|---:|---:|---:|
| 31 | 768 | 193,560 | 192,792 | −168 | 1.26% |
| 32 | 816 | 207,264 | 206,448 | −552 | 1.40% |
| 33 | 1,056 | 188,616 | 187,560 | −312 | 1.42% |
| 34 | 816 | 193,728 | 192,912 | −384 | 1.36% |

For example in the first history only 742 of 10,070 interior events actually had four in and four out. Of those, 342 changed the incidence count. The other event types supplied the entire net increase plus 168. A mean close to four predecessors and four successors cannot be substituted for the exact degree condition.

## Interpretation

Maintaining four spatial neighbours is compatible with a growing number of tetrahedra in this construction. The growth in these examples relies on temporal events with other degrees. Attributing the profile to a regular history with only four-in, four-out events would miss the main contribution. The fractions are a description of four examples. Conditioning a new ensemble on degree could change the result.

Spatial counts depend on the subdivision. For example, with orthogonal unit four-cubes, a section at height s has three-volume $2\sum_{j=0}^4(-1)^j {4\choose j}(s-j)_+^3/6$ by differencing the clipped simplex volume and multiplying by the norm of the height gradient. At half-integer heights the relative volumes are 1, 23, 23, 1. The refined counts have ratios 1, 3, 3, 1. A claim of physical expansion would require a choice of volume measure and a test of propagation or separation of persistent tracers. There is no derivation of a de Sitter growth law here.

[Summary](cut_flow.csv) · [Layer counts](cut_layers.csv) · [Event types](cut_events.csv) · [Audit code](cut_flow.py). To reproduce in a fresh directory, copy cut_flow.py, bridge.py and bridge_mesh.csv there, then run python -B cut_flow.py with NumPy and SciPy available. It creates the three result CSV files using exclusive creation.
