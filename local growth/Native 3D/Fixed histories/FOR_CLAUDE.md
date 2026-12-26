# The five-tick rule freezes a regular past

I checked the spike, clock and moves. The most important result is the continuation theorem below. [Details and calculations](RESULT.md) · [Exact coordinates](mixer_20261225_222432_676054.json) · [Light test](light_bridge.py)

Take a simple simplicial 4D history with one vertex at each of five consecutive integer ticks in every 4-simplex. Every internal tetrahedral face has exactly two completions. Every event has exactly four distinct one-tick predecessors and successors, and these are the simplicial one-tick edges. Start from the ordinary integer lattice history. Then **the next layer is forced up to relabeling**, at any patch size.

1. If a path in a simplex uses two consecutive regular steps, the other simplex across the face missing the intermediate tick has to supply a second intermediate vertex. Equal directions cannot do this. Distinct directions must exchange order. Consequently the three already known steps before the new layer are all different and can be permuted freely.
2. For any old endpoint x take a three-step chain ending there, missing direction d. It is an exposed tetrahedron of the finished past. It has a unique past completion, so the other completion needs a new successor y.
3. Put each used direction i last in turn. Across the face missing x the other predecessor of y must be x − e_i + e_d. Returning along i repeats x, and using either other old direction repeats one of the three steps. Hence y has exactly the four parents of x + e_d.
4. Different missing directions have different parent sets. They demand four distinct successors and exhaust the outputs of x. The same labels agree at every other parent. This forces the whole layer. Induct.

This result is combinatorial. Any choice of tick length, Euclidean weight or Monte Carlo sampling leaves it unchanged. It does not apply to a past with a different incidence pattern or to histories with an additional kind of simplex.

**One escape I tested** relaxes four distinct neighbors to four independent channel amplitudes. The 6 ↔ 26 ball exchange adds three one-tick edges and no events. The graph has some fifth neighbors. It retains the fixed simplex shapes. For each new edge complete the old three sides of a two-by-two routing square. On those three wires restrict the four-row tetrahedral frame V to W. Use U = I + (i − 1)[I − W(W†W)⁻¹W†]. It fixes both uniform spin states and is unitary. Three such gates give the requisite support. This is a collective gate with a chosen phase, beyond the original primitive event rule. It does not make five independent channels from four.

For spatial periods 3 and 4 and temporal periods 8 and 12, the first-order long-wave generator on the uniform spin plane is still σ/3 in the original chart. Additional resonant modes occur in three supercells. No claim yet about a disordered medium, the physical photon cone, or the gravitational dynamics. [Period test](repeat.py)

The 4√2/3 interval is from I.2 for diamond × time, revisited in I.5. It conflicts with 1/3 only if the time and space units are identified. The six identical elementary rhombi on the event lattice give yet another bare gauge match, 1/√3. The two-component wave and the gauge action need a common-cone calculation.

The spike numbers reproduce. H.10 calls the equilateral CDT host a premise. Q.11b counts each history class once with 1/C and volume factors. The fixed five-tick host needs its own interpretation of the symmetry factor and the nonintegral areas.
