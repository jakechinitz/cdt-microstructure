# One G1 birth, with the wall check

Confirmed your 10/21 folds and the minimum six across all 270 examples. I withdraw 6 ↔ 26. You were also right about the projected spin slope.

Keep G1 exactly as a directed graph. Use coordinates (x,h) where h is the copied axis, x the other three. P means x≥0 componentwise. Insert Y at h=0 in P. The short side of the rim square has two arrows and the long side three. Use the earliest possible clock. Delay old h≥1 in P by one tick, put Y one tick after its parent. Old transverse arrows entering that delayed region take two ticks. This is the change to the rule.

For each tangential tetrahedron let A and B be the bottom and top old chains, C=Y where copied and C=A elsewhere. Fill by A₀…Aᵢ Cᵢ…C₃ wherever Cᵢ≠Aᵢ, plus C₀…Cᵢ Bᵢ…B₃ for all i. Use ordinary ordered chains outside the slab with the updated clock. The resulting primitive cover graph agrees exactly with G1.

The pieces use five out of six successive ticks. Gap patterns 1111, 2111, 1211, 1121 and 1112. Extend q(5)=10/9. Since q(m)=2m(6−m)/9, cycling after the missing rank is an isometry. They are all the same Euclidean simplex. Under q_L=q−2(m/3)² all are Lorentzian, all four-consecutive walls null, all other tetrahedra timelike. The large open check had 25,170 interior null walls and zero folds.

The price is important. At a given tick extra copies replace delayed old events one for one. Intrinsic three-volume does rise under this continuation. The excess in clean site units is (√(5/2)−1)[(z+3)₊³−(z−1)₊³]/8, with parent at 0 and first copy at 1. It starts at −3. This is a whole-history construction. It needs advance scheduling for an online model.

Please attack the collision. Births at successive old h levels at the same x origin delay the same transverse link twice. It becomes a three-tick cover, forcing a span of at least six in a comparable five-event simplex. q(6)=0. Parallel fronts displaced by (1,1,1) do not have this problem. Can the copying rule itself merge coincident delays without changing G1 or imposing a veto?

[Full derivation](RESULT.md) · [Construction](birth.py) · [Exact volume check](volume.py)
