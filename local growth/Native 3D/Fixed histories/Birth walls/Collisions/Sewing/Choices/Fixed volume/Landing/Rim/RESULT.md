# The birth front and a twelve-piece obstruction

26 December 2026 · [Exact proof](proof.py) · [Actual pieces and edge counts](forms_5_20261226_104814.json) · [Independent reconstruction](independent.py) · [Angular decomposition](ranks_20261226_103953.json)

**Decision. Close the length-table approach tested here.** Its inputs cannot assign the lengths consistently even for one 5 → 6 birth. This is a local geometric failure before applying the angular weight, counting histories, or simulating expansion. It explains why fitting another six-tick length would be unproductive.

## What is ruled out

Take the direct collision filling on a width-five torus, with one four-family insertion at (0,0,0,8). Keep the existing earliest clock. Assume the following.

1. A path of unit-time arrows fixes squared spatial distance by the tetrahedral family counts. For counts h the answer is (4 Σ hᵢ² − (Σ hᵢ)²)/3.
2. Without such a path, one function assigns squared spatial distance from elapsed ticks and the histogram of the number of intervening steps in all incident ordered simplices. The function can take arbitrary real values. Each common edge has one value.
3. Each ordered four-simplex has an ordinary three-dimensional Euclidean spatial projection of its five vertices. It may use its own frame. The Euclidean spacetime squared lengths are s + T²/9 where s is squared spatial distance and T the tick difference. Each spacetime simplex has positive four-volume.

**These conditions are incompatible.** The rank test only requires a necessary part of condition 3. It allows even some indefinite matrices. Failure is therefore decisive for the stated assumptions.

A general curved metric can have a different proper interval per clock step. A free length may depend on additional relationships, including which paths meet the edge. Either change leaves the scope of this proof. The underlying ontology, other fillings, and the de Sitter question remain open. If the quantity s is only an algebraic parameter in a four-dimensional metric, condition 3 needs a separate physical justification.

## Why this appeared in the width test

I grouped each bent triangle with every incident four-simplex, keeping the triangle position and all ten squared lengths per piece. I marked the front separately by events with missing primitive inputs. The coefficient of n² in a count is half its second difference. Widths 4–6 and 5–7 give the same 42 nonzero local patterns. The contribution below is to the raw Σ Aδ before multiplying by 0.04593.

| Part of the front | Coefficient |
|---|---:|
| Triangle contains a front event | +6.975845632 |
| Front event in a neighboring piece of its star only | −7.548128664 |
| No contact with the front | 0 |
| **Sum** | **−0.572283032** |

This is the width-dependent part of the earlier numerical fit. It is a measured decomposition over those widths. No all-size polynomial law was assumed. All 42 include an unresolved distance, and none of those 42 requires a change by the numerical feasibility repair. The average-rank starting prescription itself produces the term. No bent triangle whose entire neighborhood was fixed by unit paths appeared in the width 3–7 baseline data.

There are 20 distinct metric forms in these 42 patterns. I reconstructed spatial Gram determinants as rational numbers from the tick gaps and seed distances. Twelve of the 20 have a nonzero spatial determinant, and every one of the 42 patterns touches at least one of these twelve forms. This is compatible with the previous positive Euclidean and one-negative Lorentzian signature checks. Those checks alone allow a different normalization of the local clock.

### A small example

Two incident simplices in the width-four web contain the same edge joining vertex IDs 705 and 1133. With the neighboring ordinary whole-rank chords held at their seed values, put z = 9s on that edge. Even allowing the other fractional-rank chords to move, the spatial determinants in units of det(18G) reduce to

    −288(z − 9)²                 and                −288 z(z − 24).

The first piece requires s = 1 and the second requires s = 0 or 8/3. [Witnesses](certificate_20261226_104031.jsonl) · [Calculation](certificate.py)

The larger proof below also frees the ordinary missing chords.

## Exact elimination with arbitrary real distances

The selected 12 actual pieces involve 84 distinct edges. Independent breadth-first enumeration checked every one-tick-path distance and counted every incident simplex in the untrimmed web. The seven unresolved classes have identical full histograms within each class. Each variable below denotes **nine times** the unknown squared spatial distance.

| Variable | Ticks | Counts at rank gaps 1, 2, 3, 4 |
|---|---:|---|
| a | 3 | 24, 0, 0, 0 |
| b | 4 | 0, 12, 0, 0 |
| c | 5 | 0, 0, 12, 0 |
| d | 6 | 0, 0, 0, 24 |
| x | 4 | 12, 6, 0, 0 |
| y | 5 | 0, 6, 6, 0 |
| z | 6 | 0, 0, 6, 12 |

For each piece let M be its hollow matrix of 9s. Let P take differences to vertex 0, and let t contain the other four ticks relative to vertex 0. Then H = −P M Pᵀ is the spatial Gram matrix scaled by 18. Five spatial points in three dimensions require det H = 0. Nondegenerate Euclidean spacetime requires det(H + 2ttᵀ) ≠ 0.

Subtracting pairs of spatial determinant equations gives the exact necessary choices

    c = 33 or b − 15                  d = 12 or a + c − 6
    z = d or a + c + 6 − d
    y = c or b + z + 6 − c
    x = b or a + y + 6 − b.

The first four branches reduce by exact polynomial elimination and real-root counting. Three real roots force zero four-volume. The sole remaining necessary case satisfies

    b³ − 60b² + 1008b − 6912 = 0
    a = b²/12 − 3b + 33,    c = b − 15,    d = 12.

This cubic is irreducible over the rationals and has one real root. Each of the eight remaining choices for x, y, z violates at least one further spatial determinant equation. The script verifies a nonzero polynomial remainder modulo the cubic for every branch. No numerical tolerance or optimizer enters this elimination.

An earlier finite test allowed distances of signed walks of up to T tetrahedral steps. Ten assignments survived the first 20 shapes. One further piece rejected them all. The real-valued proof supersedes this finite search and the earlier partial symbolic scans.

## Separate check on transporting directions

One more distinction matters. The failure of a length table and the inability to use a single global displacement frame are different facts. For the latter, take a spatial component Y equal to family 0 steps minus family 3 steps. Let X₁ and X₂ be the unwrapped old increments of families 1 and 2. Sum the signed triangle closure Y₀₁ + Y₁₂ − Y₀₂ over ordered simplices, weighted by X₁ on edge 23 and X₂ on edge 34 and oriented by the auxiliary chart. Interior edge terms cancel, as verified directly. On widths 3–7 the boundary terms are 2n³ and −2(n+1)n². The difference is −2n² regardless of the assignment on the free edges in this frame.

On those webs the nonzero triangle coefficients are ±1. Hence for integer Y the sum of squared closure errors on those triangles is at least 2n². The slot construction attains that bound. A fractional comparison reduces that sum to 2n in the tests at widths 4–7. This mismatch is a vector closure diagnostic. It is not an angular action bound. In fact the slot assignment moves the location of the bends and still has invalid spatial projections. [Boundary sums](flux_20261226_103636.jsonl) · [Support check](support_20261226_103725.jsonl) · [Metric controls](compare_20261226_103833.jsonl)

## Stop condition and reproduction

Reject a proposal that uses only these inputs before any large simulation. A proposal with more information should first assign shared lengths on the 12 pieces in proof.py and meet the spatial and four-volume conditions, or specify exactly which assumption has changed. Passing this check alone would leave the rest of the geometry, dynamics and large-scale tests open.

For the short proof, place proof.py and forms_5_20261226_104814.json together. Run python -B proof.py with SymPy installed. For the independent witness check, keep the archive layout and run python -B independent.py from Rim. To regenerate the input from the full geometry use python -B full.py 5, then run both checks again. NumPy and SciPy are also needed for rebuilding. For the angular analysis the order is stars.py 3 4 5 6 7, sorter.py, rank.py and certificate.py 3 4 5 6 7, each with python -B. The optional transport and metric checks use flux.py 3 4 5 6 7, support.py 4 5 6 7 and contrast.py 4 5 6 7. Run scripts with assertions enabled. All analytical and simulation files are research artifacts only.
