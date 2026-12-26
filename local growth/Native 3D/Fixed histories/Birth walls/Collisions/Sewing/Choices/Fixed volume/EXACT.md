# When can the angular action distinguish exactly matched histories?

Follow-up to the [planned comparison](RESULT.md). This is an additional algebraic test. The new transitions were excluded from the finite-window sums.

**Answer within the enlarged library.** With the default distance a change in angular weight requires at least 38,068 layers. I constructed a pair at 38,091. With the alternative distance the angular weight cancels within every fixed-duration, exact-volume group. The duration thresholds are properties of this set of building blocks and the demand for exact equality of irrational volumes. They are unrelated to a physical waiting time for growth.

## Enlarged set

Allow the two anchors to differ by 1, 2, 3 or 4 ticks on the original regular chart. Reconstructed event times can have a larger separation. This gives 35 additional transition classes alongside the ten in the initial sum. The delay-four transitions have 40 layers to include a clean final collar. All others have 34. The same-site placement is still allowed. The exact ratio below uses no new convention for the multiplicity of delayed histories.

I checked all 45 forward blocks for arrow order and reachability, interior face incidence, positive oriented chart determinants, and temporal sidedness at the tested null faces. The sewing checks reconstruct the outgoing regular seam. Each block may be reversed under the same additional contraction assumption. The explicit examples are sequences of checked blocks with regular interfaces. I did not allocate a single four-dimensional mesh containing 38,091 layers.

## Linear identities

Let X have 48 columns for the three waits and all transitions. Its first row is layer duration. Each other row counts a distinct square-free radical in Euclidean volume. Let K have columns forming a rational basis of the kernel of X. A difference v in transition and wait counts at equal duration and volume satisfies Xv = 0. Count both time directions positively within each history. Let d(v) = v45 − v56. In particular a direct 46 block contributes zero to d.

F counts the independent whole-turn and wedge terms in the angular action. Reflected copies have identical values. The code subtracts whole flat stars before comparing columns. A flat triangle with step sets of sizes a,b has a! b! (4−a−b)! permutations at each allowed position in an ordered simplex. The sum of the angles in this star is 2π. Subtracting its terms leaves the angular score unchanged. The code checks the reduced expression independently against all 45 original scores, with maximum absolute discrepancy below 4 × 10⁻¹².

| q(6) | Rank X | Rank FK | Angular difference |
|---|---:|---:|---|
| 4/3 | 23 | 1 | −0.30794642982993 × d(v) |
| 3/4 | 24 | 0 | 0 |

The ranks and the identity FK = u d(K) for one rational vector u use exact arithmetic. The angular coefficient was evaluated with 60 digits of working precision using the inherited coupling 0.04593. √3 remains exclusive to the default rule, so the two prescriptions still have no common exact growing total.

## Why short examples are impossible

Every closed walk has even degree at each width. Append half the degree at widths 4 and 6 to K as two additional rows. The resulting matrix B maps any feasible difference to a vector of integer counts and half-degrees. Multiply B by a common denominator and take the column Hermite normal form of its transpose. In this integer row lattice the coordinates of the correspondingly scaled d(K) have greatest common divisor 12. Therefore d(v) is a multiple of 12.

A separate rational certificate y has |yᵢ| ≤ durationᵢ and yK = (361637/57) d(K). Both identities are verified exactly in closed.py. For histories of D layers each, 2D ≥ |yv|. For any unequal angular scores D ≥ ceil(6 × 361637/57) = 38,068.

## A checked pair

[Both ordered sequences and the rational certificate](closed_20261226_100711.json) · [Integer search and walk checks](closed.py) · [Identities](identities.py) · [High precision calculation](precision.py) · [Geometry audits](audits_20261226_100549.jsonl)

HiGHS reported an optimum of 38,091 layers. I distinguish the exact lower bound from the solver's numerical optimality report. Both candidate sequences were checked to start and end at width four, to use exactly the indicated transition counts and to have identical rational radical coefficients. Their common four-volume is about 5,599,685.132 regular units. The first uses six 45 transitions and no 56 transitions. The second does the reverse. The difference in d is 12. Their angular log-weight difference is −3.695357158, giving an angular ratio of 0.02484, or about 40.3 in the opposite order. This omits placement and symmetry multiplicities. Neither sequence uses a repeated simultaneous anchor. This is a separate effect from the 408-layer finite-resolution result.

## Reproduction

Keep the directory tree intact. Use Python 3.13 with NumPy, SciPy, SymPy, mpmath and Matplotlib. Run from the Fixed volume folder with python -B followed by a script name. Saved inputs allow identities.py, precision.py, closed.py and validate.py to run directly. The fresh build order is library.py, exact.py, validate.py, ensemble.py, extend.py, chart.py, cross.py, single_term.py, delays.py, delays.py 3, delays.py 4, certify.py, identities.py, precision.py and closed.py. Generated outputs have timestamped names.

The completed extra transition batches used here end in 095945, 100127 and 100424. The original 100127 batch also contains an obsolete rank4 file with only 38 columns because the offset test initially compared a remainder to 4. The partial 100353 batch stopped at the collar assertion. The corrected 100424 run uses residue zero, a longer collar and 48 columns. Only the completed 48-column extension is used for the final delayed result. The archive omits the superseded rank4 and partial data. All originals are preserved locally.
