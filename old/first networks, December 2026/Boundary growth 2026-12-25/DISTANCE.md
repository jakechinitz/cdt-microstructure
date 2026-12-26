# How much geometry can a signal recover from the bit graph?

**Conditional result.** In the isotropic vector-realizable rank-five ensemble, give each undirected bit-flip connection one step of travel time. Rescale the diameter to π. The resulting finite metric spaces approach the unit round four-sphere almost surely. Uniform probability on events approaches its normalized volume. This gives a distance test independent of counting a bulge. It is specific to this arrangement measure and this signal rule. Direction vectors build the graph and supply the comparison metric. The traveller only needs adjacency.

## 1. Distance

Write the zero-free sign string of a direction $x\in S^4$ as $s_m(x)$. Two events are adjacent if they differ in one answer. Each different bit must flip at least once. The shorter great-circle arc between two interior directions crosses precisely the separating walls, because its interior is a positive linear combination of the endpoints. Perturb endpoints inside their chambers to avoid ties or antipodes. The arc gives a path changing every different bit just once. Thus the graph distance is Hamming distance, with diameter m. A directed path from the chosen beginning also exists because the separating bits only change away from that beginning.

For fixed directions x and y at angle θ a uniform independent question separates them with probability θ/π. Consequently

$$
d_m(s_m(x),s_m(y)) / m \to \theta/\pi.
$$

This convergence is uniform, including for directions selected after seeing the graph. Fix a finite angular ε-net. The strong law applies simultaneously to every pair of net points. A sign at a point can differ from its nearest net point only if the question normal lies in a band of width ε around that net point's equator. The largest empirical band fraction over the fixed net tends to its common probability, which is $O(\varepsilon)$. Two such bands and the angular triangle inequality bound the error over all pairs. Take a countable sequence of ε decreasing to zero.

In particular every chamber shrinks in angular diameter since points in the same chamber have distance zero. Assign each vertex any interior direction. The distortion tends uniformly to zero and those representatives become dense. This proves metric convergence. It also means a normalized graph distance from any beginning approximates polar angle. The metric is undirected. This does not define a Lorentzian light cone between arbitrary events.

## 2. Why equal event counting has the same macroscopic volume

The two ends of every intersection line of four question hyperplanes give $2{m\choose4}$ points on the sphere. Their empirical probability tends weakly to the uniform distribution. Here is one proof. For any bounded continuous test function the expected average is the uniform-sphere integral by rotational symmetry. Disjoint quadruples are independent. Only an $O(1/m)$ fraction of pairs of quadruples overlap, so the variance is $O(1/m)$. Apply Chebyshev and summability along $m=k^2$. The proportion of added quadruples between consecutive squares goes to zero, extending convergence to all m. A countable dense family of continuous functions suffices.

To compare intersection points to event counts, cut the sphere at a generic equator. Project each open hemisphere radially onto its affine tangent plane. The question walls become affine hyperplanes in four dimensions. At every simple intersection of four walls, a generic linear functional picks exactly one of the incident chambers on which the intersection is its unique minimum. Indeed in the local four wall coordinates choose the signs of all four coordinates to make their contributions positive. This inequality holds throughout the chosen convex chamber. Two different vertices cannot choose the same chamber within that hemisphere.

A chamber chosen twice over both hemispheres must meet the equator. The equator has at most $2\sum_{j=0}^3{m-1\choose j}=O(m^3)$ chambers by the hyperplane recurrence. The sphere itself has $2\sum_{j=0}^4{m-1\choose j}$, differing from the intersection count by only $O(m^3)$. Thus after discarding a vanishing fraction on both sides we have a matching between intersection points and incident chambers. The matched distances go to zero by the shrinking diameter just proved. Hence equal event mass tends to round measure too.

It follows that the fraction of events in any **fixed macroscopic interval** of normalized distance tends to the integral of $3\pi\sin^3(\pi t)/4$ there. The beginning can itself be sampled uniformly among events. This proves a coarse shell statement, not relative accuracy of one-tick shells. The exact finite-m expectation for the refined tetrahedra under a solid-angle pole is the different calculation in [BRIDGE.md](BRIDGE.md).

## 3. Computational audit

[distance.py](distance.py) used breadth-first search from 12 sampled sources on each full graph at 6, 10, 16 and 20 questions, through 10,072 events. Every reachable distance matched Hamming and all vertices were reached. At larger sizes only the proven distance formula was used. There was no explicit enumeration of billions of cells.

The angle test uses 8,192 random pairs of directions and one nested random sequence for all sizes. Errors are fractions of the diameter. The last column is the square root of the mean binomial variance for those directions over repeated independent question sets. Pairs in the observed column share one realization.

| Questions | RMS distance error | 95th percentile absolute error | Predicted RMS scale |
|---:|---:|---:|---:|
| 16 | 10.81% | 21.22% | 11.86% |
| 64 | 6.00% | 11.89% | 5.93% |
| 256 | 2.84% | 5.53% | 2.97% |
| 1,024 | 1.23% | 2.43% | 1.48% |
| 4,096 | 0.66% | 1.30% | 0.74% |

[Results](distance.csv) · [BFS log](distance_log.txt)

## 4. What this buys us

The bit graph carries a macroscopic round distance even though assigning orthogonal unit cubes to the same incidence gives the wrong unrenormalized integrated curvature. Different observables can probe different limits. The calculation does not equate graph shortest paths, heat propagation, the full polyhedral metric or intrinsic distance within a refined spatial slice. It uses independent isotropic directions. A uniform measure over all valid question families or the stationary measure of the mutation sampler need not give this distribution. The ordered example in BRIDGE illustrates the gap. The next direct comparison is to evaluate the distance matrices of the mutation samples without ever assigning them vectors.
