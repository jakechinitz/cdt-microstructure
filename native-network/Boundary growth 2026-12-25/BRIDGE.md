# A four-port slice of a bit history

I read [Claude's local log](<../Space from bits 2026-12-25/LOG.txt>) and hist7.cpp after the joint-sweep experiments. These are independent calculations for the vector-realizable case. Claude samples sign arrangements by mutations and beginnings by event count. My distribution samples independent directions and a pole by solid angle. The distinction affects the finite-size curves. The separate periodic sweep experiment in [README](README.md) has its own time, metric, counting and weight.

## The construction

Choose $m$ generic vectors $u_i$ in five-dimensional Euclidean space. A direction $n$ answers the questions by the signs of $n\cdot u_i$. These strings are exactly the vertices of the zonotope $\sum_i[-u_i/2,u_i/2]$. Maximizing the scalar product with $n$ chooses one end of every segment. Adjacent chambers across a single wall differ in one answer. Their vertices share an edge. The boundary of this five-dimensional body is a four-sphere made of $2{m\choose4}$ combinatorial four-cubes, two for each choice of four free generators. No random-history action occurs here.

Fix a generic pole and orient the vectors so the pole has all zeros. Give each vertex its Hamming distance from the pole. Extend the height affinely inside each cube. In a cube with minimum height $h$ the height is $h+\sum_{i=1}^4 x_i$, $0\le x_i\le1$. This agrees on overlaps. The cut at $t+1/2$ has the following exact rule.

| $t-h$ | Section | Number of flags |
|---|---|---:|
| 0 or 3 | tetrahedron | 24 |
| 1 or 2 | truncated tetrahedron | 72 |
| otherwise | empty | 0 |

For every nested chain of vertex, edge, polygon and section cell take its barycentric tetrahedron. A neighbour changes one rank in this chain. At every rank there is exactly one replacement. These are four distinct neighbours. Orientability gives a bipartite graph since each common face has the same induced rank order in both incident flags and opposite boundary orientations. All shared polygonal subdivisions agree. The bit-flip edges crossing the cut are **vertices** of this slice. The tetrahedra are new spatial cells. No original bit event gained four links to the future and four to the past.

Why the slice closes as a three-sphere in the realizable case follows from the height function. Use also a global linear height with gradient opposite to the zero pole. Its change on every edge has the same sign as the bit height change. At a vertex take a small convex vertex figure. The boundary of the figure is the local link, with simplices supplied by the incident four-cubes. A linear cut splits it into two balls except at the two extrema. Changing the magnitudes of the vertex heights on this link while preserving all signs leaves the two pieces combinatorially equivalent after subdivision. Hence Hamming height has the same regular local passage at every intermediate vertex. No edge is level, and simultaneous vertices share no horizontal edge. The first section surrounds a single minimum, and the regular passages preserve its topology.

[bridge_mesh.py](bridge_mesh.py) constructs the flags explicitly. The 49 tests used every cut for m = 5, 6, 8, 10, 12 and four cuts each at 16 and 20. Every graph passed distinct degree four, reciprocal rank matching, connectivity, bipartiteness and the parent Euler check. The largest had 193,560 tetrahedra. See [bridge_mesh.csv](bridge_mesh.csv). This settles a four-port **refinement** question. Fixed microscopic capacity per cell, the H.9a inversion maps, a local birth operator and exactly four links per original event remain open.

## Which measure gives the curve?

For independent uniform generators and a fixed independent pole, a uniformly chosen facet normal is isotropic. Given angle $\theta$ from the pole, a remaining generator gives different signs with probability $p=\theta/\pi$ by rotational symmetry. All $m-4$ remaining signs are conditionally independent. The four free bits can start at zero. Thus the facet offset is binomial with $m-4$ trials and success probability $p$. The normalized density of $p$ on the four-sphere is $3\pi\sin^3(\pi p)/4$.

Every facet contributes a total of 192 tetrahedron-ticks, with fractions $(1,3,3,1)/8$. Therefore the expected normalized profile is exactly the distribution of

$$
t=X+Y,\qquad X\mid p\sim {\rm Binomial}(m-4,p),\quad
Y\sim {\rm Binomial}(3,1/2)
$$

with independent $Y$. This proves the large-size sine-cubed limit of the mean. For example the mixed probability at $j$ is the density averaged against a Beta$(j+1,m-3-j)$ kernel divided by $m-3$. Those kernels concentrate as $m$ increases. There are $384{m\choose4}$ tetrahedron-ticks, so width grows as $m$ and peak as $m^3$. The powers of total are then 1/4 and 3/4. This is a consequence of the dimension and ensemble. Individual histories need separate tests.

[bridge.csv](bridge.csv) counts flags without storing the full graphs. Selected relative errors use the full vector, the same total and tick midpoints.

| Questions | Samples | Mean vs sine³ | Mean vs fitted Gaussian | Mean individual sine³ error | Fraction individually closer to sine³ |
|---:|---:|---:|---:|---:|---:|
| 10 | 300 | 8.30% | 2.99% | 8.80% | 2% |
| 20 | 160 | 3.42% | 3.57% | 5.00% | 39% |
| 28 | 80 | 1.84% | 3.94% | 3.89% | 66% |
| 36 | 40 | 2.39% | 4.29% | 3.92% | 73% |
| 48 | 16 | 1.20% | 3.80% | 2.93% | 81% |

At 48 the mean differs by 0.30% from the finite-size integral. Sixteen histories give limited precision. The analytic benchmark is in [bridge_limit.csv](bridge_limit.csv).

**Counterexample to universality for every allowed history.** Choose vectors proportional to $(1,x,x^2,x^3,x^4)$ at increasing distinct x, with the constant-sign pole. Determinants are nonzero by the Vandermonde formula. The two opposite supports for each four-tuple are given by a quartic with those roots. There are five gaps. For one orientation the second and fourth gaps are negative. For $h$ negative bits there are $(h+1){m-2-h\choose 2}$ possible choices by distributing their counts between two negative and three positive gaps. Add the reverse for the opposite orientation. The normalized limiting density is $6p(1-p)$. At 48 the relative error to sine cubed is 39.54%. This example satisfies the same generic rank, maximum count and opposite-pair conditions. It leaves open what dominates under uniform counting over arrangements and uniformly chosen origins.

## The metric changes the answer

Two piecewise-flat metrics share every bit, incidence and tetrahedron count above. Use the closed four-dimensional angle sum $B=\sum A\delta$, with the round reference $B_*=16\pi^2\sqrt{3V/(8\pi^2)}$ at the actual four-volume.

1. Give every four-cube an ordinary orthogonal unit metric. It sews consistently. There are $F_4=2{m\choose4}$ cubes and $F_2=2{m\choose2}[1+(m-3)+{m-3\choose2}]$ squares. To see the second count, project off each pair of free directions. The other directions make a central plane arrangement in three dimensions. Each new plane adds twice the previous number of planes in chambers after the first. Each cube contributes 24 incident right angles. Therefore $V=F_4$, $B=2\pi(F_2-6F_4)=2\pi m(m-1)$ and $B/B_*\to 1/\sqrt2$. Explicit square incidence checks through 16 confirm the identity. At 64 the ratio is 0.7301.
2. Keep the Euclidean metric of the actual generic unit vectors. Each four-volume is a Gram determinant square root. Group all two-faces by their spanning pair. The transverse three-dimensional projection has total vertex deficit $4\pi$, so $B=4\pi\sum_{i<j}\sqrt{1-(u_i\cdot u_j)^2}$. For isotropic directions the support function divided by m converges uniformly to $E|u_1|/2=3/16$. The leading volume is the boundary volume of that limiting ball times $m^4$ by continuity of convex surface area. Also $E\sqrt{1-(u_i\cdot u_j)^2}=9\pi/32$ by integrating the cosine density $3(1-x^2)/4$. These give $B/B_*\to1$. At 64 the eight-sample mean was 1.0346 with SD 0.0118. See [metric.csv](metric.csv).

The first metric assumes identical right angles and unit edge lengths. The second imports relative directions. The same bit profile supports both. A physical choice requires a rule for measuring area, time or transport from the connections. Matching the total curvature in the second construction does not establish that Hamming time is proper time, or that the four-port refinement has equal cell volumes.
