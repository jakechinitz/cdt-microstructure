# Mathematical and numerical checks

## The open cut

In the single-family sheet, mark the new event splitting the original family-0 arrow rooted at (0,x) by x ∈ ℕ³. There is a lateral arrow to x+e_j whenever that event has been added. Otherwise that output is a live boundary channel. In the stacked version use (r,x) ∈ ℕ⁴, where r starts at zero and counts further splits. The vertical arrow at the top of a column replaces the original one and is subtracted in the excess count. Missing inputs at coordinate zero are allowed as in a birth patch. Every new event has at most four inputs and four outputs. This is an open, marked channel graph, with a background providing the original arrows.

States S are finite downward-closed sets. The empty set has one possible seed. Insert x only when every x−e_i with x_i>0 is already present. Remove only maximal elements. Each flip is its own inverse on its support. Confluent paths have one common state, with no extra order register. In particular the site at (1,1,0) needs both side events. The rule keeps the two-side intermediate step. A stack is a repeated split of the vertical line, not a set of independently oriented new families with general crossings.

For each lateral i, every occupied line parallel to i has a unique last outgoing arrow. Thus B_i(S) is the size of S restricted to x_i=0. B is the sum over the three lateral coordinates. Adding x increases B by the number of its zero lateral coordinates. A step through an interior event still advances the history while leaving B fixed.

## The bound is independent of the action

For any diagonal observable f and a normalized pure state, pair each edge with its reverse in i⟨[H,f]⟩. From 2|ψ_S ψ_T| ≤ |ψ_S|²+|ψ_T|²,

    |d⟨f⟩/dτ| ≤ g ⟨ Σ_(T adjacent to S) |f(T)−f(S)| ⟩.

This holds for any real diagonal and even phases on the hops of modulus at most g, assuming one matrix element per edge with that bound. It holds for mixtures by linearity and at finite cutoffs because cutting edges only decreases the right side.

For one layer the section x_i=0 is an ordinary 2D partition with size B_i. With m distinct positive row lengths it has m removable corners and m+1 addable ones. B_i ≥ m(m+1)/2. A full-state move changing B_i must be among these corners. Some of the removals can be blocked by the rest of the sheet. Summing over i counts precisely the absolute changes in B with multiplicity. With y=⟨B⟩, Cauchy–Schwarz and concavity give

    |y'| ≤ g (3 + 2√(6y)).
    √(1+y(τ)) ≤ √(1+y(0)) + g(3+2√6) |τ|/2.

The finite trajectory is not required to saturate the bound. The count n of events itself has at most cubic growth by the more general argument below.

For stacked layers each section is instead a 3D ideal. In any q-dimensional ideal of size s, the union of possible addable and removable corners has order at most (1+s)^((q−1)/q). To see this, put L=ceil((s+1)^(1/q)). Among corners with every coordinate below L, there is at most one addable and one removable per line parallel to a chosen axis, so at most 2L^(q−1). Each remaining corner has some coordinate at least L. Assign it to one such direction. The L occupied points immediately behind each assigned corner, including the corner itself for removals, give disjoint segments for different lines of that direction and the same type. There are at most 2q s/L remaining corners. Apply this bound with q=3 to the three stacked sections and use concavity. This gives |y'| ≤ constant × (1+y)^(2/3) and hence y=O((1+|τ|)³). Using q=3 or 4 on all events bounds mean n by powers 3 or 4.

A phase twist exp(ip B) has quadratic energy response bounded in absolute value by (g/2)⟨Σ_T (ΔB)²⟩ for the coefficient of p². Since |ΔB|≤3, the same sublinear bound applies up to a factor 3/2. In a local one-coordinate description a term proportional to B times squared momentum is needed for a velocity-squared term divided by B. That scaling is absent for this instantaneous response. This is not a theorem about all possible coarse-grained physical volumes or clocks. The [single-layer response data](data/response3.csv) summarize the row sums directly. Unweighted state averages at a fixed B there are descriptive only.

## How much depends on the predecessor rule?

There is a weaker obstruction even without requiring all predecessors. Suppose there is one seed, at most one event per address, a degree-bounded polynomial-growth address space and one bounded local flip per address. Assume every insertion away from the seed requires some occupied neighbour. For a>0 let F=1+Σ_(x occupied) exp(a distance(x,seed)). The same edge estimate gives |⟨F⟩'| ≤ g(2+D exp(a))⟨F⟩ for neighbour bound D. The mean population outside radius R is at most exp(−aR)⟨F⟩. Choosing R proportional to |τ| with slope greater than g(2+D exp(a))/a makes that tail decay exponentially. The inside contains at most polynomially many distinct addresses. Consequently the total population, and any bounded number of channels per occupied site, is polynomially bounded. This argument needs finite initial exponential moment, a common distance with bounded-range moves, and a bounded total amplitude per site. It need not hold for independent bulk nucleation, dynamically created identities with no such embedding, or an unbounded multiplicity of coherent routes per flip.

## Cost and volume checks

The four calibration pairs of old masks were (1,0), (3,1), (15,7) and (255,127). Each pair differs by one event. Subtract the cost and the vector of excess spatial volumes at half-integer tick cuts. Translate the vector by the difference in event times. The calibration and checks use the same original mirror-end metric, tie rule, longest-path clock and projection convention. In [validate.py](validate.py) the comparisons use newly constructed Delaunay fillings, interior triangles, and simplex coarea volumes. The comparison is between the additive prediction and the original geometric algorithm, with common metric assumptions. The tests are on finite completions with both ends. The inferred C is provisional for an ongoing layer. There is no direct metric check of every large state.

For a cone filled through rank m, there are binomial(m+2,2) events at its last rank and B=3 binomial(m+2,2). At rank r≥1, the count with j positive coordinates is binomial(3,j) binomial(r−1,j−1). Only j=3 has a quadratic leading count. The sum of its sampled response across the translated half-ticks is 0.750000 to numerical precision. At a late cut only a bounded number of ranks overlap that response under this extension. Their total leading contribution is 0.75 m²/2, giving volume divided by B tending to 1/4. The cone estimates use the continuing future, including the few later ranks whose interpolation overlaps the chosen slice. They are an extrapolation, not a billion-simplex simulation.

## Dynamics and independent branches

The sparse matrices contain all distinct pasts to the stated event cutoff. Each addition edge is stored once, then symmetrized. I used the Lanczos projection of the basis state at the empty past and exponentiated the resulting tridiagonal matrix. Changing 90 vectors to 108 shifted all reported trajectory entries by less than 1.3 × 10⁻¹³. Maximum sampled norm-squared error was below 3 × 10⁻¹⁵ in those comparisons. Neither measures event-cutoff error. The 2D Young-lattice control at zero cost follows ⟨n⟩=τ² to 1.7 × 10⁻¹⁰ over τ≤3. There the difference in numbers of addable and removable corners is one, and distinct flip orders cancel in the raising and lowering commutator.

The nonmerging control has states consisting of an empty tip or an occupied root and three independent ordered subtrees. For n events it has 1+2n possible future tips. Use a basis phase depending on n to turn each zero-cost hop into a real rotation. One split step rotates the root against its occupied state with empty children, then evolves each child conditional on the root being present. This order permits several generations in one numerical step. The rates are discretization dependent. The control is run with decreasing step and no upper population cutoff.

[branches.py](branches.py) computes overlaps between different evolution times. If a_j is the empty amplitude, the full overlap is a_|j−k|. The contribution with the root present is that overlap less a_j a_k. A new root component is injected with coefficient d_j = sin(dt) a_j + (cos(dt)−1) p_j, where p_j is the occupied root amplitude with empty children. The occupied state after j steps is the sum of d_(j−r) times the tensor cube of the r-step child state for 1≤r≤j. Expanding the first and second moments of one plus the sum of child counts gives the triangular equations in the script. A three-generation binary test matches explicit basis rotations. An independent finite-depth iteration at depth 100 matches the triangular calculation for short ternary tests. The short-step checks include a Gram-matrix identity. The large late populations represent means from recursion, not individually reconstructed webs.
