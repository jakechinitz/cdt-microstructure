# Does faithful resolution select the formation operator?

24 December 2026 · Independent ten-cell simulation for Jake

**It selects a relative square root under a particular definition of a formation history. It leaves the definition of that history, the coherent lift, the phase and the diagonal energy open.** Use the square root as the reference model for an assembly simulation. It has a useful independence property. The calculation does not establish that a ten-cell seed has to form, that a pulse stops when it closes, or that the universe expands.

[Explore the six runs](resolution_view.html) · [Test plan](resolution_plan.md) · [Numerical results](resolution_sim_results.txt) · [Exact local check and independence tests](resolution_checks_results.txt)

## The scope of the argument in the paper

Source locations in the full paper, Entropic Scalar EFT.tex, as read on 24 December.

* H.4, lines 6630–6639 and 6686–6693, and H.8, lines 6916–6949, define faithful resolution as maximizing the entropy of records with fixed data. For unrestricted sequences with prescribed one-time marginals, the product law uniquely saturates the entropy bound. The paper explicitly separates the marginal and the approach to replacement from that argument.
* H.8, line 7027, obtains the positive square-root projector by detailed-balance symmetrization in probability space. H.9, lines 7033–7043, identifies a separate geometric factor in the selected vertex. The argument for the dressing record does not set a geometry Hamiltonian.
* G.1, lines 6331–6350, requires unresolved class operators to be combined coherently. There is no classical distribution assigned to unresolved microscopic orderings. P.8–9 concerns what remains recoverable after a completed event.
* B.4.3, H.9a and Q.11a supply the port restrictions, gluing data and a way of lifting a specified geometric evolution to coherent capacity registers. Q.11a, lines 20026–20113, distinguishes normalized count shifts from independent flips and uses a separately specified action for amplitudes. Neither procedure fixes which free units are eligible to meet.

A partial matching $S$ persists in the next matching $T=S+e$. Independent draws of consecutive matchings would generally delete existing bonds. The independence proof of H.4 cannot be carried over unchanged. The actual support constraint matters.

## 1. The conditional derivation

Take exactly $M=20$ bonds in a finished seed and suppose each intermediate subset of a legal completion is an allowed internal state. Use five capacity inputs on each side, four distinguishable ports and the single embedded seed geometry of the previous fixed-size study. No partner or turn is chosen in advance. For now regard distinct labelled completions as equally weighted. More generally specify a positive terminal weight $w(F)$ for each admitted complete matching and put
$$
d(S)=\sum_{F\supseteq S} w(F),\qquad D=d(\emptyset).
$$

**If the records are final matching and ordered additions**, and each legal order of a fixed final matching has the same reference weight, the maximum of $H(F,\mathrm{order})$ at a fixed terminal marginal is $H(F)+\log(M!)$. Strict entropy concavity gives the unique conditional uniform permutation of its bonds. For uniform terminal weights the same distribution follows from maximizing entropy on the whole finite list. This choice is made over labelled alternatives with their stated measure. A quotient with a different physical measure can change it.

For a particular ordered prefix $S$ with $k$ bonds there are $(M-k)!\,d(S)$ weighted continuations. The next addition and the backward deletion kernels are
$$
P_+(T|S)=\frac{d(T)}{(M-k)d(S)},\qquad
P_-(S|T)=\frac1{k+1}.
$$
Every legal terminal set contributes to $M-k$ children. Thus $\sum_{T\succ S}d(T)=(M-k)d(S)$. The level marginal is $\mu_k(S)=d(S)/(D\binom{M}{k})$. The two kernels have the same joint flow $\mu_k(S)P_+(T|S)=\mu_{k+1}(T)P_-(S|T)$.

This calculation needs no physical message from the future. It conditions on which final geometries the chosen model admits. It assumes access to that information, potentially nonlocal. With no observed order the kernels can still be used as a positive reference construction. G.1 does not make all those orders decoherent physical histories. Identifying redundant orderings first removes the uniform-order inference unless a separate reveal rule is supplied.

**There are two different square roots.** The positive symmetrized transfer between the two levels is fixed by those kernels:
$$
B_{TS}=\sqrt{P_+(T|S)P_-(S|T)}
=\frac{\sqrt{d(T)/d(S)}}{\sqrt{(M-k)(k+1)}} .
$$
Equivalently, assume relative short-time probabilities for an addition are to follow $P_+$ for a prepared basis input. Since the leading transition probability is $|H_{TS}|^2\,dt^2$, this determines relative magnitudes in one row. The expression used in the earlier model,
$$
H_{TS}=g\sqrt{d(T)/d(S)},
$$
also sets the row's total squared addition strength to $g^2(M-k)$ and chooses aligned phases. A normalized positive stochastic column alone is not a unitary gate. Two different two-bond parents have a common three-bond child. Their positive square-root probability columns have inner product 0.0010700 in the example below. A Hermitian generator with its reverse, followed by exponentiation, avoids that defect.

### A reason to select the per-bond scale

Assume disjoint, noninteracting input domains really factorize, with product terminal weights, a common clock, and transition entries unchanged by any independent spectator. Suppose we apply the same relative addition rule across the union, with a possibly unknown prefactor $b(S)$ multiplying $\sqrt{d(T)/d(S)}$ for every choice from $S$. In a product of two domains the spectator's factor cancels in the ratio. An addition in A requires $b(S_A,S_B)=b(S_A)$, and one in B requires $b(S_A,S_B)=b(S_B)$. Pairing any two nonterminal inputs makes this a universal $g$ on the compatible family. This proves the per-bond normalization given these extra premises. It does not fix its value in time units.

With real positive weights the two orders of adding compatible bonds have the identical product $g^2\sqrt{d(U)/d(S)}$. If all these elementary squares are the same physical histories in both orders, equality of complex products also makes monotone path phases removable by changing the phase of the configuration vectors. This uses the fact that any two orderings of one terminal set are related by adjacent interchanges. It does not fix phases of distinct physical processes, a reflection at the fully open branch, or the energy on each configuration. A diagonal energy per bond respects exactly the same spectator condition.

An equivalent useful construction explicitly assumes an equal independent clock for each of the $M$ final bond positions. Pick a position uniformly, delete a present link or reveal an absent one under the conditional law. Then
$$
P(S,T)=d(T)/(M d(S)),\qquad P(T,S)=1/M,\qquad
\pi(S)=d(S)/(2^M D).
$$
Detailed-balance symmetrization gives exactly the earlier hopping matrix divided by $Mg$. The clock assumption supplies what the entropy identity alone lacks.

## 2. What fails if the histories themselves are reversible walks?

Give the model the same support of partial configurations, the same stationary mass $\pi$, and one addition **or** deletion per update. Maximize the path entropy rate, without prescribing the up/down split at each state. This is a different constrained problem. Even restricting to reversible kernels, the previous walk does not maximize entropy.

**Exact counterexample on the actual seed.** In the supplied frame let $S$ contain the first bond 0–5. Use the compatible next bonds 0–6 and 1–9, giving two intermediate states $T_1,T_2$ and their common successor $U$. The port maps are entries 0, 1 and 5 in resolution_seed.py. The counts are

| State | $d$ |
|---|---:|
| $S$ | 247,669,456,896 |
| $T_1$ | 5,159,780,352 |
| $T_2$ | 4,192,321,536 |
| $U$ | 89,579,520 |

The monotone next-link probabilities are $1/912$ and $13/14592$. Their ratio is $16/13$. The product probabilities for the two orders of reaching $U$ agree exactly.

Remove the common scale $1/(M2^M D)$ from the reversible stationary flows. On $S T_1,S T_2,T_1 U,T_2 U$ they are $(a,b,c,c)$, with $a=d(T_1)$, $b=d(T_2)$ and $c=d(U)$. Make the same change in both directions of each edge, replacing the four values by $(a-\epsilon,b+\epsilon,c+\epsilon,c-\epsilon)$. All row sums and all marginals stay fixed. For sufficiently small positive $\epsilon$ every originally allowed probability stays positive. The derivative of the entropy rate in these rescaled units at zero is $2\log_2(a/b)=2\log_2(16/13)>0$. Averaging the perturbation over relabelings preserves feasibility and, by concavity, the improvement. This refutes an unconditional maximum-entropy claim.

If instead one fixes the up probability $(M-k)/M$ and the down probability $k/M$ at every state of level $k$, the proposed flow does maximize the entropy rate. Between successive levels the flow into each child is then fixed. Splitting it equally over its $k+1$ parents saturates the reverse conditional entropy bound and satisfies every required outgoing total. Equivalently the proposed flows are constant on the incoming edges of each child, so entropy concavity gives the unique optimum. This identifies a precise extra constraint.

**Full finite computation.** I solved the less constrained problem too. The optimal stationary joint flow on labelled adjacent states has form $F_{ij}=x_i x_j$ by entropy maximization with fixed row and column sums and symmetric support. Reversibility follows by symmetry and uniqueness. I solved the equivalent invariant equations by positive diagonal scaling. Entropy rates are 4.969213 bits per step for the square-root walk and 5.154823 for the unrestricted reversible optimum. The maximum relative stationary-mass residual was below $10^{-13}$. Symmetrizing the latter and taking its off-diagonals as a Hamiltonian is a comparison convention, not a separate prediction of H.8.

Adding a freely toggling independent bit gives a sharp test. With the same per-coordinate time scaling, the unrestricted entropy solution changes the bit's strength from $0.13069g$ at the empty seed to $1.00034g$ at the full seed. It even differs between the two shapes at depth two. The seed's own matrix elements also change. In the square-root model the new bit always has strength $g$ and every pre-existing transition is unchanged. The difference challenges the unrestricted walk **if** the chosen domains should evolve independently in a common time. A global single-update scheduler need not have that property.

## 3. Running a small simulation now

The Hamiltonian acts on the admitted partial webs, with one basis state per matching and the coherent common-frame lift assumed. The solver keeps the full relabeling-invariant sector reached from the empty input under the tested invariant dynamics. It does not assume that only one wavefunction per bond count matters.

* There are $D=14,860,167,413,760$ labelled complete templates and $2^{20}=1,048,576$ masks on one template. A mask specifies the subset currently occupied.
* Canonicalize under the simultaneous five-colour relabelings and exchange of the two orientations. This gives 5,158 template mask orbits. Separate components of a partial web can be reframed independently subject to a common parity and side convention. Merging equivalent masks leaves **4,756 classes and 42,514 adjacent class pairs**.
* If a class accounts for $u_i$ masks and has $d_i$ completions, its labelled size is $D u_i/d_i$. I checked these counts against a separate stabilizer calculation for every class, and checked direct child counts for 54 representatives. In total the classes represent 8,137,218,772,716,953,521 partial labelled configurations, counted as distinct subsets, not ordered paths.
* For $a$ forward and $b$ reverse neighbours between two classes, the normalized class entry for the reference operator is $g\sqrt{ab\,d_j/d_i}$. Reversibility is checked by integer incidence counting. The maximum norm and backward-evolution errors in the six runs were below $3\times10^{-14}$.
* The starting state is empty. The observation is weight on the complete seed after a coherent pulse. There is no measurement after each bond. No Planck-time conversion, matter, independent growth reservoir, geometry constraint projection or dynamical 4D interpolating geometry is included.

The reference pulse is fixed at $gt=\pi/2$. The sampled peak is over 161 readings from $0$ to $\pi$. Parameters in the energy controls are in units of $g$. These are sensitivity tests, not inferred constants.

| Model | Complete at reference pulse | Highest sampled complete weight |
|---|---:|---:|
| Positive square root, equal scale per remaining bond | 100% | 100% |
| Same relative additions, constant total outgoing squared strength | 0.00126% | 34.66% |
| Reversible entropy optimum lifted as above | 1.60% | 2.12% |
| Square root, energy 0.5 per occupied bond | 28.39% | 29.71% |
| Square root, energy 0.5 per incomplete cell | 78.90% | 78.90% |
| Square root, energy 1 per incomplete cell | 39.85% | 41.06% |

The reference reproduces $\sin^{40}(gt)$ exactly up to numerical error. This is a consequence of the assumed support and generator. It is not an independently predicted creation probability. An energy $\delta$ per bond keeps all relative branching ratios and spectator independence. It gives
$$
P_{\rm full}(t)=\left[\frac{g^2}{g^2+(\delta/2)^2}
\sin^2\!\left(t\sqrt{g^2+(\delta/2)^2}\right)\right]^{20}.
$$
Even changing the duration cannot restore perfect closure for nonzero detuning in this model. The incomplete-cell penalty also excites directions that the previous 21-level calculation omitted. At unit cost, up to 41.35% of the weight leaves that subspace on the sampled grid. This is still weight inside the full allowed state space.

## 4. A practical stopping point

Use the square-root operator as a **conditional reference for formation inside a specified boundary**. The terminal weights, independent clocks for disjoint factors, absence of intermediate order records, aligned phases and energy of partial states are explicit simulation choices. These tests support starting controlled small simulations without waiting for another uniqueness proof. They do not support a large prediction of spontaneous expansion. A model that permits only terminal ten-cell seeds has already selected the size and geometry of a successful outcome.

The next discriminating calculation is to give the same initial boundary at least two genuinely different allowed final geometries, including the option to leave it unchanged. Fix their measure, the treatment of intermediate energy, and the operation that ends the pulse before comparing outcomes. Compare a measured prediction such as persistence of the original geometry under repeated updates. The square-root lift by itself neither gives the joining-to-swap ratio across different size sectors nor selects the phase needed for a clean partner exchange.

## Reproduce

Open **resolution_view.html** directly for the offline chart. The data and code are local. In the extracted folder, Python with NumPy and SciPy is required to rerun.

~~~text
python -B resolution_graph.py
python -B resolution_checks.py
python -B resolution_sim.py --output comparison.csv
~~~

The first command verifies the bundled graph or constructs it if absent. The second checks the exact counterexample, independent spectator and class counts. The third runs the six unitary calculations and writes a fresh CSV with the chosen name. Do not use Python's optimization flag, since assertions verify the results. The viewer generator uses the reference CSV and writes only if the viewer is absent. The included seed table removes any dependency on the private saved runs.

[Graph construction](resolution_graph.py) · [Seed table and counting](resolution_seed.py) · [Checks](resolution_checks.py) · [Simulator](resolution_sim.py) · [Time series](resolution_traces.csv) · [Chart generator](resolution_view.py)
