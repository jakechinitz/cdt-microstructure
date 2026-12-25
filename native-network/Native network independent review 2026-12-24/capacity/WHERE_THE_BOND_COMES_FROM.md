# Where does a fresh bond come from?

24 December 2026 · [Deterministic checks](fresh_checks.txt) · [Python](fresh_source.py) · [Earlier four-bond test](IS_ONE_EVENT_FOUR_BONDS.md) · [Full paper](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex)

**A fresh bond may arrive already entangled.** If the renewal operations act on the endpoints separately, some shared quantum resource must already reach them. An interaction across the bond can instead prepare it during renewal. The paper fixes the required state and which correlations must survive. Its ontology leaves the timing of that interaction open.

The distinction matters for counting events. An earlier preparation could itself be a physical event in the substrate. Counting just the installations requires a reason to exclude preparatory interactions from the clock.

## 1. What the ontology buys

The opening commitments (full source lines 118–146), §§3.1–3.3 and 22 give one capacity substrate, finite local capacity, a relational geometry and a history interpretation of quantum mechanics. An input capable of affecting the next gate already has a causal relation to it. Assigning it an independent position in the spatial web requires a further identification. No second universe or observer needs to supply it.

H.8 (6976–7024) explicitly permits a prepared input in the one-layer construction. P.8 (18659–67) requires freshness with respect to the old present. On a fixed graph one sufficient initial condition is
$$
\rho_{RA}\otimes|\Psi_{\Gamma,*}\rangle\langle\Psi_{\Gamma,*}|_{FP}.
$$
Here $R$ includes any reference entangled with the old active system $A$. The new bank $F$ is purified by $P$. Independence across $RA|FP$ is compatible with entanglement **inside** $F$. Allowing this bank in a dilation does not establish its physical availability at each tick.

Many-Pasts conditions on a record after the dynamics produces it (§22, 2295–2316). Conditioning cannot deliver a physical input to an earlier gate. P.9 (18702–97) requires the old information to remain recoverable. Consuming old records as blank storage would violate that condition. A blank, a known factor and a distinguishable historical alternative play different roles. The minimal-record root does not imply a product state. Even a pure state with no record of any predecessor can have entangled parts.

**Can the next four bonds already be inside the same cell?** Q.11 has $\rho_v=I_{16}/16\otimes\sigma$, with all 105 residual eigenvalues positive. Its local rank is 1680. Keeping $k$ additional independent prepared halves locally alongside that state gives $\rho_v\otimes I_{2^k}/2^k$, of rank $1680\,2^k$. A single extra half needs 3360 dimensions and four need **26,880**. A local isometry cannot compress that support into the original cell. This is a simultaneous storage bound for the specified tensor factors. It excludes hiding the next independent bank in unused local slots. A distributed encoding, an incoming wire, or freeing a slot after moving its content to history changes that premise. On this ontology an incoming wire would be a real causal relation whose capacity needs an account.

## 2. A constraint on the source from the history itself

Q.11 specifies $|\omega\rangle=(|10\rangle+|01\rangle)/\sqrt2$ on each edge. Include **everything** that could keep information about the preparation in two normalized states $h_L,h_R$, including any source, record, clock or purifier. For equal one-copy weights the final pure state takes the form
$$
|\Phi\rangle=\frac{|10\rangle|h_L\rangle+|01\rangle|h_R\rangle}{\sqrt2}.
$$
With $z=\langle h_R|h_L\rangle$, tracing out the other systems gives
$$
\Pr(\omega)=\frac{1+\mathrm{Re}\,z}{2},
\qquad \langle H_e\rangle=1-\mathrm{Re}\,z
$$
in Q.11 bond units. On the one-particle sector $H_e=I-X$. Exact renewal therefore requires $h_L=h_R$ in the chosen phase convention. A perfect record of which end is occupied gives target probability $1/2$ and energy 1. Both one-site marginals still look correct.

**The old cell can be fully recorded. The new bond's two occupations must remain indistinguishable to everything else.** A timestamp or preparation flag common to both is allowed. An unused which-end record still spoils the bond. This is an application of the paper's interference rule to Q.11. Many-Pasts supplies the reading of the record. The numerical restriction follows from the pure target state.

There is also a restriction on the seven-label picture. A preparation that writes sharp local data into history has to pass this overlap test in the encoded basis. One cannot assume every choice of recorded basis leaves the pure bond intact.

## 3. Two physically different placements of the same operation

Take a product reference $|s\rangle=|10\rangle$. Choose an illustrative number-conserving gate $U$ with
$$
U|10\rangle=|\omega\rangle,\qquad
U|01\rangle=(-|10\rangle+|01\rangle)/\sqrt2
$$
and identity on $00,11$. This is an example of a joint interaction. Its timing, the reference orientation, the occupied mode and its energy accounting are inputs. The virtual occupation is part of the Q.11 encoding.

Let $S$ exchange the active register and a second register that becomes history. Use a fixed order for the encoded factors. The following equality holds on every input $|\psi\rangle$, including one entangled with an arbitrary reference.

$$
\begin{aligned}
 (U\otimes I)S(U^\dagger\otimes I)|\psi\rangle|s\rangle
 &=|\omega\rangle\otimes U^\dagger|\psi\rangle\\
 &=(I\otimes U^\dagger)S|\psi\rangle|\omega\rangle .
\end{aligned}
$$

* **Inside the renewal.** Decode the old edge, exchange with a product reference, then dress the new edge. A joint interaction makes the active entanglement.
* **Prepared earlier.** Supply an already entangled pair to the exchange. Each endpoint can install its half locally. The old state is expressed in the same history basis. With graph-dependent operations, keep all controls coherent and bring the old data to the common frame before discarding anything.

This is equality of complete isometries in the specified register convention. Applying $U$ to history recovers the original input exactly. I tested all 16 matrix units, including coherences. The mixed 105-dimensional residual still needs local renewal and a purifier. The two constructions can use the same one. Neither construction proves the required gate duration, throughput or source of unlimited blanks. P.9's finite-band energy example addresses a separate register and leaves the latter problem open.

**What if only separate local gates are allowed?** Start on a product old input, which H.8's universal test permits. Products of local operations and shared classical random choices give a mixture of product outputs. A pure entangled bond cannot result. The missing resource must be an entangled input, an interaction across the cut, or quantum transmission from a common preparation. For pure inputs and local isometries, even the entanglement entropy across the cut is preserved for the complete output. The pure target factors from the rest, so at least one bit per cut bond must be present initially in that case. With joint gates this bound on inputs drops away.

**Why the vacuum Hamiltonian alone fails.** The Q.11 ground projector commutes with $H_e$. Starting in $|10\rangle$, its probability stays $1/2$ for every duration of evolution under $H_e$. A preparation law needs a resource such as a controlled interaction, a suitable initial state or a coupling that exports energy and information. The displayed $U$ is number-conserving and changes the bond energy. It is not generated by free evolution under $H_e$ alone.

## 4. The special case of an already connected vacuum

Set $|\psi\rangle=|\omega\rangle$ in the identity. The output is exactly $|\omega\rangle|s\rangle$. **On this input the active bond survives and the decoded history slot contains a fixed reference.** There is no additional independent choice of left versus right to store. A pure bond already factors from every other system. Its local entropy measures the existing relation. Counting a new classical bit of left/right history at every tick would spoil that relation.

This suggests using Q.11a's graph frame (20066–88) and P.2 (17900–19). Write the known bond pattern as $U_\Gamma|\mathrm{ref}\rangle$. Remove the frame, export old deviations and the residuals, then dress the active output in the retained geometry. In the two-matching check, exporting the raw vacuum gives branch overlap zero. Exporting the decoded reference gives overlap one. Keeping a known pattern on vacuum inputs does not suffice for the full reset of an arbitrary perturbed state. The universal map above still transfers every input distinction. No general cancellation of history storage follows.

For a change of graph there is a genuine additional requirement. The [nested example](../pocket/FROM_FLAT_TO_TWO.md) has the following bond counts and Q.11 entropies in bits at fixed geometry.

| Configuration | Active sites | Across the A/B cut | Across original exterior versus added cells |
|---|---:|---:|---:|
| Flat | 128 | 256 | 0 |
| One pocket | 138 | 276 | 2 |
| Two nested pockets | 148 | 296 | 2 |

Each birth adds twenty bits across the A/B partition. Only two bonds cross the neck in these configurations. The twenty describe a change in correlations across a specified cut. They are neither twenty independent recorded outcomes nor a demand to transmit twenty bits through the neck. A rule must provide the new modes and the entangling interactions or preconnected inputs. The fixed-graph frame identity supplies neither the growth law nor its rate.

## 5. Can random events replace exact ticks?

There is a short obstruction independent of Poisson statistics. Let $N_e$ count renewals of an edge during one specified common interval. Suppose a skipped edge remains untouched and a hit resets it. Feed an old edge state orthogonal to $|\omega\rangle$. An exact reset has zero probability to see the old orthogonal state. The skipped branch contributes $\Pr(N_e=0)$ to that probability for an input-independent classical schedule. Other branches cannot subtract it. Thus exact renewal requires $N_e\ge1$ almost surely. If $\mathbb E N_e=1$, then **$N_e=1$ almost surely**. Coherent alternatives with no event-count record would need a separate amplitude calculation.

For a concrete test, give each site an independent Poisson clock of mean $1/2$ per interval. A firing resets the four incident bonds. Let $q=e^{-1/2}$.

| Quantity in one common interval | Probability |
|---|---:|
| Bond skipped, $q^2$ | 36.79% |
| Bond hit exactly once | 36.79% |
| Bond hit twice or more | 26.42% |
| Center fires at least once, $1-q$ | 39.35% |
| All four bonds hit, $1-q+q(1-q)^4$ | 40.80% |
| Neither center nor any neighbor fires, $q^5$ | 8.21% |

The four hits are correlated through the common center. The 40.80% figure concerns coverage by the end of the interval. If only the center renews its residual, the chance of full coverage including that residual is 39.35%. Two ticks is the mean wait for a host firing in this particular clock.

C.8 (5173–5222) considers a continuum sprinkling and calls the graph a coarse structure. The earlier fixed-bin test and this independent-site model are two specific identifications. Neither excludes a graph constructed from a sprinkling afterwards. An equality of mean densities cannot establish the distribution of longest chains or identify a chain step with an electron update.

## 6. Which results change under that proposal?

H.4 (6629–93) already derives the exact distinction. If each actual redraw has kernel $K_*$ and the number of redraws is independent Poisson with mean $\mu$, then $K_*^n=K_*$ for $n\ge1$, giving
$$
K_{\rm interval}=e^{-\mu}I+(1-e^{-\mu})K_* .
$$
This process is Markov. Successive fixed-interval values retain information. Successive actual redraws can still be independent. The paper's one-tick independence is stronger than the Markov property.

| Test, entropy in nats | Stationary entropy | Conditional entropy | Retained information |
|---|---:|---:|---:|
| Whole 1680-state redraw, mean 1 | 7.41980 | 5.34502 | 2.07478 |
| Whole 1680-state redraw, mean 1/2 | 7.41980 | 3.58764 | 3.83216 |
| Unordered four-letter set, only own host redraws it | 3.54860 | 2.00981 | 1.53879 |
| Same set, even if any of five hosts redraws it | 3.54860 | 3.48082 | 0.06778 |

The first two are whole-cell controls. The last two test the actual residual problem under two choices. The unordered set is a function of the physical cell label and belongs to the Q.11 residual. Its retained information lower-bounds the corresponding complete classical label memory. No measurement of virtual occupations is needed.

* **Electron, H.3–H.6 and H.9.** The full entropy per fixed pass used to motivate the lightest dressing fails under these clocks. The one-time distribution and its determinant can stay the same. One cannot infer a revised electron mass just by inserting a bond skip probability into the seven-channel expression. The physical duration of a charged pass must be specified.
* **One useful control.** Keep the H.6 raw survival factor $1-r$ per actual event with $r=e^{-7g}=2.77557\times10^{-23}$. Averaging the scalar survival over Poisson counts gives $e^{-\mu r}$. Its negative logarithm divided by the deterministic one is $\mu r/[-\ln(1-r)]$. This differs from 1 by about $1.39\times10^{-23}$ at mean one and is about $1/2$ at mean one-half. This is an illustrative average before the marked correction. It assumes which events advance the charge. It does not derive the physical transfer or restore the missing history independence. H.14 explicitly cautions about duration distributions.
* **P.2 and P.8.** Relative entropy can still contract, while immediate erasure and the zero subleading eigenvalue fail. Old differences survive with coefficient $e^{-\mu}$ in the whole-register test. Exact history export remains possible at each actual event.
* **O.7, O.11 and the source dilation (17036–68, 17252–83, 19635–76).** The one-tick premise changes. An identity-free stream convention may still forbid permutation records. Complete rerouting at an actual failure and an unbiased post-refresh energy average need a guaranteed fresh draw there or a separate independence argument.
* **H.14 and Q.11a.** A schedule correlated with a free mark can record its path. Even with path-independent timing, graph-dependent histories require the common-frame check. P.9's storage argument applies to recoverable alternatives actually written.

## Conclusion

My preferred minimal model keeps the known vacuum pattern in the graph frame and treats replacement as a map on arbitrary inputs with recoverable export. For an existing vacuum bond it needs no independently recorded new occupation. For a new bond it must explicitly specify the interaction that creates the relation or where the prepared pair enters. Many-Pasts constrains what can be recorded and leaves both implementations possible.

I would keep the exact reset theorem indexed by **completed local passes** while testing any proposed spacetime clock separately. That would be a different clock interpretation wherever the paper currently asserts a pass per common interval. To reconnect the two, a dynamical model must identify which operations advance the charged transfer, how preparatory interactions enter the causal order, and when every unpinned register has completed a pass. An average event count alone cannot answer those questions.
