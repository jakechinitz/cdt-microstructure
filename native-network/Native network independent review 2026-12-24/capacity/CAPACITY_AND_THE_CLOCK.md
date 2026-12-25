# Does capacity have to exist before its first connection?

Independent research note for Jake · 24 December 2026 · [Checks](results.txt) · [Earlier spatial analysis](../pocket/FROM_FLAT_TO_TWO.md)

**The commitments require room for new distinctions. They do not require a pre-existing population of disconnected cells.** A cell with no ports, no recorded past and no possible interaction has no operational identity in this ontology. A register available to a future gate already has a relation to that gate, even if it has no spatial address. Calling that register a tetrahedral cell before its first four connections would add a physical claim.

There is a separate problem in the gravity calibration. The shared-label ensemble and the coherent bond vacuum have different joint states. They cannot both describe the same exact local readings of a seven-valued face label. I can implement the coherent vacuum with the proposed half-event count. The implementation needs a physical rule about which operations constitute one event. The vacuum and the record probabilities alone do not supply that rule.

## 1. What Many-Pasts can establish

The [full paper](../../../01%20Current%20Papers/Full/Entropic%20Scalar%20EFT.tex) distinguishes the spatial relations of §4.1, the record order of G and P.4, and the input and output roles in H.8 and P.8–9. An event can have a causal predecessor without a new cell having occupied a place in the preceding slice. The minimal-record root says how little distinguishable history is present. It gives no dimension for unused input factors.

There are three different senses of capacity.

* **Available states.** A Hilbert space specifies alternatives the law allows. Its dimension does not count objects currently present.
* **Active spatial capacity.** A present cell in this model has four relational ports and a finite local state. A new cell gains spatial identity through its incidences.
* **Recoverable records.** The old replaceable state leaves the active sector and remains recoverable in the total state. P.9 makes this output inaccessible to the completed forward local action. Reading it as a stock of fresh inputs would change the theory.

Consider one allowed transition. Let $d$ be the dimension of the old replaceable input code. Let the fresh output have nonzero eigenpairs $(p_r,|r\rangle)$ and rank $R$. Suppress retained matter and geometric variables. A concrete isometry is
$$
W|a\rangle=\sum_{r=1}^R\sqrt{p_r}\,|r\rangle_{\rm active}
                   |a\rangle_{\rm old}|r\rangle_{\rm partner}.
$$
It preserves every inner product, exports the old state even when entangled with a reference, and prepares the new state. The partner purifies the new density matrix. It need not be a readable classical event label.

**A lower bound.** Feed half of a maximally entangled state of rank $d$ into an exact replacement. The reference and the new active state have product rank $dR$. A pure dilation must have at least that much complementary dimension. The displayed construction attains the bound. This is a one-step dimension statement. Multiplying it blindly over time would count some intermediate factors twice. P.9 separately requires a product of dimensions for independently recoverable alternatives. See [Watrous, chapters 1–2](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf) for the underlying purification and channel identities.

**What a record cannot settle.** For any finite sequence, one can let each isometry introduce its output wires at the event. One can also embed it in a larger space with initialized unused factors. On the allowed inputs define $U(|a\rangle|0\rangle)=W|a\rangle$, with padding as needed. The columns are orthonormal, so complete them to a unitary. Use the same coherent controls and the same identification of final observables in both implementations. Every branch inner product, and hence every record probability and conditional probability, agrees. [origin.py](origin.py) checks this even with a coherent choice of activation and an entangled reference.

This equivalence holds when unused factors have no additional observable consequences. A reservoir with stress, occupied modes, finite depletion, a location or an independent interaction could be tested. An unlimited pre-existing supply and a law for unlimited growth are both extra assumptions. The finite equivalence proves no such unlimited supply.

A useful constraint on a proposal that the past itself pays for growth is elementary. If $h$ orthogonal old records must remain recoverable and a new register can take $q$ independent distinguishable values for each, the output needs at least $hq$ mutually distinguishable states. Merely relabeling the old $h$ alternatives cannot do it. A new fixed state can be encoded isometrically in a larger space without adding any independent input information. That operation presupposes the larger output space. It does not explain why that space is allowed. Conditioning on a realized present changes probabilities, without furnishing the extra factor.

**My interpretation.** I would start with an event that produces a new set of active relations and its complementary record, with no assigned spatial identity for the fresh input. This removes a gratuitous picture of invisible cells waiting somewhere. It leaves a precise missing law for which outgoing factors an event admits, their state, and their coupling to the clock. The augmented continuity equation in §24.7 concerns maintenance throughput in a specified completion, with history an outflow. It supplies no general source term for new sites. Empty-space renewal also needs fresh resources even if space never expands.

## 2. The shared-label question

The fifth commitment and Q.2 select a seven-dimensional transmitted multiplet from two spin-$3/2$ inputs. This is a **joint** face space. A sharp seven-valued quantity readable separately and identically at both endpoints is a stronger property. J.2 explicitly uses a common classical face variable in the hosted runs. H.8's independence is temporal. Q.11 makes the following particular spatial choice on a fixed graph:
$$
\rho_{\Gamma,*}=|\Omega_\Gamma\rangle\langle\Omega_\Gamma|
 \otimes\bigotimes_{v=1}^N\sigma_v,\qquad
\sigma=\bigoplus_{s}\frac{P_s}{3}I_3.
$$
The virtual port modes are entangled across each bond. The residual registers, including the unordered sets $s$ of four letters, are independent. Every local marginal is $I_{16}/16\otimes\sigma$. Thus the statement that entire neighboring cells are independent would be too strong.

### Four separate tests

**1. Can the unordered sets be routed at all?** For each central set and four independent neighboring sets, intersect each neighbor with the central set. Seek four distinct representatives, one for each port. [shared.py](shared.py) sums all intersection patterns with their multiplicities and the paper's Gibbs weights. A direct assignment search and the subset-union condition agree for every pattern.

| Test | Failure probability |
|---|---:|
| Uniform unordered sets | $237362/1500625=15.8175\%$ |
| Q.11 unordered sets at the given $\eta_*$ | **15.8749%** |
| Each A cell first draws an independent full routing, then one B cell must accept all four incoming letters | **65.0291%** |

The last line is a more restrictive experiment. The A sublattice alone has a product marginal in Q.11. A reversal of the letter signs on B leaves these star probabilities unchanged by symmetry. A star test is only necessary for a global assignment. To avoid multiplying dependent probabilities, choose A centers at even triples in a periodic box of even side $L$. Those stars are disjoint. The probability that all sets can be matched anywhere on the whole graph is at most $(1-0.15874905)^{(L/2)^3}$, about $1.57\times10^{-5}$ at $L=8$. This concerns a proposed simultaneous classical reading, not the existence of the quantum vacuum.

**2. Does the proposed shared storage even fit?** There are $2N$ faces. Even allowing arbitrary seven-letter strings with collisions and all $N$ orientation bits gives a space of dimension at most
$$
7^{2N}2^N=98^N.
$$
With injectivity on A alone this falls to $840^{N/2}2^N$. The Q.11 joint state has rank $105^N$ because the bond product is pure and each residual has full rank 105. Since $98<105$, the shared strings and orientations alone cannot encode the specified state losslessly. This is a support comparison, independent of the choice of a local measurement basis. It does not bound a whole event that carries more than the string.

| Quantity | Bits per cell |
|---|---:|
| Half a 1680-state owner register | 5.3571 |
| Including the other orientation bits too | 5.8571 |
| Loose shared-face space including orientations | 6.6147 |
| Q.11 residual von Neumann entropy | 6.7045 |
| Q.11 log of residual rank | 6.7142 |
| Unrestricted one-cell log dimension | 10.7142 |

Rank is the exact support requirement. Entropy describes a state. Neither quantity by itself is the number of clock events, a thermodynamic price or the sum of independently readable classical records.

**3. Can the local readouts actually agree?** In the stated Q.11 vacuum with one shared bond and four distinct neighbors, all resources for two separate endpoint measurements except the common binary bond reduce to independent local states. For outcome $m$ at one end, the other end sees a qubit state $\tau_m$ before its local readout. With local ancillas absorbed into the effects $E_m$, the local marginal $p_m$ gives $\operatorname{Tr}E_m=2p_m$. Hence
$$
P(\text{agreement})=\sum_m p_m\operatorname{Tr}(\tau_m E_m)
 \le 2\sum_m p_m^2=0.2858324.
$$
Here $p_m=\frac14\sum_{s\ni m}P_s$. The test excludes extra communication, shared side information and postselection. It gives an upper bound for the two independently performed local readouts, distinct from a search for some routing after seeing the sets.

**4. Could correlating only the residual factors rescue exact matching?** Even if their joint state is arbitrary, there is a further obstruction under the same pure virtual bond product, the same local marginals and the Q.11 encoding within each set. This argument assumes ordinary local projective readouts of the original routed letters in that factorization. The other three half-bonds are maximally mixed spectators at either endpoint when the other cells are traced out. For a fixed set $s$ and one letter in it, the port projector has rank $2\cdot3!=12$ on 48 dimensions. Tracing the three spectators against $I_8/8$ gives an effect $F_m$ on the shared mode and local three-dimensional residual within $s$. It obeys
$$
0\le F_m\le I_6,\qquad \operatorname{Tr}F_m=12/8=3/2,\qquad
\operatorname{Tr}F_m^2\le1+(1/2)^2=5/4.
$$
The last bound follows by filling the eigenvalues up to one. On the two ends use $2F_m\otimes G_m\le F_m^2\otimes I+I\otimes G_m^2$, obtained by squaring their difference on distinct factors. Summing over letters with the unchanged local $I_6/6$ in each set bounds agreement by $4(5/4)/6=5/6$. This bound allows correlations between the residuals. It has a different scope from the 15.8749% star result. A joint face measurement, different encoding or changed bond state would need a new test.

**What can coexist.** On a four-regular bipartite graph, color the edges by four perfect matchings. Draw one common $s$ with probability $P_s$, assign its letters to colors by a uniform permutation, and supply fair orientations. Every cell has the right diagonal marginal and every shared letter agrees. This highly correlated example proves that shared labels and the one-cell numbers can coexist. It does not give Q.11's pure bond product with its independent residuals, or the hosted Gibbs law. Reproducing the local entropy is insufficient to establish the angular trace.

## 3. A coherent renewal with half as many groups as cells

The Q.11 vacuum **does** factor into one independent pure preparation per bond and one residual preparation per cell. An event counted by the clock may involve several such factors. I constructed two partitions of those same factors. These implement the vacuum part of $W_*$ in Q.9 for a fixed graph. Neither derives the physical causal gluing tensor $\mathcal G_v$.

**Four bonds per group.** For each A vertex take its four complete bonds. Use a perfect matching to assign it its own residual and its matched B residual. The groups share no mode or residual, although several groups touch the same B cell. Each group acts on $4^4\,105^2=1680^2$ dimensions. Its fresh vacuum has rank $105^2$, and a purification can be prepared with that many partner states. The event would have to be a composite operation with these resources. A single 1680-state mark cannot carry the whole output by itself.

If each event must take all four bonds incident on its center and each bond is renewed once, write $x_v=1$ for a center. Then $x_u+x_v=1$ on every edge. The connected bipartite graph has only the two choices of owner class, both of size $N/2$. This is an exact counting theorem under the whole-bond-star premise. The matching of residuals is a schedule choice. If the schedule is observable, it needs a physical selection or averaging rule.

**Two bonds per group.** Decompose the edges into four matchings. Assign two colors to their A endpoints and the other two to B. At every vertex group its two assigned complete bonds with its own residual. There are $N$ such groups, each acting on $4^2\,105=1680$ dimensions. Both halves of each bond remain together. This rival grouping changes the interpretation of a clock event if a complete four-bond gate is stipulated.

To see existence of the matchings, $k$ vertices of A send $4k$ edges into neighbors that can take at most four apiece. This gives the matching condition. Remove a matching and repeat at each lower degree. [renew.py](renew.py) constructs them by augmenting paths.

For either partition, export the complete old input in a common order and prepare the tensor product of the new bond vectors and purified residuals. With fixed fermionic ordering and consistent permutation signs the resulting maps agree after wire identification. The old input can be entangled. Their equality follows from partitioning the identical factors exactly once, with no independent endpoint resets. A small tensor check gave a discrepancy below $6\times10^{-16}$. A swap of two old live cells alone fails the full replacement test, in agreement with the [earlier pair-event audit](../../Forward%20tests%202026-11-09/m4_coincidence/pair_event_check/FINDINGS_2026-11-10.txt).

| Graph | Four-bond groups | Two-bond groups |
|---|---:|---:|
| Flat | 64 | 128 |
| One pocket | 69 | 138 |
| Two pockets, all 276 second locations | 74 | 148 |

These are algebraic partitions. They require joint control of disjoint virtual factors even at a shared physical cell. Gate depth, preparation cost, locality in the actual primitive gate set, and correspondence to causal events remain open. A schedule attached separately to each geometry could also write a graph address. Q.11a requires control of the common frame. No new tagged measurement is assumed.

**A discriminating calculation.** Count pairs among the six unordered incident bond pairs at a cell whose two renewals actually share a primitive event. Over the graph the four-bond scheme gives $3N$ such pairs out of $6N$, and the two-bond scheme gives $N$ out of $6N$. The proportions are $1/2$ and $1/6$. They differ only if common event membership is physical. A mere regrouping of commuting gates changes no observable. One could test that distinction by deriving joint renewal times from the microscopic vertex with separate bond counting variables. A shared event produces a simultaneous contribution to a pair's short-time coincidence probability at first order in the interval. Independent regular clocks give a second-order contribution. The prescription must specify whether a timestamp survives or influences any retained observable. Adding an address to the frozen record by hand would change the model.

## 4. What changes for gravity

Let $f$ be the physical events per site per proper tick. Keep the paper's Poisson chain calibration, $L_*=c\tau_*$, regular coarse volume and angular trace fixed. Then
$$
v_{\rm ev}/L_*^4=\pi m_4^4/24,\quad V_{\rm site}=f v_{\rm ev}/L_*,\quad
G_0/G_*=\frac{\sqrt3}{16\ln 2}(6\sqrt2 f\pi m_4^4/24)^{2/3}.
$$

| Physical assumption at $m_4=2.3219$ | $a/L_*$ | $A_{\rm ch}/L_*^2$ | $G_0/G_*$ |
|---|---:|---:|---:|
| $f=1/2$ | 2.52726 | 2.76567 | 0.99750 |
| $f=1$ | 3.18415 | 4.39022 | 1.58344 |

These are conditional predictions for different physical clock assignments. Merely relabeling the same causal events cannot change gravity. If the clock or the point process changes as well, the same $m_4$ need not apply. Under imposed bare equality the inverse calculation gives $f=0.501878$. The [November check, item 5](../../Forward%20tests%202026-11-09/m4_asymptote/independent_check/FINDINGS_2026-11-10.txt) confirms that the 0.5019 in C.8 is inferred using the matched volume. It gives no independent count of physical gates. The quoted fit error of about 0.0010 at half rate does not cover this choice.

### Dependency map

| Result | What the audit changes |
|---|---|
| Full §§5–6, B, H.8–9, Q.4 and Q.9 | The local count, closure spectrum, entropy and specified marked-transfer traces survive when the same marginal and temporal process are retained. The charged clock also needs the same synchronization. |
| Full §24.1–2 and J.2 | The hosted model explicitly uses common labels and a soft collision penalty. Its results concern that model. Its one-cell checks cannot establish Q.11's global vacuum. |
| Full §23.1, Q.11 and Q.11b | The binary cut, selected angular weight and $G_0\hbar/c^3=A_{\rm ch}/(4\ln 2)$ survive in the coherent construction. A purely common classical string does not reproduce that entanglement. |
| Full C.8, J.11–14 and [compact §14.2](../../../01%20Current%20Papers/Compact/Entropic%20Scalar%20EFT%20Compact.tex) | Qualify the physical event count. The bare ratio, lengths and conversion $G_{\rm vol}/G_*=(G_{\rm vol}/G_0)(G_0/G_*)$ depend on it. The dimensionless $a^2/G_0=6.403019$ and fixed-ensemble ratio $G_{\rm vol}/G_0$ do not change under a common rescaling. J.11 says the host lacks an independently identified clock-event register. |
| Full I.5, I.8, O.1, P.9 | Check the owner intensity, clock attachment, fixed event measure and record budget if identifying the schedules. Independent site Poisson counts require a separate link to a synchronous star cover. O.1's local volume form is stronger than a fixed total. The non-reuse theorem survives. |
| [CDT chapters 2–3](../../../01%20Current%20Papers/Microstructure%20CDT/chapters/02_bonds_scale.tex), [comparison](../../../01%20Current%20Papers/Microstructure%20CDT/chapters/07_comparison.tex) | The paired scale is a selected continuation. The chapters put the two readings side by side. The 0.9975 value and its conversion to an absolute interacting scale need the qualification. |
| [Empirical paper, results and basis](../../../01%20Current%20Papers/Empirical%20Results/01_results_and_basis.tex) | It reports the conditional bare comparison and uses measured Newton gravity for the effective calculations. This audit does not change those observational fits. |

## 5. Recommendation

Preserve the distinction between the coupled seven-state face, the local routed code, the coherent binary bond and an event of the physical clock. My preferred candidate for testing the paired calibration is a **joint renewal of four complete bonds with the associated residuals**. A precise conditional statement would be that the half-event count follows if these complete groups, with each bond used once, are the primitive clock events. This preserves the numerical calibration without requiring perfect copies of local seven-valued readings. It explicitly changes the justification offered by the [original face-count argument](../../Forward%20tests%202026-11-09/m4_coincidence/FACE_COUNT_FINDINGS_2026-11-10.txt).

The unresolved question is whether the physical vertex enforces that grouping and supplies the fresh factors. The present record alone cannot tell whether an initialized, inaccessible extra factor existed before its first coupling. The ontology can dispense with spatially disconnected precursor cells. It still needs a law of admissible event outputs and the physical source of unbounded record capacity.

### Reproduction

Run `python -B shared.py`, `python -B renew.py` and `python -B origin.py` here with assertions enabled. The last two use NumPy. The calculations are finite checks and analytic arguments, with no new cosmological simulation or change to a paper, prior result, VM file or registration.
