# What do the records remember?

24 December 2026. Working note on the Q.11 bond vacuum, retained graph and the partner-lock control. [Exact results](record_checks.txt) · [Control design](RECORD_CONTROL.md) · [Control logs](partner_lock_results.txt) · [Geometry calculations](NATIVE_TICK_AUDIT.md).

## The paper separates three questions

* Q.11 and P.9 export the old replaceable register into history. The finite reset is an isometry. The reduced present can forget information retained in the history.
* Q.11a first undresses the geometric frame. The exported common capacity state need carry no label identifying one matching against another. The retained graph evolves under its own operator. The full paper explicitly leaves coherence between geometries with different event records open (source lines 10285–10288).
* The decoherence functional adds amplitudes within a coarse event. Distinct orthogonal records remove interference terms in the reduced probabilities (9911–9925). The complementary-record theorem (9171–9194) gives the suppression factor. The transition probabilities still need dynamics.

The paper does not give a universal yes or no to whether every partner exchange leaves a distinguishable record. Its construction stores replacement data and protects selected coherent variables. A separate interaction could record geometry. The amount of stored information alone puts no bound on the distinguishability of two graph branches.

## Orthogonality and transport

Use the same labelled ports on both sides. Create the occupied modes in order of their left ends. The Q.11 states are Slater products of the orbitals $(L_i+R_i)/\sqrt2$ and $(L_i+R_{\pi(i)})/\sqrt2$. The inner product is the determinant of the single-particle overlap matrix. This follows by expanding the antisymmetrized products. With fixed creation order,

$$
\langle\Omega_{\rm id}|\Omega_{\pi}\rangle
=\det((I+P_\pi)/2)
=\prod_{c\text{ cycle of }\pi}2^{-|c|}\,[1-(-1)^{|c|}].
$$

A different global phase convention can change the phase of a nonzero overlap. Any even-length cycle gives zero. [bond_records.py](bond_records.py) verifies the signed occupation expansion and the action of the transported modes for all 873 permutations at sizes one through six. The unsigned binary contraction $2^{\#c-n}$ is a different calculation. An overlap amplitude of $1/4$ would give $1/16$ in a bare projection probability.

For a transposition of right modes, the occupation-space unitary $S_R$ fixes the vacuum, exchanges the two creation operators and supplies the fermionic sign on double occupation. It preserves total number and parity. In the convention above,

$$
\langle\Omega_B|\Omega_A\rangle=0,\qquad
\langle\Omega_B|S_R|\Omega_A\rangle=1.
$$

On the encoded graph states this is exactly the distinction exposed by Q.11a. Since $\mathcal J$ is an isometry,

$$
\langle\mathcal J B|U_{\rm phys}|\mathcal J A\rangle
=\langle B|U_{\rm geom}|A\rangle .
$$

A graph exchange accompanied by $S_R$ is a concrete unitary example. It supplies no claim about locality, duration, or the realized microscopic coupling. A graph-only operator acting trivially on the bond modes followed by projection back onto the instantaneous vacuum would pick up the bare overlap. That prescription needs its own physical justification. Q.11a also explicitly uses binary switches (20029–20049).

## Keeping a record

For a real rotation on two encoded graphs with first column $(c,s)$ and second column $(-s,c)$, an initially definite A enters the state $c|A\rangle|e_A\rangle+s|B\rangle|e_B\rangle$ after writing a normalized record. Tracing the record gives $P(B)=s^2$ and off-diagonal $cs\gamma$ for real $\gamma=\langle e_B|e_A\rangle$. After a second identical rotation the probability is $2c^2s^2(1+\gamma)$. With $c=4/5,s=3/5$, the first result is 36% for both perfect and absent distinguishing records. The second result changes from 92.16% to 46.08% when the paths become fully distinguishable. These numbers illustrate the operator distinction and have no fitted physical meaning.

Repeated dephasing can inhibit motion in a particular limit. Take $m$ equal substeps of angle $\omega T/m$ with full dephasing after each. The two-state population difference is multiplied by $\cos(2\omega T/m)$ at each step, giving $P(B)=[1-\cos^m(2\omega T/m)]/2$ from A. It tends to zero for fixed $\omega T$ and increasing $m$. A finite prescribed tick without an independent value of $\omega$ gives no such prediction. A perfect exchange at every tick still exchanges even under full recording. No lifetime threshold follows.

## Partner lock

The [control script](partner_lock.py) suppresses every proposed partner change and verifies all 6,144 port matches per report in each locked run. The relative frames can still turn around a fixed port. With the original three-tick floor and weights, both locked seeds crossed below half by sweep 60 and ended at six-loop incidence fractions 0.001 and 0.006. Diamond adjacency, port pairing, ordinary graph distances and the bare Q.11 matching state stayed fixed throughout. The rotated face identifications changed. The code's observable measures the fraction of directed hinge states in length-six circuits. A common matching does not specify those circuits once extra frame data enter. The result applies to the version allowing separate turns. The swap-only variant would have no moves under this lock.

The local evidence settles necessity within this toy. Simple partner exchanges are unnecessary for the observed loss of the six-loop signal. Keeping three-way exchanges while eliminating standalone turns changes two aspects of the model at once. A change in outcome could not be assigned to the fermionic overlap alone.

## A further test of spatial topology

Apply the [inversion cage interpretation](NATIVE_TICK_AUDIT.md) to the 128-cell periodic box. A small sphere about an ordinary vertex must have Euler characteristic two. For every move passing this check compute the number of independent one-dimensional cycles modulo boundaries, $b_1$ over the chosen field. If two spaces have different values they cannot be homeomorphic. Equal values do not prove homeomorphism. The flat periodic box gives three over each field tested.

[matching_topology.py](matching_topology.py) builds the primal boundary matrix from the identified segments and hexagons, and independently builds the dual one from the network bonds and circuit traversals. For a connected complex the count is $E-V+1-\operatorname{rank}\partial_2$. Every column is checked to be a cycle. The dual calculation uses 256 bonds and 128 cells as dual vertices. [odd_homology.py](odd_homology.py) includes signs by orienting primal segments by vertex color and dual bonds from A to B. The two calculations agree on the reported link-passing cases.

| Change from flat | Tested | Fail local test | Pass local but change $b_1$ mod 2 | Pass preceding tests but change $b_1$ mod 3 |
|---|---:|---:|---:|---:|
| Turn one bond at A0 | 8 | 0 | 0 | 8 |
| Single local swap at A0 through a B neighbor | 324 | 72 | 252 | 0 |
| Three-way exchange at a common neighbor, family below | 1,458 | 1,180 | 276 | 2 |

These are enumerations, with no probability measure. Translation covers all A choices, and interchanging A and B with reversed translation gives the reflected swap family on the flat graph. The three-way candidates are an exploratory construction outside net4. Take the three A neighbors of B0 on ports 0, 1, 2. Each picks one of its other three bonds. Cycle their B partners in either direction. Each new pairing has three allowed frame choices. This gives $3^3\cdot2\cdot3^3=1458$ cases. Only two pass the first two tests. Both cycle the port-3 ends of A0, A3, A12 and transport the other three port labels in the corresponding cycle. Both have $b_1=4$ modulo three. This test makes no assertion about every possible three-way move.

A lone turn has a simple witness. The changed contact originally lies on six oriented hexagons chosen to cross it from A to B. The turn joins these into two groups of three. Every new circuit crosses the contact zero or three times with sign, while an old hexagon in the same network graph still crosses it once. Counting crossings modulo three now detects a cycle which used to be a boundary. [turn_witness.py](turn_witness.py) checks both the oriented sums and the independent relation for every turn at A0. The signed primal and dual ranks give $b_1=3,4,3$ over fields of orders 2, 3 and 5 respectively.

**Conditional consequence.** If the cages are literal spatial cells and each spatial slice must retain the topology of the initial periodic box, the current single-move sampler cannot leave flat space while enforcing those conditions. A frozen result would be built in. The next useful test is to construct a nontrivial move with a verified topology-preserving local replacement and then derive its amplitude. If changes of topology or singular microscopic states are intended, their presence needs to be included in the interpretation of the observable. H.9a specifies the homogeneous realization and leaves curved data open. The separate Appendix J foliation filter does not impose a topology restriction on this native toy.

All calculations here are outside Lean. No manuscript, registered rule, ongoing run or original toy source was modified.
