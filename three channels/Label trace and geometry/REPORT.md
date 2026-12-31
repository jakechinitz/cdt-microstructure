# What remains after tracing out the information labels?

31 December 2026  |  Read-only derivation for the three-channel runs

**Keep the current vacuum weight.** The capacity bonds already supply the angular weight in Q.11b. After accounting for it, the remaining vacuum multiplier is exactly one in that construction, history by history. The shared classical labels of Sections 24–25 give a genuine extra factor in a different ensemble. They can change which spatial geometries are common. Given all the spatial slices, they leave the odds of every way to join those slices unchanged.

The two prescriptions are explicitly separated in the full paper, lines 2598–2611 and 13816–13824. The manuscript hash is in trace_results.json. All line numbers below refer to that version of 01 Current Papers/Full/Entropic Scalar EFT.tex. No production trajectories or gravity measurements enter these calculations.

## 1. The selected vacuum

In Q.11 (19768–19830), a cell has 35 unordered sets of four distinct marks, 24 routings and two orientations. Write

\[
 P_s=\frac{e^{-\eta_* K^2(s)}}{\sum_{s'}e^{-\eta_* K^2(s')}},
 \qquad \sigma=\bigoplus_s(P_s/3)I_3,\qquad
 \rho_{\rm cell}=(I_{16}/16)\otimes\sigma .
\]

The probabilities of the 1,680 states are \(P_s/48\). Their sum is one. The 16 virtual occupations are correlated across cells. One normalized pair per bond gives \(\rho_{\Gamma,*}=|\Omega_\Gamma\rangle\langle\Omega_\Gamma|\otimes_v\sigma_v\). Each residual register has unit trace. So does the global state, even on a graph with cycles.

**Renewal.** Q.11 (19848–62) exports the old register to history and prepares the normalized new one. If applied as a conditional reset between different sizes, the map is \(R_{ba}X=\rho_{b,*}\operatorname{Tr}_a X\). Then

\[
 R_{cb}R_{ba}X=\rho_{c,*}(\operatorname{Tr}_b\rho_{b,*})\operatorname{Tr}_a X=R_{ca}X .
\]

With unit input and a final trace the factor is one. A cyclic product has superoperator trace one as well. This calculation explains why repeatedly counting fresh microstates would overcount. The size-changing reset here assumes a compatible preparation. It supplies neither a graph change amplitude nor a proof of coherence between different exported records.

**Absolute weight.** Trace preservation alone leaves an arbitrary scalar multiplying an unnormalized Euclidean amplitude. Q.11 (19864–82) fixes that scalar by the full-turn condition and the positive continuous angular semigroup. With \(b=\ln 2/(2\pi)\),

\[
 K_h(2\pi)=I_2/2,\quad K_h(\theta)=e^{-b\theta}I_2,\quad
 \left[\operatorname{Tr}\prod_w K_h(\theta_{hw})\right]^{N_h}
 =\left[2 e^{-b(2\pi-\delta_h)}\right]^{N_h}
 =e^{bN_h\delta_h}.
\]

This is where the information enters the geometry. In Q.11b (20196–20273) the chosen patch is an isometry, and normalized packets on shared tetrahedra contract to one. With \(J^\dagger J=I\), the encoded transfer obeys \((J\widetilde T J^\dagger)^n=J\widetilde T^n J^\dagger\). Taking the periodic trace gives the original geometric trace. For a closed history the weight including symmetry is therefore

\[
 \frac{1}{C(\mathcal T)}
 \exp\left[b\sum_h N_h\delta_h-\lambda_{\rm vol}\sum_\sigma V_\sigma\right]
\]

before the specified volume treatment. For the current run the equivalent count action and pin give

\[
 \ln\pi_0=-\ln C+(\kappa_0+6\Delta)N_0-\kappa_4(N_{41}+N_{32})
 -\Delta(2N_{41}+N_{32})-\varepsilon(N_{41}-\bar N)^2 + {\rm const}.
\]

At \(r=3\), \(\kappa_0+6\Delta=6\ln 2\). The resulting \(64^{N_0}\) is already included. There is no extra factor of \(1680^{N_{\rm cell}}\) or independent Gibbs partition sum. J.12 expressly permits this shortcut if the domain, counting, sewing and volume prescription match. This result audits the label factor only.

There is a premise here. Sewing and two-step positivity admit an extra \(D\widetilde T D\). The paper invokes the single-weight commitment to select \(D=1\) for this vacuum (19942–54). Raw patch norms would change it (20242–46). The ontology and one-cell probabilities alone do not fix all possible interacting measures.

## 2. What the shared classical rule actually does

Sections 24.1–2 and 25 (2617–32, 2880–2944) and J.2 (13229–39) specify one common seven-valued mark per spatial triangle. Two neighboring cells must see the same mark. Put \(F_t\) equal to the number of triangles in spatial slice \(\Sigma_t\), and \(N_c=\sum_t n_3(\Sigma_t)=N_{41}/2\). The exact marginal is

\[
 \pi_{\rm dec}(\mathcal T)\propto \pi_0(\mathcal T)\widehat Z_{\rm cap}(\mathcal T),\qquad
 \widehat Z_{\rm cap}=e^{\beta\mu_{\rm cap}N_c}\prod_t Z(\Sigma_t),
\]
\[
 Z(\Sigma)=7^{-F}\sum_{\{m_f\}}\prod_{c\in\Sigma}
 \exp[-\beta(\eta_* K^2(m_c)+\lambda_{\rm coll}n_{\rm coll}(m_c))],
 \qquad K^2=48-\frac{(\sum m)^2-\sum m^2}{3}.
\]

Here \(\pi_0\) denotes the chosen bare host. Using the current host for that symbol illustrates a proposed extension. Section 24 used its own host. This calculation uses the paper's same-sign reading. The unrestricted base measure at \(\beta=0\) gives exactly one. The finite collision penalty is three in J.2. Strict exclusion is a separate limit.

Thus \(S_{\rm eff}=S_0-\ln\widehat Z_{\rm cap}\). One common bulk subtraction removes a constant energy origin. Recomputing the subtraction separately for every geometry would erase the effect by definition. A term \(+xN_c\) in the log weight corresponds to \((\delta\kappa_0,\delta\Delta,\delta\kappa_4)=(3x,-x/2,x/2)\) (13776–79). It cancels at exactly fixed \(N_{41}\) and matters with a finite pin. A residual difference at identical counts cannot be absorbed by any of those three count coefficients.

### Exact finite sum at identical counts

Start with the boundary of the four-simplex 01234. Insert vertices 5, 6 and 7 by stellar subdivision inside the following successive tetrahedra.

| Sphere | Parents | Spatial vertex orders |
|---|---|---|
| A | 0123, 0124, 0134 | 4,4,4,8,8,8,10,10 |
| B | 0123, 0125, 0126 | 4,4,6,6,6,10,10,10 |

Both are closed three-spheres with 14 tetrahedra and 28 triangles. Different vertex orders prove they are inequivalent. A staircase triangulation of each tetrahedron times an interval, repeated for 40 periodic layers, gives \((N_0,N_{41},N_{32})=(320,1120,1120)\) in both histories. Every wall was checked to occur twice. The geometric count action, volume pin and common label subtraction cancel in the comparison. Symmetry factors stay in the original odds.

| Label prescription | Multiplier on B/A odds per slice | Multiplier for 40 copies |
|---|---:|---:|
| Selected Q.11b vacuum, after angular weight | 1 | 1 |
| Section 24, coupling off | 1 | 1 |
| J.2 finite penalty, beta 1 | 1.030828 | 3.36856 |
| Strict exclusion with closure tilt | 1.035711 | 4.06953 |
| Strict exclusion alone | 1.036039 | 4.12144 |

These are corrections to odds, not total odds. The finite sums use exact tensor contraction up to rounding. Reversing the contraction order agrees within \(3\times10^{-16}\) relatively. An integer count checks exclusion alone. For this pair almost all of the difference already occurs with exclusion alone. Repeating the same slice deliberately magnifies the ratio. This supplies an existence proof, with no estimate of a typical effect at 32k.

## 3. A direct test of the stuttering question

For any two admissible histories with the same spatial slices, the product above cancels identically. More generally, writing \(B\) for the entire set of fillings between slices,

\[
 P_{\rm dec}(B\mid\Sigma_1,\ldots,\Sigma_K)
 =P_0(B\mid\Sigma_1,\ldots,\Sigma_K).
\]

This follows by dividing the weight by the sum over all compatible fillings. It holds for any spatial label energy of the stated form, at any strength, with all pre-existing symmetry factors retained. It requires the same geometric host and no temporal label interactions.

**Explicit witness.** Use B from the preceding table as every slice. In one slab, order the spatial vertices globally. For each ordered tetrahedron \(v_0,\ldots,v_3\) make four simplices with lower vertices \(v_0,\ldots,v_j\) and upper vertices \(v_j,\ldots,v_3\), for \(j=0,\ldots,3\). Common faces inherit the same subdivision. Slabs meet along unchanged tetrahedra. This is a triangulation of \(S^3\times S^1\).

A vertex of rank \(i\) in an incident tetrahedron touches \(4-i\) outgoing and \(i+1\) incoming pieces when the two orders agree. Reversing the order on alternate slabs changes the sum from 5 to \(8-2i\) and \(2+2i\) on alternate layers. Direct enumeration gives

| Ordering of successive slabs | Largest four-dimensional vertex order per layer |
|---|---|
| Ascending throughout | 50, 50, 50, 50, … |
| Ascending, descending, repeated | 80, 44, 80, 44, … |

Both have 1,120 spatial and 4,000 mixed triangles, the same simplex counts, and exactly the same spatial triangulations. Both prescriptions give **unit relative label correction**. These are constructed histories with constant spatial volume. This is a demonstration about the busiest-point observable, not a scored hump or an equilibrium sample. Geometry multiplicity and the distribution of spatial slices can still favor one behavior indirectly.

## 4. Why the two meanings of a shared face matter

The C.8 event assignment (5213–22) uses a shared face label and correlated closure on a balanced complex. Q.11 uses an entangled virtual pair and a product of residual states. These need a dictionary if they are to describe the same simultaneous local readouts.

There is a simple obstruction under the displayed Q.11 encoding. Let \(M_A\) be the original mark measured on A's specified port, and \(S_B\) the original unordered set on its neighbor B. The encoding preserves the set index. The residual set at B is independent of any A-local measurement. Since the four marks are distinct and permutation symmetric, \(P(m\in S_B)=4p_m\), where \(p_m=P(M_A=m)\). Agreement on the two faces requires membership. Therefore

\[
 P(M_A=M_B)\le P(M_A\in S_B)=4\sum_m p_m^2=0.571665 .
\]

The opposite sign convention gives the same bound by symmetry. For a single shared qubit pair and otherwise private ancillary systems there is an even stronger bound for ordinary local readout. A's outcome prepares an unnormalized state \(\tau_m\) of trace \(p_m\) on the other half. B's effects \(E_m\) sum to \(I_2\). Then \(\sum_m\operatorname{Tr}(\tau_m E_m)\le 2\max p_m=0.292623\). This second bound assumes that single pair is the only shared resource and a local tensor-product measurement description applies. The subset bound already rules out perfect copying.

Consequently the literal shared classical mark cannot be obtained just by reading the two existing Q.11 registers locally. A shared record defined on a bond, a joint projection, or extra correlations would require their own definition and normalization. This leaves the interpretation of the C.8 calibration open. It does not calculate a new value of G.

## 5. Decision and scope

Leave the ongoing runs unchanged. The selected vacuum sum has no omitted label multiplier. The decorated calculation would test a new physical assumption about how labels are shared. It can select spatial structures but cannot resolve the choice between the two fillings in Section 3.

The next useful distinction in saved data is between each layer's **intrinsic** vertex orders (number of incident spatial tetrahedra) and the **four-dimensional** orders at those same vertices, separating incoming and outgoing contributions. If only the latter alternate, a spatial label penalty has no direct handle on the difference. That observation alone would not identify equilibrium or prove a specific temporal interaction.

For a coherent many-pasts calculation, off-diagonal terms can depend on overlaps of exported records. H.14 and Q.11a (10270–88, 20071–87) explicitly distinguish this issue from the vacuum trace. An interacting measure would require the corresponding joint transfer and its centering. No result here settles Lorentzian evolution, large-scale gravitational normalization or the frequency of stuttering.

## Reproduction

The calculation uses Python, NumPy and psutil on the Windows workspace. From this directory, the following check reads the archived outputs and writes no files.

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -c "import trace_check as c, slab_order as s, json; assert json.loads(json.dumps(c.compute()))==json.load(open('trace_results.json')); assert s.verify()==json.load(open('slab_results.json')); print('Verified')"
~~~

The check uses the recorded paper hash and bitwise numerical outputs on this machine. Across other numerical libraries compare with a tolerance. The working contraction is trace_check.py. The earlier initial_contraction.py is retained only as a draft. The added order witness is slab_order.py.
