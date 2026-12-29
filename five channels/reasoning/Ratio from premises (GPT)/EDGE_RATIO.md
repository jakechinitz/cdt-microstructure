# Can the paper select a time edge?

27 December 2026. Analytic audit of the full theory, with an exact symbolic check. No simulation observable, fitted coupling, phase location or preferred expansion profile is used to choose a length. The existing constructions and their history are known, so this is a result-independent argument, not a blind prediction.

**For the five-type model as specified, the ratio of edge magnitudes must be one if the integer-channel rule applies to all its triangles and one spatial triangle carries one channel.** This is conditional on keeping the genuinely nonlayered pieces available. The paper allows other choices of the history domain. Its renewal calibration does not pick one of them.

## 1. The quantities being compared

Use spatial squared length \(a^2\), Lorentzian time-edge squared length \(-\alpha a^2\), and rotated length squared \(+\alpha a^2\). The length ratio is \(\sqrt\alpha\). This assumes the common two-length continuation. The ratio \(r\) below counts Euclidean area channels. Neither number is the coefficient of a term in the action or a count of renewal ticks.

Let \(A_t\) be the Euclidean area of a triangle with \(t\) time edges. Base times altitude gives

\[
 A_0=\frac{\sqrt3}{4}a^2,\quad
 \left(\frac{A_1}{A_0}\right)^2=\frac{\alpha(4-\alpha)}3,\quad
 \left(\frac{A_2}{A_0}\right)^2=\frac{4\alpha-1}3.
\]

Q.11b gives the last ratio for the layered construction. Applying the same area per channel also to the first mixed type extends that premise to our broader catalogue. With \(m\) spatial channels and \(n\) two-time-edge channels, \(r=n/m\) and \(\alpha=(1+3r^2)/4\).

## 2. What is forced by keeping the current domain

Label each local piece by the sizes \(p,q\) of the two groups joined by all its time edges. The other \(5-p-q\) vertices have only spatial edges. The five types under consideration are \(12,13,14,22,23\), with reversed orientations allowed. This inventory and the exclusion of \(11\) are model premises. No sampled frequency enters the argument.

Each of \(12,13,22\) has a time edge and an isolated vertex, giving a one-time-edge triangle. Each also has two time edges meeting at a tip, giving a two-time-edge triangle. Thus **any one** of these types suffices. It need only be allowed as a realizable local configuration.

With \(m=1\), \(A_1/A_0\) must be a positive integer. Its maximum is \(2/\sqrt3<2\), hence it is one. Then \((\alpha-1)(\alpha-3)=0\). At \(\alpha=3\), \(A_2/A_0=\sqrt{11/3}\), impossible. At \(\alpha=1\) the rotated simplices are regular and both ratios are one. The causal signs still distinguish space and time. This recovers the earlier Simplex without slices argument with only the five retained types.

The important premise is **admitting local configurations that cannot be assigned two adjacent time levels**. Merely declining to impose a global slicing does not entail that premise. A sum can be defined locally and still force every piece to layer. Changing the length on this five-type domain while retaining all its assumptions is therefore unavailable. The implication also needs the one-channel normalization. With multiple spatial channels the maximum bound applies to a rational number instead of an integer.

## 3. The two competing paper constructions

For layered pieces \(14,23\), the one-time-edge area is absent. The Q.11b interface has \(4V-2E\) external ports and its \(3+1\) boundary has \(1+3n\) external channels. Hence \(n\) is odd when \(m=1\) and there are no auxiliary external ports. This is a necessary condition on that encoding.

* At \(n=1\) one primitive tetrahedron supplies four spin-three faces and the seven-dimensional invariant space. Its identity is an isometry. The two layered simplex types exist at \(\alpha=1\).
* At \(n=3\) the paper explicitly constructs the four-cell chain and six-cell cycle, with the rank checks and Gram normalization of Q.11b. This gives \(\alpha=7\), hence length ratio \(\sqrt7\). A single rotated edge of that length already exceeds the sum of two spatial edges. A one-time-edge triangle cannot exist.

Both permit normalized boundary sewing at the level in question. This does not establish a complete dynamics for either. The paper specifies three for its selected nontrivial encoding. Deriving three from port parity alone would also require a reason to demand unequal counts and then minimize them. With arbitrary \(m\), parity only says \(m+3n\) is even.

H.8 maximizes record entropy for a specified marginal and history space. Q.11 fixes the full-turn amplitude per channel, \(b=\ln2/(2\pi)\), giving \(\exp(bN_h\delta_h)\) for an assigned hinge. Q.11b expressly includes the history domain in its input. None of these statements compares regulators or assigns an area multiplicity to a mixed hinge. H.15 preserves a supplied clock and orbital operator during refinement. A native joint reset has circuit depth one while the direct pair comparator has depth three. Neither circuit depth is a geometric spacing.

## 4. A stronger obstruction to selecting the ratio by event counts

Suppose each type of simplex represents a fixed positive integer number of records of the same physical four-volume. Allow the two types to carry different counts. Even fixed rational shares would require a rational ratio of their Lorentzian volumes.

From J.12, after canceling \(a^4/96\),

\[
 \frac{V_{32}^L}{V_{41}^L}
 =\sqrt{\frac{12\alpha+7}{8\alpha+3}}
 =\sqrt{\frac{9n^2+10m^2}{6n^2+5m^2}}.
\]

**This is irrational for every positive rational channel ratio.** Take \(m,n\) coprime. If \(3\nmid m\), the fraction inside the radical is \(1/2=2\) modulo three. A rational square with numerator and denominator units modulo three can only be one there. If \(m=3k\), then \(3\nmid n\). The numerator is \(9(n^2+10k^2)\) and the denominator is \(3(2n^2+15k^2)\). Both parentheses are nonzero modulo three. The fraction contains exactly one net factor of three, impossible in a square. This exhausts the cases.

The proof uses the paper's rotation relating the Euclidean areas to the Lorentzian lengths. It does not quantize Lorentzian timelike areas independently. It covers arbitrary spatial bundle counts and makes no use of a numerical calibration. Assigning fixed numbers of renewal records to different interface patches cannot repair this particular exact-volume identification.

**Clock check.** The normal separations between the affine spans of the two vertex groups in the isolated Lorentzian pieces are
\(h_{41}=a\sqrt{\alpha+3/8}\) and \(h_{32}=a\sqrt{\alpha+7/12}\). The offsets are sums of squared circumradii of the two regular bases, namely \(0+3/8\) and \(1/4+1/3\), in units of \(a^2\). When \(m=1\),

\[
 \frac{h_{32}^2}{h_{41}^2}=\frac{2(9n^2+10)}{3(6n^2+5)}.
\]

The denominator contains exactly one factor of three and the numerator contains none. These two local heights cannot both be whole multiples of one common tick. A shared combinatorial time label need not be an equal proper height in each piece. J.10's apex clock alone cannot establish a universal tick count.

**Why C.8 survives.** It gives a mean event density and a longest-chain calibration with fluctuations. At fixed count \(M\) and a specified partition, the conditional counts have probabilities \(M!\prod_i f_i^{k_i}/k_i!\), with \(f_i=V_i/\sum_j V_j\). Summing over all allocations gives \((\sum_i f_i)^M=1\). Irrational mean ratios cause no difficulty. This conditional placement rule alone supplies no relative preference between geometries. A proposal with geometry-dependent observed records or an unconditioned total would be a different question.

## 5. Consequence for measuring physical volume

At equal edge magnitudes all Euclidean pieces have the same volume. The Lorentzian volumes of the five retained types differ. For edges in units of \(a\), set \(2G_{ij}=d^2_{0i}+d^2_{0j}-d^2_{ij}\) with signed squared distances. Then \(96V/a^4=\sqrt{|\det(2G)|}\).

| Type | Euclidean determinant for general \(\alpha\) | Lorentzian magnitude of determinant at \(\alpha=1\) |
|---|---|---:|
| 12 | \(-4\alpha^2+12\alpha-3\) | 19 |
| 13 | \(-3\alpha^2+12\alpha-4\) | 19 |
| 14 | \(8\alpha-3\) | 11 |
| 22 | \(-(2\alpha-7)(2\alpha-1)\) | 27 |
| 23 | \(12\alpha-7\) | 19 |

Consequently a volume observable under this continuation is

\[
 V_L=\frac{a^4}{96}\left[\sqrt{11}\,N_{14}
 +\sqrt{19}\,(N_{12}+N_{13}+N_{23})+\sqrt{27}\,N_{22}\right].
\]

Here \(N_{pq}\) counts either orientation of the specified time-edge graph. The three radicals are rationally independent. Exact equality of this physical four-volume across two configurations would require all three grouped counts to match. A fixed total piece count fixes Euclidean volume at this ratio. It need not fix the continued physical volume. This is a diagnostic one can compute from type counts without changing the sampling measure. It supplies no new action term, and it is conditional on the continuation being the physical one.

## Sources and reproduction

* Full manuscript, H.9a paragraph 4a, C.8 equations for the Poisson law and face sharing, H.8 and H.15, J.10 time asymmetry, J.11 event conversion, J.12 simplex volumes, Q.11 absolute angular transfer and Q.11b connected patches and causal history sum. Approximate source lines 5172–5239, 6800, 7015–7026, 7723–7732, 10476–10500, 13567–13584, 13645–13679, 13715–13815 and 19851–19881, 20115–20277. File SHA256 4c008a8200853b56f3182da427bb9fb96b68d2499f02db80dd7cc1b6fd11e1ab.
* Prior local derivations in Simplex without slices/HANDOFF.md and Capacity incidence/CHANNELS_AND_CLOCK.md. The port parity result is already explicit in Q.11b. The rational-volume and two-height arguments above extend that analysis.
* Run `python -B verify_ratio.py` in this directory for exact Gram determinants, triangle roots, height algebra and modular cases. The source hash is printed for identification. No simulation data are read.
