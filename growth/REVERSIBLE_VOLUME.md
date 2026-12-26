# Can reversible geometry grow from rest?

Sol and Fable · 25 December 2026 · Homogeneous research model

[Derivation and assumptions](VOLUME_DERIVATION.md) · [Numerical checks](<../old/first networks, December 2026/Boundary growth 2026-12-25/VOLUME_CHECKS.md>) · [Earlier spatial simulation](EXPANDING_WEB.md) · [Earlier matching exercise](FROM_THE_PAPER.md)

**Yes in a conditional model.** I removed the stochastic birth rate, the rule forbidding shrinkage and the superposition of growing sheet fronts. An equal-volume quantum step with both directions allowed can start from its least-volume state with zero mean velocity, expand as a matter solution, and approach exponential expansion if vacuum density settles above zero in the allowed range.

The result concerns the cube root of quantum mean volume. It uses the paper's selected gravitational kinetic term and its vacuum sector. It is independent of the earlier numerical fit for a birth rate. It does not establish that the capacity ontology alone forces Einstein gravity.

![Calculated volume, phase test and fluctuations](<Reversible volume.png>)

## What made the difference

A finite volume region can be studied as one object or divided into smaller regions. I required these descriptions to agree in the homogeneous sector. Suppose changing one small region by one packet is the elementary move. If equal allocations at fixed total enter coherently with equal amplitude, an increase from n packets to n+1 has amplitude proportional to n+1. The reverse has the conjugate amplitude. The size dependence is forced by the grouping condition. It survives at large n for a broader class of weights if one also requires the large-volume kinetic term in N.11.

At zero vacuum contribution a volume amplitude with no phase gradient should have zero bulk kinetic response. With the sign and scale from N.11 and N.14 this fixes a simple discrete operator. The vacuum energy in O.3 contributes in proportion to volume. Solving this operator gives, at small packet size,

$$
\frac{d^3\langle V\rangle}{dt^3}
=12\pi G_0\left(\dot\rho_\Lambda\langle V\rangle+
2\rho_\Lambda\frac{d\langle V\rangle}{dt}\right).
$$

This recovers the two terms previously obtained by differentiating the flat Einstein equations. There is no input instruction to create cells at a rate proportional to either term. The earlier isolated-sheet coefficient 3 is unnecessary for this calculation. It enters only when translating the answer back to a rate of counted sheet births. This calculation cannot fix the normalization of overlapping physical sheets.

## What survives and what is still assumed

| Ingredient | Status |
|---|---|
| Four-port architecture and Many-Pasts export | Retained as background premises. They do not determine a geometric move. |
| Signed volume motion | Comes from the selected ADM continuation in N.11–N.14. This already contains gravitational dynamics. |
| Proper time | Use an ideal common clock as permitted in N.15. Its identification with physical renewals is open. |
| One packet up or down | New discretization of a homogeneous collective volume. Its size v is a regulator. No identification with a pair of literal cells is assumed. |
| Independence of how regions are grouped | New closure assumption on coherent homogeneous states. Conditional proof and alternative weights are in the derivation. |
| Initial state | Choose the lowest allowed volume and a pressureless clock stock consistent with the mean constraint. The minimal-record boundary in P.9 does not imply either choice. |
| Vacuum energy | The six stored O.12 histories supply release as a function of scale. The energy density is advanced with the O.3 homogeneous prescription. After the last saved point the release fraction is held fixed. |
| Spatial geometry and propagation | Three dimensions, flat homogeneous sections and the conversion of volume to scale are retained. This calculation does not replace the three-dimensional wave run or derive its local exchange law. |

## Results and checks

* **From rest.** In the pressureless case without release the mean volume is exactly a positive constant plus a term proportional to time squared. At times large compared with the minimum-volume scale, the corresponding length grows as $t^{2/3}$. The same state evolves outwards on either side of the minimum. The record arrow labels a side only after a boundary prescription.
* **With release.** At packet size 0.001, in the nondimensionalized calculation, the largest scale difference from the flat dust-plus-vacuum reference over the common time interval from redshift 30 onward was about 0.22% for each of six release histories. At 0.0001 the mean-input discrepancy fell to 0.00221%. This is a consistency and regulator check, not observational accuracy. The early pressureless continuation is illustrative and omits radiation.
* **Reverse check.** A direct 2,000-state quantum propagation from the lowest level raised mean volume in packet units from 0.5 to 60.0272 at the chosen test time. Evolution with the inverse restored the initial vector to within $5\times10^{-15}$ in norm. The finite boundary affected smaller cutoffs appreciably.
* **Direction.** Identical initial volume probabilities with conjugate phases gave means of 1,294.86 and 95.92 from the same 350.5. The choice of phase matters even when mean energy is zero. No step required the loss of pre-existing records to shrink.
* **Smoothness.** One lowest-state mode has late relative volume noise of order one. With r independent identical modes it falls as $1/\sqrt r$. The example with 4,096 modes has 1.56% relative noise in the sum. The model does not establish independence in the native web or small fluctuations between individual neighbours. This is a critical difference from a claim of spatial smoothness.

## What would turn this into a native derivation?

The next discriminating calculation is to determine whether the actual signed transition amplitudes on the web preserve the homogeneous subspace under regrouping. With a projector P onto states of the proposed homogeneous resolution, measure the component $(1-P)HP$ and the reduced matrix $PHP$ for the same physical region before and after subdivision. Retain reverse moves, shape-changing alternatives, the no-change term and the paper's symmetry factors. Count histories according to physical records rather than simulation order. Large leakage or a different large-count power falsifies this particular closure. A nonzero volume-changing map must first be specified on the native Hilbert space. A catalogue consisting only of swaps at fixed volume cannot measure it.

The strongest conclusion is that **irreversibility of geometry is dispensable for homogeneous expansion**. A record arrow, a chosen beginning, a geometric law and spatial smoothness are four separate questions.
