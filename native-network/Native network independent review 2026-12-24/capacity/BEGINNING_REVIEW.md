# Can the smallest closed web grow?

Independent check, 24 December 2026. [Claude's rule](../../Native%20network%20toy%202026-12-23/growth%20by%20contents/the%20beginning/BEGINNING_RULE.txt) · [Reproducible results](beginning_checks.txt)

**The way a swap is divided among points decides whether the start survives.** The saved equations force every 20-cell amplitude to zero at the proposed strengths. Giving each swapped face half the swap, then sharing its half among its six points, lets the start and first joined web survive. This change preserves the total swap strength and the weighted reverse counts. Its physical justification remains open.

## What checks out

* My [earlier independent enumeration](../pocket/REVIEW.md) gives no 8-cell web, one 10-cell sphere and no other sphere through 14 under the embedded-cage rules. The 10-cell sphere is the closed pocket. This does not specify the initial state of the universe.
* I rebuilt the quotients of the 1, 19 and 154 saved representatives at 10, 20 and 30 cells. They pass the spherical link tests and their fundamental group presentations reduce to the trivial group. I use the saved transition lists and symmetry orders. I have not proved those lists exhaustive for every move allowed by the ontology.
* Exactly one of the 19 middle webs balances at every point with regular cells. Every point sees rings of lengths **4, 4, 8, 8**. This gives exact cancellation and nonzero individual bends. It establishes instantaneous balance on a closed sphere. Persistence, accessibility and the flat torus question need separate tests.
* Only the immediate joined class has the recorded reverse joining, with relative weight $(1/24)/(91/30)=5/364$. The 60 labelled additions out of the start contribute $60h/3$ in the projected operator. The reverse contribution is $2h$. Weighted by $1/240$ and $1/24$ the two flows agree. The same weighted counts agree for every pair of swap classes. An inverse can require undoing swaps. Counting direct inverses alone cannot determine a time direction.

## Exact obstruction with the original sharing

I rebuilt every point equation from cell incidences. Let $x$ be the start amplitude, $y$ the 19 middle amplitudes and $z$ the 154 upper amplitudes. Claude imposes no equations on the upper webs. The inner product uses $1/|\mathrm{Aut}|$ per web.

With bend off, all rows are differences. Constant per-web amplitudes solve them exactly. Thus the squared norm of the projected unit start is at least its overlap squared with the normalized constant solution, $3/88937$. I obtain **0.000033732164118**. The output format in proj.py rounds this to 0.000. With bend on, the zero is exact at the proposed coefficients, for either sign and every nonzero growth strength.

Here is why. The middle layer gives 144 distinct rows. The coefficient matrix of $z$ has rank 113. Taking its 31 independent left null combinations removes $z$, and also cancels **all** terms proportional to growth strength, including the reverse link to the start. The remaining system is

$$ (\beta B+\tau T)y=0. $$

Here $B$ includes the negative half-bend and $T$ includes swap differences. At $\beta=0.26893$ and $\tau=0.514$ the rank is 19 over the rationals. Thus $y=0$. Of 174 amplitudes only 41 free directions remain after the empty start row, all on the upper boundary. Normalizing a numerically tiny projection of the start in this case gives meaningless layer fractions.

The exceptional ratios can be found exactly. A nonzero solution requires every 19-row determinant of $T+rB$ to vanish. Six selected minors have greatest common divisor proportional to $r(45r-29)$. Direct substitution confirms rank 18 at both roots. The only possible ratios with nonzero swap strength are **0 and 29/45**. The second is a mathematical exception, with no physical reason here to tune to it.

### Giving the start contents

With total contents $M$ spread equally over the 20 starting points, the summed start equation for the proposed sign is

$$ (M-10\beta-20h)x+20h\,y_{\rm joined}=0. $$

If only the start receives contents, it can survive precisely at $M=2.6893+20h$. At $h=0.2$ this gives 6.6893 in the proposed units. **Every middle amplitude still vanishes.** This tuning would give a misleading success if survival alone were measured.

I also tested adding the same nonnegative total contents to each middle web, shared uniformly per point or in proportion to its number of cell corners. The first case can lose rank only at a negative total, $-56083/28125$. The second has a constant nonzero maximal minor. Localized matter, matter with its own states, or a changed joining operator remain open. A diagonal term alone does not model records carried through a joining.

## One alternative with no extra strength

Claude shares a swap uniformly over the union of the two faces. I tried counting each occurrence on a face. For faces $F,G$ my local fraction at $p$ is

$$ [\mathbf 1_{p\in F}+\mathbf 1_{p\in G}]/12. $$

A shared point receives two contributions. This follows if the local generator is additive over the two participating faces, each face is equivalent and its six positions have equal weight. These are assumptions. The same sum over points and the same inverse counts do not establish a local reversible evolution operator.

Now the 31 combinations cancel the swap term as well. The reduced rank is 15, and the joined class is among the four free middle coordinates. With $x=1$ and no contents one can set $y_{\rm joined}=1+10\beta/(20h)$ for every positive $h$ and solve for the top. This is half of the explanation. The other half is that the unconstrained top can absorb the swap terms. This freedom may disappear when top equations are added.

The following entries give the **conditional percentage at 30 cells** after projecting and normalizing the start. They are not transition probabilities.

| Growth strength | Proposed sign | Bend off | Reversed sign |
|---:|---:|---:|---:|
| 0.05 | 99.866 | 99.436 | 99.881 |
| 0.10 | 99.471 | 99.071 | 99.351 |
| 0.20 | 98.233 | 97.234 | 97.261 |
| 0.50 | 95.672 | 92.638 | 96.227 |
| 1.00 | 94.812 | 93.143 | 95.342 |

Both signs exceed the bend-off share at **all five** settings. The proposed sign beats the reversed sign at only 0.1 and 0.2. At 0.2 the proposed sign projects only 0.0610% of the original norm squared, versus 0.2457% with bend off. The shift in conditional share cannot establish growth. Track the survival of the start and its direct joined neighbour as constraints are added at 30 cells with an outgoing layer allowed. Test both signs, bend off and both sharing rules. Separately derive how a local clock weights a repeated point on two faces. A common kernel by itself specifies neither the physical clock nor a transition measure.

## Earlier empty pockets

I rebuilt the four flexible geometries from their saved lengths. The most local leaves 46 cells regular, gives volume 60.069466 from 54 and balances instantaneously. For all four, the joint derivative of point balances and face areas with respect to log squared lengths has full row rank 388, with smallest singular values 0.01472 to 0.01626. I checked the analytic derivatives against directional finite differences. In that flexible model no nonzero lapse and area multipliers can give stationarity. This supports Claude's correction. The broader solid-cell search remains inconclusive. The newer fixed-shape argument relies on a specific map from the tetrahedral data to a cage.

## Reproduction

From this folder run `python -B beginning_audit.py`, `python -B beginning_exact.py` and `python -B rest_audit.py` with Python, NumPy, SciPy and SymPy. The scripts use the original saved data read-only. The rank calculation reconstructs integer contributions from face incidences before applying rational coefficients. The projections use floating point and check both the original and rounded row sets.
