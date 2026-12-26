# Can two history sheets in the same family cross?

Independent check of the proposal following test 34 in [Space from bits](<../Space from bits 2026-12-25/LOG.txt>) · 25 December 2026

**Under the ordered bit insertion rules below, every finite batch gives back the same directed lattice.** The new questions become extra thresholds in the four old lists. Questions in a list remain ordered. A crossing would mean realizing both mixed answers 01 and 10, along with 00 and 11, for two questions in that list. This is impossible. Thresholds in different lists can cross freely.

There is a second, shorter obstruction to volume growth. It survives even if the lattice proof ceases to apply.

## 1. Count the links before assigning any weight

Take a complete cut consisting of the events at ticks t and t+1 and all links between them. Requiring degree four at both ends of every cut means that every interior event has four predecessors and four successors. In a closed finite history with $N_t$ events on layer t,

$$4N_t=\#\text{links across the cut}=4N_{t+1}.$$

The cut itself has $N_t+N_{t+1}$ events. Its size is constant too. This holds for each history individually, independent of the sum over histories. No choice of phases can supply missing transitions.

More generally define $B_t=\sum_{\rm lower}(d_{\rm out}-4)-\sum_{\rm upper}(d_{\rm in}-4)$. In a selected region let I count links entering from outside and O count links leaving. The degrees in B include those links. Double counting gives

$$4(N_{t+1}-N_t)=B_t+I-O.$$

For a closed space with equal volume per event and $N_t\propto a^3$, constant fractional expansion $a(t+\Delta t)/a(t)=e^{H\Delta t}$ requires

$$B_t/N_t=4(e^{3H\Delta t}-1)\simeq 12H\Delta t.$$

If some proposed process supplies b net units of B per occurrence, its required count per old event is the right side divided by b. A four-in, four-out crossing contributes **zero**. No crossing density gives positive H under these assumptions. For $H\Delta t=0.01$, the required excess is about 0.121818 units per old event. See [examples](history_balance.csv). This is a necessary count, with no guarantee about distances, smoothness or dynamics.

An infinite history needs a boundary check. For the future of the origin in the unaltered lattice, $N_t={t+3\choose3}$. On the next layer each zero coordinate excludes one predecessor from the selected cone. Summing over the four coordinates gives $I=4{t+3\choose2}$, $O=0$, exactly the entire increase times four. The same terms are missing incoming links if the cone is taken as the entire history. This explains the cubic front with no bulk creation. An infinite graph with extensive influx, variable volume units or a changing definition of the physical slice needs separate analysis.

## 2. What counts as inserting a bit

Start with the whole directed integer lattice $x\in\mathbb Z^4$, steps $+e_i$. Add k globally named binary questions, with k finite. At each old site retain a nonempty set $F_x$ of distinct new words. A word b there defines an event $(x,b)$ at tick $\sum_i x_i+|b|$, where $|b|$ counts ones. An old step keeps b fixed. A within-site step changes one zero to one. Assume undirected history distance equals

$$\|x-y\|_1+d_{\rm Ham}(b,c).$$

Thus every available unit edge is present, and shortest paths between words at one site stay there. The old coordinates are retained as ordered threshold bits. Impose four in and four out everywhere on the final history. The proof permits infinitely extended sheets and does not require any intermediate history to be legal.

These are assumptions about the history. A Hamming distance test on one spatial cut alone would be insufficient. The result leaves open histories with a beginning or boundary, deletion or reassignment of old words, infinitely many simultaneous new labels, or a different relation between spatial neighbours and temporal links.

## 3. One sheet in plain terms

Mark old sites as zero only, split, or one only. At a split site the lower copy needs four old predecessors. The upper copy has one incoming link from the lower copy, so precisely three old predecessors are split and one is zero only. Forward, precisely three successors are split and one is one only. A one-only site stays one-only in every forward direction, since a zero word would require all four zero predecessors. Zero-only propagates backwards.

Suppose the one-only exit from a split site x is along i. For every other direction j the site $x+e_j$ is split, and $x+e_j+e_i$ is one-only by forward propagation. Its exit is therefore also i. Applying this argument at each split predecessor shows that its exit is i too. In particular $x-e_i$ cannot be split. It is the unique zero-only predecessor. All transverse neighbours are split, which fills the plane $x_i=\text{constant}$. Its two adjacent layers and the half-spaces beyond are forced. This uses the unit links and degrees alone.

## 4. Can simultaneous insertions evade the argument?

### A. The pure regions of each question are orthants

A word of maximum weight at x has no upward step inside its site. It must be present at all four successors. A minimum word similarly propagates one step backwards. In particular every old bond has a lift.

For a nonconstant question j let P be sites with only answer 1, M those with only 0 and S the mixed sites. P is upward closed. If a successor admits 0, take a minimum-weight word there among those with answer 0. It has no downward step within its site, so all old predecessors admit 0. M is downward closed by reversal.

At any site outside P take a maximum-weight word among those answering 0. Its only possible upward step inside the site flips j. At least three old successors therefore admit 0. At most one successor can belong to P. Dually at most one predecessor of a site outside M can belong to M.

Thus two distinct forward neighbours in P force their common predecessor into P. In fact P is closed under coordinatewise minimum. Given two incomparable members, draw monotone paths from their minimum to each along their disjoint sets of increasing coordinates. Adding the two path displacements gives a rectangular grid. The far two edges are in P by upward closure. Fill the squares backwards to reach the minimum. A nonempty P is therefore a product of upper intervals. To test membership at any candidate satisfying the separate lower bounds, take one witness per coordinate at or below that coordinate and take their minimum. The dual statement holds for M.

### B. Only a flat slab can be mixed

Set $h(x)=\max_{b\in F_x}|b|$. It is nondecreasing in every coordinate by the maximum-word argument. If $h(x)=h(x+\mathbf 1)$ for $\mathbf 1=(1,1,1,1)$, a maximum word at x propagates throughout that unit box. At its upper corner the word has four incoming old links and no upward internal step. It is isolated within that site's set of words. Hamming shortest paths give connectivity there, so the set is a singleton.

Along k+1 consecutive diagonal steps at least one such equality occurs since $0\le h\le k$. S cannot contain arbitrarily large boxes. Both P and M must be nonempty, since otherwise a whole upward or downward cone from a site admitting the opposite of the sole pure answer would be mixed.

If P imposes a lower bound on coordinate i and M imposes an upper bound on a different coordinate l, violating both bounds makes an arbitrarily large mixed box. Hence both are half-spaces normal to the same axis. A mixed slab separates them, since an old edge must lift and pure opposite sets are disjoint.

### C. Every slab has thickness one

Write $m_i(x)=|F_x\cap F_{x+e_i}|$, the number of lifts of an old bond. It is between 1 and $2^k$. Sum the four-in, four-out equations over the words at x. The internal steps cancel, giving

$$\sum_i[m_i(x)-m_i(x-e_i)]=0.$$

Fix i and sum over a strip between two fixed i-normal faces with transverse coordinates in $[-L,L]^3$. The side flux is $O(L^2)$ since the strip thickness is fixed. Choose one face below all i-normal slabs. Except at $O(L^2)$ sites where transverse slabs meet it, all answers there are fixed and $m_i=1$. Therefore the mean of $m_i$ on every fixed parallel face tends to 1 as L grows.

If any mixed slab included neighbouring i-layers, every intervening i-bond would have at least two lifts. Both endpoints admit both values of j. For each value, a shortest path between two such words with that value must traverse the old bond once without changing j. These two lifts contradict the mean of 1.

### D. Bits placed in the same layer have one common order

Take two bits in the same i-normal layer. If a mixed pattern 10 occurs anywhere on it, it occurs everywhere on it. Choose a maximum-weight word at that site realizing 10. Its only possible internal upward step breaking the pattern flips the second bit. No internal upward step preserves it by maximality. The old forward i-step is impossible because that second answer is still zero. All three transverse successors must carry the word. The minimum-weight argument gives all three transverse predecessors. Iterate, and likewise for 01.

Pick a site on the layer far enough from transverse slabs that the other bits are fixed identically there and at all transverse neighbours. Let J be the group placed in this layer. The all-zero and all-one words on J occur there and at those neighbours by lifts of the incoming and outgoing i-bonds. At the zero word the three transverse forward links are present and the forward i-link is absent. Exactly one internal flip is available. Every shortest path from zero to any other word here must begin with this flip. Thus no other bit of J can appear before that first bit anywhere on the plane by the mixed-pattern propagation just proved.

Repeat at the forced prefix. The prefix exists at every one of those neighbours by a shortest path from zero to all ones and the precedence already proved. While unfinished it has three transverse forward links and no forward i-link, forcing one next flip. Every word containing a remaining bit contains the prefix, so shortest paths from that prefix enforce the next precedence. Propagation extends each precedence to the whole plane, including intersections. This proves a common total order.

### E. Recover the lattice

Discard constant questions, which shift the tick origin. Set $y_i=x_i+\sum_{j\ {\rm assigned\ to}\ i} b_j$. Along each old axis, each layer has been replaced by consecutive prefix positions. Their ranges are disjoint and the prefix is unique, so the map is injective. Every forward link maps to a positive unit coordinate step. With four distinct successors and predecessors the image contains all eight neighbours of every image point. It is the entire lattice. Tick is the coordinate sum up to a constant. Every cut therefore has the original diamond geometry. This also proves the result for repeated finite batches.

## 5. Independent local checks

The [plan](HISTORY_CROSSING_PLAN.md) preceded the checks. [Integer enumeration](star_enum.py) generates the four predecessor and successor sets around a central site and checks shared two-step possibilities. These are necessary tests. A surviving local pattern alone need not extend to infinity.

| Central choices | Candidate neighbourhoods | Survive local consistency |
|---|---:|---:|
| One split bit | 16 | 4 |
| Two bits with all four answers | 7,056 | 12, one per ordered pair of distinct axes |
| Two bits in a three-word chain | 6,400 per order | 4 per order, one per axis |
| Two bits branching at either end | 384 per orientation | 0 |

[Full enumeration](stars_arc.csv) · [Separate local solver](history_local.py) · [Solver results](history_local.txt) · [Projection checks](two_projection.txt). The earlier stars.csv used a weaker test. Run the enumeration in an empty output directory because it opens the CSV exclusively.

## What remains viable

The [capped history experiment](CAPPED_MODEL.md) uses changing spatial sections of four-dimensional pieces. Four spatial neighbours there do not require a four-to-four correspondence of events across ticks. The counting obstruction identifies a concrete distinction between the two models. A candidate bridge must exhibit the change in the number or volume of spatial cells and account for its incoming and outgoing data. The present proof supplies neither a growth amplitude nor evidence of de Sitter expansion.
