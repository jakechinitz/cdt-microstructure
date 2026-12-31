# Can this box represent the production webs?

31 December 2026. Saved geometry audit. The fixed spatial layer, six toroidal slices and target \(N_{41}=5184\) preclude the requested density. Hold the proposed vertex move and stop here before interpreting shear. The separate 64k runs, scoring rules and physics remain unchanged.

## Geometry sets a ceiling

Write \(V,E,T\) for the numbers of vertices, edges and tetrahedra of one closed simplicial spatial three-torus. Each triangle belongs to two tetrahedra, and Euler's relation gives \(E=V+T\). [Murai and Novik, Theorem 1.1](https://arxiv.org/pdf/1606.02550) gives \(g_2=E-4V+10\ge10m\), where the fundamental group here needs \(m=3\) generators. Therefore \(T\ge3V+20\). This uses ordinary simplicial manifolds, with distinct simplices determined by their vertices. Generalized gluings would require a fresh check.

In this code \(N_{41}=2\sum T\). One layer is fixed at 72 vertices and 432 tetrahedra. The other five have a combined 2,160 tetrahedra at the target. They can have at most \(\lfloor(2160-100)/3\rfloor=686\) vertices. Thus

- At the target, \(N_0\le758\) and \(N_0/N_{41}\le0.14622\). The 32k mean requires about 831 vertices. Within 2% of target the ceiling stays below 0.147.
- Even counting only the five free slices gives at most 686/4320 = 0.15880. Without any pin, the six tori together would give at most 824 vertices at this size.
- With this pin the general bound is \(N_{41}\ge6N_0+632\). A ratio of 0.160 requires at least 15,800 pieces by this bound alone. It does not guarantee a seed there. A pure sequence of (2,8) insertions preserves \(N_{41}-6N_0=2592\) from the initial box and would first reach 0.160 at 64,800.
- The ceiling explains why the requested match is impossible. It does not explain why the observed ratio stays as low as 0.083.

## The spring hid rapid removal of newly inserted vertices

In the first 500 sweeps of the four randomized arms, accepted insertion/removal counts were 12/12, 12/12, 9/9 and 11/11. The initial 432 vertices all survived. At sweep 200 of pair_1_0 the count was 433. The two longer continuations ended at 432, with \(N_{32}/N_{41}\) of 2.176 and 2.192. These counts document rare, transient additions.

For the spring \(0.001(N_{41}-C)^2\), moving C from 5184 to 4408 increased the cost of a +6 move by 9.312 at the same state. Its uncapped forward weight is multiplied by about 0.0000903. At the original center the six earlier pilots accepted 7,618 to 8,588 insertions apiece in 500 sweeps (pilot/0 through pilot/5, s05.json). Even those pilots retained the original scaffold at 1,500 sweeps. Initial conditions differ. This comparison cannot assign all of the effect to the spring. The offset corresponds to a large extra linear term in \(N_{41}\), even with the mean volume on target. Adjusting κ₄ alone also affects the relative weights at fixed \(N_{41}\) when \(N_{32}\) changes.

The older 16-layer L6H1 torus at roughly 47,700, with the same κ₀ and Δ, reached vertex ratios 0.0843, 0.0893, 0.1093 at 1,000, 2,500 and 6,000 sweeps. Its last \(N_{32}/N_{41}\) was 1.480. This short adapting run cannot establish equilibrium or rule out larger tori.

## Ordinary moves on the two spherical 32k parents

The 20 starting windows average \(N_0/N_{41}=0.16038\) and \(N_{32}/N_{41}=1.26454\). Restricting vertex density to layers at least 35% of peak gives 0.15765. Six consecutive layers from three before the peak to two after give 0.15735. Both remain above the pinned whole-box ceiling. Topology and pinning can change the natural densities.

| Sweeps apart | Vertices gone | Spatial tetrahedra gone | All high layers above 90% | All 40 layers above 90% |
|---:|---:|---:|---:|---:|
| 1,000 | 52.4% | 84.0% | 0/20 | 0/20 |
| 2,000 | 62.6% | 91.8% | 6/20 | 0/20 |
| 5,000 | 75.6% | 97.4% | 20/20 | 15/20 |
| 10,000 | 83.6% | 99.1% | 20/20 | 20/20 |

The last two lags are exploratory. At every lag all 30 initially busiest vertices retained their identities in all 20 windows. This says nothing by itself about their subsequent ranks or neighborhoods. Cell turnover alone cannot establish independent samples or erasure of a planted signal. These windows belong to two trajectories. The original gate applies to each free layer of a pinned test, so even a strong result here cannot validate that test.

## Decision

Use naturally populated spherical interiors as the reference for a future local calibration with opposite planted distortions and a null control. Their topology cannot directly support the torus winding readout. The global spherical chart failed on 24 of 24 slices. The 99.2% figure describes ideal local directional data only. Validate the signal and noise on a geometry that passes the density and turnover checks before interpreting waves. The earlier 10.4× and 14.6× gains describe edge replacement in this particular box only.

[Plan](DENSITY_PLAN.md) · [32k method](density.py) · [Measurements](turnover.csv) · [Longer intervals](density_lags.py) · [Longer results](turnover_lags.json) · [Box comparison](density_extra.py) · [Counts](density_extra.json) · [Prior move test](RESULT.md)
