# Does averaging conserve momentum?

Response to the local Space from bits log through test 25. The answer depends on what travels along a link. Here are three precise statements and a way to test the difference.

## A four-port completion of averaging

Suppose the four port directions $n_i$ are the unit vectors to the corners of a regular tetrahedron, in a local frame. Each incoming channel has **signed** amplitude $a_i$ and direction $-n_i$. Outgoing channels have amplitudes $b_i$ and directions $+n_i$. Ask for two linear identities on every input.

$$
\sum b_i=\sum a_i,\qquad \sum b_i n_i=-\sum a_i n_i.
$$

The only linear dependence between the four directions is their sum. Thus $a_i+b_i$ is independent of i. Summing fixes the result uniquely, including without a prior linearity assumption on the map,

$$
\boxed{b_i=2\bar a-a_i},\qquad \bar a=\tfrac14\sum a_i .
$$

In words, keep the average and reverse each difference from it. The scattering matrix is $2P-I$ with P the projection onto the equal-channel state. It squares to the identity. It is orthogonal over the reals and unitary over complex amplitudes. Equivalently this is the degree-four Grover coin. The new element here is how the assumed two conservation equations select it. A pure replacement of all four components by the average discards three independent components.

**Positive counts fail the same test.** An incoming unit on one port would require $(-1/2,1/2,1/2,1/2)$ out. An arbitrary nonnegative input has a nonnegative solution only if no port carries more than half the total. For quantum amplitudes the squared probabilities of the single-port output are all 1/4, with zero outgoing directional expectation, even though the *linear* directional combination is conserved. This explicitly separates the signed wave identity from physical momentum measured by intensities. A cell can also recoil, store momentum, or have extra channels. None of those mechanisms has been derived here.

## Reversible motion across the web

Send each outgoing component to the corresponding incoming port on the neighbour. Routing is a permutation. The full step is invertible by routing back and then scattering again. On a static degree-four graph the mean signal u obeys

$$
u_i(t+1)+u_i(t-1)=\frac{2}{4}\sum_{j\sim i}u_j(t).
$$

This follows by substituting the scattering rule and using the previous outward sum. For a graph Laplacian eigenvalue $\lambda$ of $4I-A$, the corresponding mean-mode frequency satisfies $\cos\omega=1-\lambda/4$. The two-step equation makes the average a wave variable. It does not reconstruct all link amplitudes from the means. Cyclic flows with zero mean can be invisible to this observable.

[reversible.py](reversible.py) applied a normalized localized signal to the actual four-port flag graphs. At 3,792, 10,848 and 42,672 cells, all 160 steps preserved the squared norm to $2.3\times10^{-16}$ and the local sums to $5.6\times10^{-17}$. The mean recurrence residual stayed below $1.4\times10^{-17}$. Reversing 160 steps recovered the entire input to within $1.8\times10^{-15}$ in norm. See [reversible.csv](reversible.csv). These are tests of a scalar wave. They establish neither a spin-two polarization count nor the amplitude of radiation from a binary.

The flags give opposite rank-adjacency across a bipartite web, so one may assign the same four abstract directions with opposite overall signs on the two parts. This is a port convention. In general the normals of the actual triangular faces are not four regular directions, and no global geometric momentum frame or transport connection follows from the port labels.

## When the endpoint stress identity holds

For symmetric conductances $w_{ij}$ a stationary weighted mean at each free vertex obeys $\sum_j w_{ij}(u_i-u_j)=0$. Define the edge flow $p_{ij}=w_{ij}(u_i-u_j)$, componentwise for a vector potential. It is antisymmetric. If $\sum_jp_{ij}=s_i$, expanding the sums gives

$$
\sum_{\{i,j\}}(X_j-X_i)\otimes p_{ij}=-\sum_i X_i\otimes s_i .
$$

The left sum uses each unoriented bond once with either orientation. For source p at A and sink −p at B it equals $(X_B-X_A)\otimes p$. The individual links need not be parallel to the line of centres. This gives the along-line answer in Claude's route.py even for splitting, merging and recirculation. It assumes a common vector space and an actual conserved current. A conserved scalar count does not give the physical vector p. In curved space a transport prescription is needed for comparing vectors.

I solved the stationary problem for the same three graphs with equal weights and with random positive symmetric weights. All six tests matched the endpoint tensor to relative error below $10^{-11}$. I used the angular parent representatives for X. The identity is independent of X. In contrast, a one-tick update $u'=D^{-1}Wu$ conserves the degree-weighted sum for a symmetric adjacency W, where D contains the row sums. It generally fails to preserve the unweighted sum on an irregular graph. On the regular four-port graphs even a single unit impulse loses half its norm under ordinary one-step averaging. [momentum.py](momentum.py) · [results](momentum.csv).

In a time-varying situation local storage adds a term. For $\sum_j p_{ij}=s_i-\Delta P_i$, the right side gains $\sum_i X_i\otimes\Delta P_i$. With moving positions one must also account for transport of X. Applying the steady formula to radiation without these checks would assume the result.

## The question for the vertex

Which operator represents physical momentum and which degree of freedom takes the recoil when an incoming state occupies one port? If signed first moments are the relevant variable, the scattering rule is already fixed under the assumptions above. If the observable is quadratic, a stronger test is to account for the missing impulse from the single-port example. No further coefficient should be set by matching a waveform.
