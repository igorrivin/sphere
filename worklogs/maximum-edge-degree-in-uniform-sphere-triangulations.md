# The longest edge link in the uniform sphere census

Let \(\Delta_N\) be the maximum physical edge degree of a uniformly chosen unmarked generalized triangulation of \(S^3\) with \(N\) tetrahedra. Use either all vertex counts or just one vertex, and let \(q\) be the growth rate in that class. If \(q<\infty\), then for every pair of positive constants
\[
       a<\frac1{\log q},\qquad b>\frac{3}{\log(1+3/q^2)}
\]
we have \(\Pr(a\log N\le\Delta_N\le b\log N)\to1\). This controls how many attachment positions a *single* physical edge typically offers as sphere size increases. In particular, a median maximum degree growing faster than \(\log N\), or slower than \(\log N\), on any infinite sequence of sizes would imply superexponential sphere growth. The constants use natural logarithms.

Let \(F_n\) count spheres of the chosen class with an ordered tetrahedron. For any \(L>q\), the [one-vertex](sphere-growth-from-the-density-of-one-two-tetrahedron-ball.md) and [all-vertex](unrestricted-sphere-ratios-from-pillows-and-stellar-centres.md) ratio theorems give the uniform estimate
\[
                        F_{n+j}/F_n\le L^j
                    \quad(n\ge n_0(L),\ j\ge0).
\]
This uniformity over increasing \(j\) is what allows degrees on a logarithmic scale to be estimated at every census size.

## Upper tail

For a physical edge \(e\) let \(r_{fe}\in\{0,1,2,3\}\) count the sides of a parameter triangle \(f\) that map to \(e\). Write \(p_e(x)=\prod_f(1+r_{fe}x)\). The coefficient of \(x^t\) selects a site in each of \(t\) different faces on \(e\). For \(t\ge2\) the [ordered lune inverse](reversing-ordered-lune-insertions-with-one-flag.md) inserts \(2t-2\) tetrahedra and recovers the entire ordered sequence from the final marked degree-two edge, one of its two new tetrahedra and one of two exterior facets. The original flag survives in an original tetrahedron. The parameter-site inverse allows self-paired faces: the bank at a selected side is a specific parameter facet throughout. Four-edge connectivity was used in the earlier block count to keep outputs in that subclass. For the present populations only the native sphere and vertex preservation is required. A size-\(m\) output has at most \(6m\) physical edges and at most four final marks per such edge. Therefore
\[
  \mathbb E_{\rm flag}\sum_e [x^t]p_e(x)
       \le 24(n+2t-2)F_{n+2t-2}/F_n .
\]
The constant and linear terms summed over edges are at most \(6n\) and exactly \(6n\). For \(0<x<L^{-2}\), summing the estimates gives \(\mathbb E_{\rm flag}\sum_e p_e(x)\le C_{x,L}n\), uniformly for large \(n\). Since \(\sum_f r_{fe}=d_e\), concavity on \([0,3]\) gives \(p_e(x)\ge(1+3x)^{d_e/3}\). Consequently
\[
       \Pr_{\rm flag}(\Delta_n\ge H)
         \le C_{x,L} n(1+3x)^{-H/3}.
\]
For any \(b\) in the theorem choose \(L>q\) and \(x<L^{-2}\) so that \(b\log(1+3x)>3\).

## Lower tail

Put \(H=\lceil a\log n\rceil\), \(K=2\lceil H/2\rceil\). Start from a flagged sphere with \(\Delta_n<H\). In a deterministic order from the flag select a set of \(m\ge n/5\) tetrahedra, no two distinct members face-adjacent. Choose \(t\) of them. At each selected tetrahedron install the relative chain of \(K+1\) copies obtained by alternating double-facet attachments on opposite diagonals. It replaces one tetrahedron at cost \(K\) and carries a cross edge of degree at least \(K+1\). Its four outer facets carry the input pairings. This works on self-paired inputs by installing the chain in the parameter tetrahedron first. Keep the old root order on the first copy if its chamber is used. A flag on the first copy determines the whole chain of known length and all four original corners. [Relative chain, transported flags and mark count](edge-degree-tails-at-the-sphere-growth-rate.md#a-lower-tail-bound-at-full-growth)

Every marked first copy is incident to an edge now of degree at least \(H\). At most \(6t\) old edges were touched, each of old degree less than \(H\), and there are \(6(K+1)t\) new incidences in the replaced chambers. Thus no more than \(6Ht+6(K+1)t\le18Kt\) output chambers can carry a mark. Choosing these \(t\) marks, with their at most 24 corner orders, recovers the input and the chosen subset. The probability of \(\Delta_n<H\) in the flagged census is therefore at most
\[
   L^{Kt}\,\frac{24^t\binom{18Kt}{t}}{\binom{\lceil n/5\rceil}{t}}
         \ \le\ \left(\frac{2160\,\mathrm e\,Kt L^K}{n}\right)^t .
\]
Choose \(L>q\) so that \(a\log L<1\), and take \(t=\lfloor n/(4320\,\mathrm e\,K L^K)\rfloor\). Then \(t=n^{1-a\log L+o(1)}\to\infty\), and the probability is at most \(2^{-t}\). Finally the [symmetry estimate](asymmetry-from-replacing-the-boundary-frame-of-a-sphere-ball.md) gives exponentially small total variation distance between uniform unflagged spheres and the projection of uniform flagged spheres at finite rate. Both maximum-degree estimates thus apply to the unmarked census.
