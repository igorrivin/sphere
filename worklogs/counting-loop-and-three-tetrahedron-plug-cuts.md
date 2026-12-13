# Counting cuts with both loop plugs and three-tetrahedron plugs

Choose a uniform perfect matching on the \(2N\) named stations of an oriented circle with fixed origin. Contract each matched pair to obtain the quartic Euler graph. Suppose it has two nonempty connected shores, \(d\) direct edges between them and \(m\) pairwise disjoint connected plugs. Each plug has precisely one external edge to each shore, and there are no other edges between the pieces. Assume \(k=m+d=2t\ge4\) and \(0\le d\le t-2\). Each plug is either a single self-loop vertex or a three-vertex block. Then the probability of admitting such a cut with **at least one three-vertex block** is \(O(N^{-5})\). The internal matching of a three-vertex block can be arbitrary, so the estimate includes each of the specified pinched three-tetrahedron types.

Every plug is a single interval in the Euler circle. Indeed exactly two circle adjacencies cross its vertex boundary, and the circle is connected. Its stations match internally. Replace each of the \(j\ge1\) three-vertex plugs (six consecutive stations) by a single matched adjacent pair; the rest of the cyclic order is inherited. This produces a loop-plug witness on \(2n\) stations, with \(n=N-2j\ge N/3\), because the original plugs use at least \(3j\) distinct vertices. Both shores, their sizes and the \(d\) direct edges survive.

Use the arc-placement count in [Theorem 2 of the loop-cut density proof](pinched-cut-plugs-asymptotic-cut-density-and-nonplanar-bipartite-spheres.md). For a fixed pair of shore sizes \(a\le b\) and fixed \((m,d)\), its upper bound on *witnesses*, with all stations of the two shores matched internally, is

\[
 U_n(a,t,d)=\frac{2n}{t}{2t\choose d}
 {2a-1\choose t-1}{2b-1\choose t-1}(2a-1)!!(2b-1)!! .
\]

The terms \(a\ge2\), divided by \((2n-1)!!\) and summed over parameters, are \(O(n^{-4})\) by the bounds in that proof. Its estimates sum the displayed witness counts themselves; no disjointness of the corresponding events is required. When \(a=1\), connectedness gives \(t\le a+1=2\), hence \(t=2,d=0,m=4\). The sole normalized term is \(n(2b-1)(2b-1)!!/(2n-1)!!=O(n^{-3})\), with \(b=n-5\).

For fixed \(j\), lifting the reduced placement bound to \(2N\) named stations multiplies it by at most

\[
                        \frac{N}{n}{m\choose j}15^j .
\]

Indeed select the \(j\) loop ends to expand and one of the \(5!!=15\) internal pairings at each. For the origin factor, root the cyclic list of the \(t\) alternating arc pairs temporarily at a designated arc start. Its placements now have \(2N\) choices for that start instead of \(2n\), with identical shore compositions and exactly \(t\) possible designated starts per witness in either size. This counts even when the original fixed station lies in the interior of an expanded plug or the arc-length record is periodic.

Passing from counts to probabilities gives the additional factor

\[
              \frac{(2n-1)!!}{(2N-1)!!}
              \le (2n+1)^{-2j}.
\]

For \(j=1\) the \(a=1\) term has \(m=4\) and is therefore \(O(n^{-3}n^{-2})\). On the \(a\ge2\) terms use \(m\le n\), giving \(O(n^{-4}n^{-1})\). For \(j\ge2\) use \({m\choose j}\le n^j/j!\) and the combined \(O(n^{-3})\) reduced witness bound. Since \(N/n\le3\), the sum over these \(j\) is at most

\[
                  O(N^{-3})\sum_{j\ge2}\frac{(C/N)^j}{j!}
                  =O(N^{-5})
\]

for an absolute \(C\). A matching may have several witnesses; the union bound gives the asserted probability. The estimate concerns the whole specified cut in the rooted Euler ensemble. Existence of a single three-vertex two-terminal block alone is a different event.
