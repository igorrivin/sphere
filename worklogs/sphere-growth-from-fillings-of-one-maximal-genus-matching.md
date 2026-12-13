# The unrestricted growth question on one circle of paired sites

Number \(4g\) sites cyclically and fix \(\alpha=(1\,2\,\ldots\,4g)\). Take just the fixed-point-free involutions \(\sigma\) for which \(\alpha\sigma\) is a single cycle. Thus a candidate is a perfect matching with a condition that is checked by following one permutation. The four colour matchings of its ring are \(A\sigma,A,B,B\), where \(A,B\) are the two alternating matchings of a fixed cycle. The resulting table has exactly \(8g\) tetrahedra. Its two singular links are the same genus-\(g\) surface, and truncation gives its product with an interval. [Ring, suspension and link formula](two-singular-links-in-the-module-permutation-family.md)

Let \(L_g(K)\) count those numbered matchings for which the two boundary components of the **actual doubly truncated ring** can be filled to a triangulated \(S^3\) of at most \(Kg\) tetrahedra. The truncation uses a fixed triangulated template per original cell, with the subdivided inherited facets matched. The fillings can be arbitrary, with arbitrary collars beyond these retained cells. Write \(S_n\) for the usual uncoloured sphere count. There are absolute \(K_0,c\) such that, for \(g=n+1\),
\[
  S_{g-1}\ \le\ e^{cg} L_g(K_0), \qquad
  L_g(K)\ \le\ 24\lceil Kg\rceil \sum_{t\le Kg}S_t .
\]
Consequently an exponential bound on \(L_g(K_0)\) proves an exponential bound on **all** the sphere triangulations. Conversely, a superexponential lower bound on \(L_g(K)\) for **any one fixed** \(K\) proves a superexponential lower bound on spheres. The circle, size, permutation type and retained templates are the same throughout.

## Every sphere furnishes a linearly fillable matching

Start with the native genus-\(g\) Heegaard map of the input sphere. Its surface and the two native sides together have a compatible triangulation with \(O(g)\) tetrahedra. Removing the edges of a dual tree from the cellular map on the surface gives a connected one-face map \(H\) with \(g+2\) vertices and \(3g+1\) edges. The removed edges can be put back using \(\exp(O(g))\) records. In the single face disk their endpoints occupy ordered corners and they form a noncrossing system of arcs there. Finite local marks and a root then recover the input table. These size and inverse estimates apply to generalized input face pairings. [Native Heegaard map](../sphere-surface-map-encoding.md) · [Ambient cost and inverse](audit-of-native-surfaces-and-separate-first-return-completions.md)

Take a spanning tree of \(H\). It has \(g+1\) edges. In its disk neighbourhood replace it by a single vertex with radial segments to its \(4g\) outside darts in their existing cyclic order. The resulting map is a bouquet of \(2g\) loops, with one face. This change is performed in the surface inside the original sphere. The two marked disk charts have the same perimeter with \(O(g)\) endpoints and total size \(O(g)\). Across a thickened disk, cone the boundary of the disk prism to interpolate the charts at linear cost. This can be done on each side of the modified surface. To invert the contraction, give a rooted plane tree with \(g+1\) edges and distribute the cyclically ordered outside darts among its \(2g+2\) corners. The tree choices and the weak compositions each number \(\exp(O(g))\), including the choice of starting corner. Together with the preceding disk data this bounds the number of input sphere tables per rooted bouquet. [Tree replacement in its physical disk](trivalent-one-face-universality-and-modular-subgroup-classes.md#replacing-a-tree-inside-its-actual-disk-neighbourhood)

Subdivide each loop once and cone the sole face in its parameter disk. This chart has one face-centre of colour 0, one bouquet vertex of colour 1, and \(2g\) midpoints of the third colour. Its \(8g\) triangles are cyclically numbered around the face-centre. The two radial adjacencies give the alternating cycle, and the third adjacency pairs the two occurrences of each original loop. With the face-dart numbering this is precisely the involution \(\sigma\) on \(4g\) positions. Reversing a dart along its edge and turning at its other end gives face successor, so the rotation at the single old vertex is \(\alpha\sigma\), a full cycle. Conversely this pair of permutations recovers the rooted bouquet. A disk-prism transition in the cut face gives this chart inside the sphere at \(O(g)\) cost, including faces with repeated boundary occurrences.

By midpoint subdivision of its \(23\) edges the ring is literally the suspension of this chart. Cut the native sphere at the realized chart, preserve both original sides, and insert the product represented by the truncated ring. On each boundary the chart induced by the truncated cells and the fan chart are related by a uniform subdivision or a bounded template collar per triangle. Indeed each triangle in either pole link comes from the corresponding original tetrahedron and has the same three neighbour identifications as the equatorial triangle. The collars match the **same** face-side identification on both ends. Inserting this product preserves the sphere and uses \(O(g)\) tetrahedra in total. This proves the first inequality. [Truncation, collars and polynomial recovery](the-surface-product-behind-permuted-common-book-pages.md)

For the second inequality choose one filling per numbered matching. In the output choose one ordered small tetrahedron in the fixed truncated template of the original ring root. The specified internal faces recover its entire template. Across each inherited facet the old colour-preserving map identifies the next template, and the rule never crosses a truncation face. Thus the entire rooted coloured ring is recovered. The unchanged connected three-colour residue then names every partner on the circle. There are at most \(24t\) flags in a sphere of size \(t\). This bound applies despite possible isomorphisms among filled spheres.

## What the two-edge-cut obstruction sees

Both this maximal-genus register and the two-full-cycle register below have \(\alpha\sigma\) a full cycle. Their raw four-colour graph is the union of **two edge-disjoint Hamiltonian cycles**. Use the first copy of \(B\) with \(A\) and its second copy with \(A\sigma\). Their two-step returns on black sites are respectively \(B^{-1}A=\alpha\) and \(B^{-1}A\sigma=\alpha\sigma\). Every nonempty proper shore therefore has at least four incident cut edges, counting parallel physical edges. In particular there is no two-terminal plug on these source graphs. The [plug obstruction in PR 12](pinched-cut-plugs-asymptotic-cut-density-and-nonplanar-bipartite-spheres.md) concerns the dual of a closed-manifold completion. The truncated product and its two caps have different duals, so the cut density in the Euler matching ensemble does not estimate their filling probability.

## An equivalent ball-tangle count and its probability scale

There is also a version requiring just one triangulated ball carrying the disjoint arcs of the matching, with their endpoints on a marked boundary circle in the prescribed order. Arbitrary knotting of the arcs is permitted. Let \(J_g(K)\) count the same numbered involutions realized in balls with at most \(Kg\) tetrahedra. From the native bouquet above take its vertex disk, thicken it to a ball in \(S^3\), and trim each loop to a proper arc in the exterior ball. The attachment sites occupy the circle in the cyclic order of the **vertex**. Numbering by vertex order instead of face order interchanges the one-vertex one-face map with its dual. This bijects the candidate matchings with themselves: face and vertex permutations are both full cycles and edge reversal is unchanged up to the new dart numbering. A root and orientation suffice to invert the change. The marked thickening and its complement use linear size because the bouquet is part of the linear-size surface chart. Conversely cap any tangle ball by the cone on its boundary and mark the old ball, rim and arcs by finite cell labels. The total volume is still \(O(Kg)\), and there are \(\exp(O(Kg))\) choices of the marks, including the starting site and direction. Thus for some absolute \(K_1,c_1\), and constants depending only on the displayed budget in the second inequality,
\[
 S_{g-1}\le e^{c_1g}J_g(K_1),\qquad
 J_g(K)\le e^{O(Kg)}\sum_{t\le O(Kg)}S_t .
\]
This count makes no requirement on the exterior of the strands. These are counting implications and do not assert that every single cheap tangle provides a cheap filling of its ring. [Relative tangle and maximal-genus core](relative-tangle-cost-of-a-maximal-genus-core.md)

There are exactly \((4g-1)!!/(2g+1)\) numbered candidates before any geometric condition. This follows from the maximal-genus term of the Harer–Zagier recurrence for orientable one-face maps: the lower-genus term is the only nonzero one at \(2g\) edges, and induction gives the displayed double factorial. The logarithm of the denominator population is \(2g\log g+O(g)\). Therefore the exponential sphere bound is equivalent to a probability estimate for a uniformly sampled candidate. At the single universal budget \(K_0\) it suffices that
\[
 \Pr\{\text{ring admits a sphere filling of size at most }K_0g\}
        \le \exp(-2g\log g+O(g)).
\]
A finite sphere rate would force this estimate at every fixed budget, and the same statements apply to the ball test with \(K_1\). A factor \(\exp(\Omega(g\log^*g))\) above the scale \(\exp(-2g\log g)\) along any unbounded sequence at any fixed budget would already give the proposed iterated-log gain. The subgroup version with trivalent vertex rotations uses the previously derived one-cusp modular class. [Exact candidate count and modular comparison](trivalent-one-face-universality-and-modular-subgroup-classes.md#number-of-unfiltered-classes)

## An injective alternative using two full cycles and ordinary permutations

There is a second choice of cycle types with an **injective** forward bound. It also removes the exponential cost of marking all strands when converting cheap two-bank permutations into spheres. Let \(P_k(t)\) count permutations of \(k\) letters realizable by \(k\) disjoint proper arcs in a triangulated ball of size at most \(t\), with two ordered boundary banks. The count forgets the internal knot types and counts each endpoint permutation once. The bank and arc charts are included in \(t\), as in the two-bank tangle construction. Every such permutation can be converted to a filled ring of size \(O(k+t)\) readable from one flag.

Name \(s=2k+1\) bands \(0,u_1,v_1,\ldots,u_k,v_k\). For \(\pi\in S_k\) put
\[
 a=(0,u_1,v_1,\ldots,u_k,v_k),\qquad
 b=(0,u_{\pi(1)},v_{\pi(1)},\ldots,u_{\pi(k)},v_{\pi(k)}).
\]
These are the two rotations at the poles of a ribbon graph with all \(s\) edges running from one pole to the other. The face successor in two half-steps is
\[
 ab=(0,v_{\pi(1)},\ldots,v_{\pi(k)},u_1,\ldots,u_k).
\]
It is a full cycle, so the map has one face and genus \(k\). Label its positions in this order starting at 0, making \(\alpha=ab\) the standard long cycle. In these coordinates take \(\sigma=b^{-1}\). Both \(\sigma\) and \(\alpha\sigma=a\) are full cycles. The rooted ring determines the two rotations \(a=\alpha\sigma\) and \(b=\sigma^{-1}\). Reading \(a\) from the root gives all band names, and then \(b\) gives \(\pi\). The equatorial chart is the one-face fan of this bipartite ribbon map: the two vertex rotations in the face-dart convention are \(\alpha\sigma\) and \(\sigma^{-1}\), whose product is the face successor. In particular \(s=2k+1\) is the least size in positions allowed by Euler's formula for any genus-\(k\) bipartite one-face map with at least one edge.

The [linear comparison with two-bank tangle cost](a-one-sided-linear-filling-for-permuted-two-band-handles.md#both-volume-comparisons) constructs a sphere with the registered surface of this very map for every realization of \(\pi\), at cost \(O(k+t)\). It allows arbitrary strand knotting. Make its one-face fan using the physical disk collar above, cut on that surface, and insert its actual truncated ring. This preserves the sphere at the same order of cost. Consequently, for an absolute \(C\) and \(U=\lceil C(k+t)\rceil\),
\[
                 P_k(t)\ \le\ 24U\sum_{j\le U}S_j .
\]
The conversion of each input tangle need only use a single chosen realization. Distinct numbered permutations cannot give the same flagged ring reading. This accounts for forgetting *all* the external tangle marks in the sphere output.

In the other direction the [two-bank encoder](free-permutation-tangles-with-three-crossings-per-strand.md) injects the unlabelled \(n\)-tetrahedron spheres into ordinary permutations on exactly \(k=29n+1\) letters with a tangle of size \(C_0 n\), for an absolute \(C_0\). The fixed extra pairs carry the face data. Composing with the two rotations is still injective. In particular, with \(A_k(t)\) counting just the specified pair-block rings with a sphere filling of at most \(t\) tetrahedra, for some absolute \(C_1\) one has
\[
           S_n\le P_{29n+1}(C_0n)\le A_{29n+1}(C_1n).
\]
Here the second inequality uses the construction on every qualifying permutation at that arity. For every \(k,t\), \(A_k(t)\le24t\sum_{j\le t}S_j\) by the root reading. This gives the global equivalence on rings with just one full cycle at each of their two equatorial vertices. Inside this sector the candidate population at arity \(k\) is exactly \(k!\), before imposing any filling budget.

Let \(v(\pi)\) denote the least tetrahedron count of any of these actual filled pair-block rings. For uniform \(\pi\in S_k\), \(A_k(t)=k!\Pr(v(\pi)\le t)\). In particular, a lower-tail estimate at one fixed \(K\) of
\[
  \Pr(v(\pi)\le Kk)\ \ge\ \exp(-k\log k+c k\log^*k)
\]
along an unbounded sequence, for any fixed \(c>0\), suffices for an iterated-log sphere lower bound. For the upper bound it suffices to bound this probability above by \(\exp(-k\log k+O(k))\) at the one budget from the injection and arities \(29n+1\). These conclusions follow from Stirling's formula and the two inequalities; no model of independent repair costs is used.

The [register verifier](verify_sphere_filling_matching_passports.py) reconstructs all 46,233 two-bank permutations through eight pairs from the actual four colour matchings. It also enumerates the maximal-genus involutions through genus three.
