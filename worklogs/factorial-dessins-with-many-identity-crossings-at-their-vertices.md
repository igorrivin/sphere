# Factorial families of dessins with repeated identity values in a handlebody

There are rooted one-face, two-vertex dessins of genus \(g\) with \(g!\) different orders and a linear-size first handlebody. In the second family below, the white vertex has \(g+1\) separately accessible sites with identity path values. The black vertex has another \(g+1\) such sites. The two lists meet at their root. We compute the words at every site and the three actual cyclic orders. These results provide one side of a filling.

## Surface and word conventions

Use \(H=2g+1\) sites and permutations composed from right to left. The signed triangles \(+u,-v\) share their \(BW,BF,WF\) edges when \(v=Pu,u,T^{-1}u\), respectively. Here \(F\) denotes the face vertex. The cycles of \(P,K=(TP)^{-1},T\) give the positive site orders at black, white and face vertices, up to the stated direction convention. In particular the original face polygon has paired slots in order \(T^{-1}\), with minus followed by plus at each position.

Write \(A\) for the first chart, joining minus position \(z\) to plus position \(Az\) by disjoint chords in that polygon. Its curves have the cycles of \(R=AP\) as words in the positive \(BW\)-crossings \(p_u\). Both constructions use an involution \(R\) with one fixed point. The first filling imposes \(p_{Ru}=p_u^{-1}\) and kills its fixed letter. Indeed the \(g+1\) disjoint curve classes have supports partitioning the \(H\) dual edges and the unique old abelian relation is the sum of those edges. Omitting any one gives \(g\) homologically independent disjoint circles, with connected planar cut surface. The remaining circle bounds a disk in the same handlebody. The quotient is a free group of rank \(g\). Equivalently, eliminating the \(R\) pairs leaves \(g\) generators; the black and white cyclic words cancel in the explicit orders below. The separate original-face disk mesh costs \(O(g)\). [Disk and mesh conventions](separate-disk-fillings-of-one-face-maps.md)

Put \(U=RK=AT^{-1}\). The white and black paths to the positive triangles carry values \(t_u,a_u\), computed in the face-based \(p\)-coordinates by
\[
 t_{Ku}=t_u p_{Ku}^{-1},\qquad a_{Pu}=a_u p_u .
\]
A path between two positive spokes \(u,v\) through a single white disk has word \(t_u^{-1}t_v\) in the face convention, and through the black disk its word is \(a_u^{-1}a_v\). Thus an oriented strip from white to black through triangle \(+u\), using these choices of base paths, has value \(b_u=t_u a_u^{-1}\). The strips to the face through \(+u\) have values \(t_u,a_u\). All three disks may be taken as disjoint regular neighbourhoods of their vertex and disjoint designated spokes inside the parameter triangles. Distinct parallel mouths cost a constant number of cells per mouth. [Gauge calculation for the three bases](free-bases-at-the-three-vertices-of-a-reflected-dessin.md)

## A hub and an arbitrary Hamilton path

Use sites \(h_0,\ldots,h_g,\ell_1,\ldots,\ell_g\). Put \(U=(h_0\,h_1\,\cdots\,h_g)\). Let \(A\) exchange \(h_i,\ell_i\) for \(i>0\) and fix \(h_0\). Choose any order \(j_0=0,j_1,\ldots,j_{g-1},j_g=g\) of all hub indices. Let \(R\) exchange \(h_{j_{r-1}},\ell_{j_r}\) for \(1\le r\le g\) and fix \(h_g\). Define
\[
                  T=U^{-1}A,\qquad P=A^{-1}R,\qquad K=RU .
\]
These satisfy \(K=(TP)^{-1}\). The face and black orders beginning at \(h_0\) are
\[
\begin{split}
 T&=(h_0,h_g,\ell_g,h_{g-1},\ell_{g-1},\ldots,h_1,\ell_1),\\
 P&=(h_0,h_{j_1},\ldots,h_{j_g},\ell_{j_g},\ell_{j_{g-1}},\ldots,\ell_{j_1}).
\end{split}
\]
The white order visits the hubs in \(U\) order. Immediately before each hub \(h\ne h_g\) it visits its unique \(R\)-mate and returns directly from that leaf to \(h\). All three orders are full. Every \(A\)-pair is consecutive on the face cycle, so the corresponding minus-plus matching is noncrossing.

Normalize \(t_{h_0}=a_{h_0}=1\), and write \(q_i=p_{\ell_i}\). The recurrences give
\[
 t_{h_i}=1,\qquad t_{\ell_i}=q_i^{-1},\qquad
 a_{h_{j_r}}=q_{j_1}^{-1}\cdots q_{j_r}^{-1},
 \qquad a_{\ell_i}=a_{h_i}.
\]
For the white calculation, each two-step detour multiplies by two inverse letters. For the black calculation, the forward hub path multiplies successively by its \(R\)-letters. The reverse leaf path cancels them. In particular \(t_{\ell_{j_r}}=a_{h_{j_{r-1}}}^{-1}a_{h_{j_r}}\). These are \(g+1\) different physical white sites with identity potential and \(g\) independently readable neighbouring differences in the black order. The face order with root \(h_0\) determines all hub and leaf names. The black order then gives the original \((g-1)!\) choices.

## Independent hub orders at black and white

Use sites \(0,x_1,\ldots,x_g,y_1,\ldots,y_g\). For any \(\pi\in S_g\) set
\[
 U=(0,x_1,\ldots,x_g),\quad A=(0,y_{\pi(1)},\ldots,y_{\pi(g)}),
 \quad R=\prod_{i=1}^g(x_i\,y_i),
 \quad T=U^{-1}A,\quad P=A^{-1}R,\quad K=RU .
\]
The three cycles are exactly
\[
\begin{split}
 T&=(0,y_{\pi(1)},\ldots,y_{\pi(g)},x_g,\ldots,x_1),\\
 P&=(0,y_{\pi(g)},x_{\pi(g)},\ldots,y_{\pi(1)},x_{\pi(1)}),\\
 K&=(0,y_1,x_1,\ldots,y_g,x_g).
\end{split}
\]
The \(A\)-cycle is in \(T\) order on its consecutive block. In the face slot order \(T^{-1}\), each minus in the block joins the preceding plus in that block. Singleton sites use their adjacent own slots. These chords are disjoint, including the one wrapping across the singleton packet. Thus this also gives the prescribed first handlebody. The rooted dessin recovers the full permutation from \(T,P\) alone. Read the \(x_i\) from the final \(g\) entries of \(T\), use \(K\) to identify the \(y_i\) immediately preceding them, and read the initial packet of \(T\).

Write \(q_i=p_{x_i}\) and normalize both vertex potentials to \(1\) at \(0\). The complete table is

| Site | \(t\) at white | \(a\) at black | \(b=t a^{-1}\) on the white-to-black strip |
| --- | --- | --- | --- |
| \(0\) | \(1\) | \(1\) | \(1\) |
| \(x_i\) | \(1\) | \(q_i^{-1}\) | \(q_i\) |
| \(y_i\) | \(q_i\) | \(1\) | \(q_i\) |

The white path goes from \(y_i\) to \(x_i\) through the \(q_i^{-1}\) step after first taking the \(q_i\) step into \(y_i\). At black the order \(y_i,x_i\) instead multiplies by \(p_{y_i}=q_i^{-1}\) upon leaving \(y_i\), and multiplies by \(q_i\) upon leaving \(x_i\). These computations hold as free words. Forgetting the root allows at most \(H\) readings on a dessin with vertex roles and orientation retained.

For example, a proposed second attaching loop can use a white-to-black strip at \(x_i\), a black-to-face strip at any \(y_j\), and a face-to-white strip at any \(x_k\). With connecting arcs in the three vertex disks its word is exactly \(q_i\). Taking one such loop per \(i\) would kill the free group if all its arcs could be placed disjointly. Using \(j=k=i\) gives adjacent pairs in the black and white orders; the remaining pairs \(x_i,y_i\) join the two face packets in the order prescribed by \(\pi\). A simultaneous noncrossing placement of those particular pairs requires opposite boundary orders. The freedom to choose \(j,k\) changes this placement problem. No placement for the full factorial stock is asserted here.

## Geometrically dual loops for all inputs in the second family

Use the first handlebody's complete system of disks with boundaries \(\alpha_i\) indexed by the transpositions \((x_i,y_i)\). Each of these curves crosses two primal edges. In the face chart it uses the small chord from the minus slot of \(x_i\) to its own plus slot around a black corner, and the small chord from the minus slot of \(A^{-1}y_i\) to the plus slot of \(y_i\) around a white corner. Indeed \(A^{-1}y_i\) and \(y_i\) are consecutive on \(T\), also when the former is \(0\). The one long chord, from the minus slot of \(y_{\pi(g)}\) to the plus slot of \(0\), belongs to the omitted singleton.

Take the two radial edges \(BF\) at \(x_i,y_i\) and round their ends to make a loop \(\beta_i\). At \(B\) the two sites are consecutive. Choose the corner chords in thin collars of their corners and keep the interior of each radial edge away from the primal-edge crossings. On the way from the black corner at \(x_i\) to the face centre, the radial edge crosses its little chord exactly once. The radial edge at \(y_i\) meets no black-corner chord and neither radial edge meets the little white-corner chords. Rounding very close to \(B\) and \(F\) adds no intersections. Consequently \(|\beta_i\cap\alpha_j|=\delta_{ij}\) geometrically for each individual representative. This is stronger than a calculation in abelianization. The black-end roundings can be taken disjoint for all \(i\); the face-centre roundings need not be disjoint.

There is a sphere filling whenever a triangulated face ball supplies the required simultaneous arcs, with no condition on their knotting. To see this, double the first handlebody and place the \(\beta_i\) on the second side in a boundary collar. Near \(F\) reserve a small disk times an interval disjoint from all meridian boundaries. Outside it the radial strips and the black-end roundings are already disjoint and have linear total size. Inside use the supplied proper arcs to join the two prescribed ends of each loop. Each resulting knot intersects only its own doubled meridian sphere, exactly once: use parallel meridian collars away from this ball. These spheres are a full belt system for the double. Cutting and capping the belts gives a sphere with paired marked balls. Each cut knot is an arc joining its own pair and missing every other pair. A small regular neighbourhood of each pair of balls and its joining arc is a ball, and the neighbourhoods are disjoint. After the belt pairs are restored, longitude surgery on each knot replaces its own punctured \(S^1\times S^2\) piece by a ball. This gives \(S^3\) while keeping the rooted dessin in the first handlebody. The tetrahedron count is \(O(g+t)\) for a supplied registered ball of size \(t\), by using disjoint collars and any short framing. [Belt cancellation and filling cost for arbitrary tangles](a-single-puncture-braid-for-all-matching-band-cancellations.md)

The [permutation and free-word verifier](verify_factorial_dessin_identity_sites.py) checks both families, their literal alternating-slot noncrossing charts, every vertex word, and injectivity of the rooted face and black orders after renumbering the face.
