# Three free bases in one reflected-dessin handlebody

Let \(H=2G+1\), \(T(u)=u+1\) on \(\mathbb Z/H\), \(S(u)=-u\) and \(U=TS\). Suppose \(R\) is an involution with one fixed point and both \(P=SR\) and \(TP\) are full cycles. Write \(K=(TP)^{-1}\). The three vertices of the triangular decomposition are the black and white dessin vertices \(B,W\) and its face centre \(F\). Fill one side of its surface with the handlebody specified by the \(R\)-curves. Each of the three edge types then gives a free basis by taking one positive crossing from each transposed pair. The pairing involutions are \(R,S,U\), respectively, on crossings of \(BW,BF,WF\). In particular the last two pairings are independent of the input \(R\). [Original surface and first handlebody](longitudinal-surgery-on-short-elevations-in-the-two-window-covers.md#two-handlebodies-give-one-homeomorphism-type-at-the-smaller-rank)

## The crossing words

Name the two sets of small triangles \(+u\) and \(-z\). The three positive crossings and their words in the first handlebody are initially

| Edge crossed | Passage | Word based through the \(F\)-disk |
|---|---|---|
| \(BW\) | \(+u\) to \(-Pu\) | \(p_u\) |
| \(BF\) | \(+u\) to \(-u\) | \(1\) |
| \(WF\) | \(+u\) to \(-T^{-1}u\) | \(1\) |

Here \(p_{Ru}=p_u^{-1}\), the fixed letter is trivial, and one letter per remaining pair freely generates the group. To base loops through a different disk, take paths from a common point of that disk to every small triangle. A crossing with old word \(w\) then has based word \(a w b^{-1}\), where \(a,b\) are the old words along the two new paths. The disk is a parameter disk of the one-face radial graph, so these paths can be chosen before the side identifications.

At \(W\) the cyclic sequence is \(+u,-T^{-1}u,+Ku\). Assign \(t_u\) to the first two triangles, with

\[
 t_{Ku}=t_u p_{Ku}^{-1}.
\]

Normalize \(t\) to \(1\) at the fixed site of \(U\). Since \(U=RK\), it reverses \(K\). If \(t_{Uu}=t_u\), then \(t_{UKu}=t_{K^{-1}Uu}=t_{Uu}p_{Uu}=t_u p_{Ku}^{-1}\). Thus \(t_{Uu}=t_u\) throughout the cycle. The \(K\)-cycle on sites modulo its reflection \(U\) is a path after removing its one folded edge. The folded edge has the fixed \(R\)-letter and contributes the identity. The \(G\) other edge orbits carry the original \(G\) free generators with a choice of sign. Consequently the \(G\) site potentials away from the root orbit form a free basis. On a rooted path the successive products of independent edge letters are independent generators, since each edge letter is recovered from its two successive products.

The \(BF\)-crossing therefore gives the based word

\[
 y_u=t_u t_{Tu}^{-1}.
\]

The same \(U\) reverses \(T\), so the \(T\)-cycle on these same site orbits is another path with one folded edge. Its oriented edge differences are the \(y_u\), paired by \(S\) since \(UT=S\). In particular \(y_0=1\), \(y_{Su}=y_u^{-1}\), and one \(y\) from every transposed pair freely generates. Indeed the endpoint potentials can be recovered from \(t_{Tu}=y_u^{-1}t_u\) along this second path.

At \(B\) the sequence is \(+u,-Pu,+Pu\). The analogous potentials \(a_u\) satisfy \(a_{Pu}=a_u p_u\), with the fixed site of \(S\) normalized to \(1\). Now \(S=PR\) reverses \(P\) and \(a_{Su}=a_u\), as follows by advancing one step on \(P\) from the fixed site of \(S\) and using \(P^{-1}S=R\). This time the \(WF\)-crossing reads

\[
 z_u=a_u a_{T^{-1}u}^{-1}.
\]

Folding first the \(P\)-cycle and then the \(T^{-1}\)-cycle by the common reflection \(S\) proves that \(z_{Uu}=z_u^{-1}\), the \(U\)-fixed letter is trivial, and one \(z\) per transposed pair forms a free basis. Both changes of basis are nonabelian identities. The functions \(u\mapsto t_u,a_u\) retain dependence on \(R\).

## A sphere test in the white disk

Choose a permutation \(L\). Pair the white-disk boundary occurrences \(-v\) and \(+Lv\) by chords. In the displayed cyclic station order the minus occurrence is at \(Tv\), so noncrossing means that the chords from the minus slot at \(w\) to the plus slot at \(Dw\), with \(D=LT^{-1}\), are disjoint. This specifies the orientation even for a cycle of length greater than two. Closing the chords by the \(BF\)-edge crossings gives the cycles of \(L\) with words equal to the forward cyclic products of the corresponding \(y_u\).

Assume \(c(L)=G+1\). These disjoint curves have just their one total homological relation on the surface. Their positive supports partition the \(H\) dual edges of the radial dessin, and the two dual polygons abelianize to the full edge sum and its negative. Any \(G\) curves therefore cut the surface to a connected planar surface. They give the second handlebody and the omitted curve bounds a disk there as well. All the marks and both families have linear cost, since their chords live in their respective parameter disks and the two sides are meshed separately. [Mesh construction](separate-disk-fillings-of-one-face-maps.md)

Build a bipartite multigraph with the \(S\)-orbits on the left, the \(L\)-cycles on the right and one edge per site. It has \(H+1\) vertices and \(H\) edges. The two sets of relations in the \(y\)-generators give its oriented incidence matrix after negating the right rows and abelianizing. Thus the first Betti number is the number of its components minus one. If it is connected it is a tree, and a leaf relator kills its only letter also in the free group. Removing leaves proves that the whole group is trivial, giving \(S^3\). In this tree case \(LS=DU\) is a full cycle. Thickening the tree with rotations \(L,S\) gives one boundary component for any cyclic orders.

There are at most exponentially many original labelled inputs with such a one-pass sphere certificate. Number sites first by their order along \(K\). The reflection \(U\) then has at most \(H\) possibilities and \(D\) has at most \(\mathrm{Cat}_H\) possibilities from the noncrossing chords. These fix the long cycle \(\nu=DU\). The unknown \(S\) has \(G\) transpositions and \(c(\nu S)=c(L)=G+1\). Each transposition must split a cycle, starting at \(\nu\). Two transpositions with interleaved endpoints on \(\nu\) would force a join if performed first and second. Since the transpositions commute, no two can interleave. There are at most \(H\,\mathrm{Cat}_G\) possibilities for \(S\), counting its fixed site. Finally \(T=US\) determines the original numbering up to its origin, and \(P=T^{-1}K^{-1}\) is forced. This gives the explicit upper bound \(H^3\mathrm{Cat}_H\mathrm{Cat}_G\) on the number passing this test. A filling using both radial edge types in the same second system would involve the change between the \(y\) and \(z\) bases, which this count does not address.

The [word verifier](verify_reflected_dessin_radial_bases.py) works in free groups on signed letters, checks the two changes in both directions, and checks the alternating white-slot order for the one-pass test.
