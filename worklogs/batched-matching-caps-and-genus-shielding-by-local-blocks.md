# Filling a whole matching batch and the effect of a local genus-one block

In the direct station writer, one can postpone **all** fillings, install the matching edges for two tetrahedra each, and then fill a surface product. For two ordered banks, a block of genus one can absorb the genus contribution of an arbitrary permutation of the blocks. With \(k\) blocks and \(m\) pairs, this gives at least \(k!\) registered matchings of genus exactly \(k\). The arbitrary permutation remains present in the boundary chart of the product. A general sphere filling costs \(O(m+k\log(k+1))\). Below, the cost of the arbitrary permutation is reduced to that of a specific \(2k\)-chord chart, including both handlebodies.

## The crossed-lune phase is a surface product

Start with \(C_4*C_n\) as in the [direct writer](direct-station-pair-writes-through-the-spent-disk.md). Its four axial vertices are \(q,G,W,X\). Use the two shore tetrahedra on \(q,G,a,b\) for each fresh pair \(a,b\), pairing the opened gates compatibly with the ambient orientation. On a shared physical \(qG\) this is the ordinary lune. On distinct physical edges it is the orientable crossed lune. Keep all earlier gates in place.

The full chart has a reflection exchanging \(q,G\) and exchanging \(X,W\), fixing each station. On each gate triangle it reverses the face orientation and preserves the two shores separately, because it also reverses the ambient orientation. It therefore acts on each new tetrahedron by exchanging \(q,G\) and fixing \(a,b\). In every tetrahedron with \(q,G\) the fixed set is the triangle spanned by \(a,b\) and the midpoint of the physical \(qG\) edge. The half on the \(q\) side is exactly the cone on this triangle from \(q\). The same description holds on the other side with \(G\).

Outside these triangles the fixed surface consists of the disk coned from the midpoint \(x_0\) of \(WX\) over the original station circle. On the \(q\) side the untouched part is the join of that station circle with the interval \(q-X-x_0\). Straightening this interval replaces its two edges by \(q x_0\), relative to the two endpoint cones on the station circle. Thus this half is the cone on the full fixed surface \(\Sigma\). The other half is its reflection. The surface \(\Sigma\) is connected and oriented. Indeed the local change in each half is exactly the usual switch in an oriented ribbon surface: splitting an old \(qG\) direction divides one polygon face, and merging two directions attaches a handle. Equivalently the fixed triangles triangulate the orientable disk with one band per chord, with all face circles capped. **Truncating \(q,G\) gives \(\Sigma\times I\)**, including when their links were ordinary spheres. The input chart and the fixed surface each have \(O(n)\) cells for a matching on \(n\) stations. The straightening certifies the product and can be done in a separate collar if the old \(X,W\) and their registry must stay material.

Consequently any standard Heegaard filling on this fixed surface gives \(S^3\) and preserves the matching in the original station adjacencies. The two end charts have the same registration by the explicit reflection and straightenings. The existing [surface chart construction](../surface-map-heegaard-embedding-cost.md) gives \(O(n+g\log(g+1))\) tetrahedra for an end pair of genus \(g\), including the transition to the registered boundary.

## Comparison with the bouquet in the marked ball

In the [postponed archive construction](transporting-numerical-station-pairs-through-a-marked-ball.md#postponing-the-compressions), truncate the common singular point before the graph cap. The resulting occupied side \(H\) is a ball with \(m\) one-handles. In its boundary, a regular neighborhood \(R\) of the marked bouquet has one vertex disk and \(m\) bands. Its portion in each one-handle is one band running between the two feet. On the original ball boundary the remaining spokes form a star from the common point to the separate feet.

More precisely \((H,R)\) is a product handlebody \((R\times I,R\times\{0\})\), up to the corner collar along \(\partial R\). Cut \(H\) along one transverse co-core of each of the specified handles. Each co-core meets \(R\) in one cross-arc of its own band. The cut ambient space is a ball and \(R\) becomes a single disk \(D\) on its boundary. Its \(2m\) spot disks meet \(D\) in pairwise disjoint boundary intervals. Take a product ball \(D\times I\), identify the bottom with \(D\), and identify these spots with the vertical rectangles over the indicated intervals. Choose the maps on paired spot disks compatibly with their old gluing and with the old orientation of the bands. The closures of the unassigned parts of both boundary spheres are disks; their boundary maps extend over the disks and then over the balls. Gluing each pair of rectangles reconstitutes the product on the surface obtained by putting the bands back. This uses the actual separate one-pass handles and the star in the ball.

Attaching the graph-cap two-handles on the boundary of \(R\) now has a product description. Each vertical annulus \(\partial_i R\times I\) receives \(D_i^2\times I\). The result is \(\bar R\times I\), where \(\bar R\) is \(R\) with its cuffs capped. In the ball version one end has the exterior-front disk marked and the new link there is punctured. Coning the ordinary outside front closes that puncture. The spots and co-cores are constant-size in the separate packet supports. The two disks on the cut-open sphere can each change chart by coning the boundary of a disk-times-interval ball; the total boundary incidence is \(O(m)\). This gives a linear comparison collar with the product description. In particular, an economical Heegaard filling for the ribbon chart serves this archived route as well.

## Exactly where genus occurs in a two-bank permutation

Take source positions \(1,\dots,m\) followed by target positions \(1,\dots,m\) in cyclic order, matching \(i\) to \(\pi(i)\). Split the central vertex disk of the ribbon bouquet between the two banks and join the two new disks by a distinguished band \(0\). Its contraction recovers the old ribbon surface. The resulting ribbon graph consists of two disks joined by \(m+1\) bands. The rotations at the disks in band names are
\[
 A=(0,1,\dots,m),\qquad B=(0,\pi^{-1}(1),\dots,\pi^{-1}(m)).
\]
Every face goes from one bank to the other and back. Taking these steps in pairs gives the cycles of \(AB\) on one bank. Euler's formula therefore gives
\[
 2g=m+1-\#\operatorname{cycles}(AB).
\]
In particular at most \(4g\) letters satisfy \(B(i)\ne A^{-1}(i)\): a cycle of length \(j\ge2\) uses at most \(2(j-1)\) moved letters. The target order is assembled from at most \(4g\) reverse intervals of the original cyclic order when \(g>0\). Selecting the break locations costs at most \(O(m)\) bits. The potentially larger information is their actual reordering.

Alternatively let \(E(\pi)\) have zero diagonal and off-diagonal entry 1 when the two chords interleave, namely when their source and target orders agree. The bands generate \(H_1\) of the once-vertex ribbon surface before its cuffs are capped. Their intersections are precisely this binary form, whose rank is \(2g\).

When \(g=1\), quotient by its radical and give each chord its vector in the two-dimensional binary symplectic space. Two different nonzero vectors have product 1, two equal vectors or a zero vector give 0. Ignoring zeros, every class is a decreasing run, and two different classes occur in the same order in source and target. A letter from a second class between two occurrences of the first would force the first pair to increase by transitivity. Thus there are two or three nonempty consecutive decreasing runs, in increasing block order. A zero class compares decreasingly with every other position. If such a position lay between nonzero positions it would split the graph of nonzero interleavings into disconnected components, whereas the complete multipartite graph on the nonzero classes is connected. Therefore zero positions form a decreasing prefix of largest values and a decreasing suffix of smallest values. Conversely each of the resulting shapes has rank two. For an ordered bank of length \(m\) the exact number is
\[
 \binom{m+1}{3}+\binom{m+1}{4}=\binom{m+2}{4}.
\]
In particular independent genus-one choices on fixed consecutive blocks cost and encode at most \(O(m)\) in total. Permuting their block order is a different operation.

## Genus under arbitrary block substitution

Suppose that the matchings between the blocks form a permutation \(\sigma\), and the \(i\)th complete block carries the internal permutation \(\tau_i\). Write \(E_i=E(\tau_i)\) and let \(\ell_i\) be the all-ones functional on the binary space of this block. Put
\[
 I=\{i:\ell_i\text{ is nonzero on }\ker E_i\}.
\]
Then the exact total rank is
\[
 2g_{\rm total}=\sum_i\operatorname{rank}E_i+
        \operatorname{rank} E(\sigma)[I,I].
\]
Indeed the cross-block form between different blocks is
\(E(\sigma)_{ij}\ell_i\ell_j\). Split each block into its radical and a symplectic complement \(S_i\). In \(S_i\), let \(y_i\) represent the restriction of \(\ell_i\) under \(E_i\). All \(\ell_j(y_i)\) vanish, including \(j=i\) by alternation. The full form on \(\bigoplus S_i\) stays nondegenerate: a vector in its kernel must be a combination of the \(y_i\), hence has all functionals zero and must already vanish under the direct-sum symplectic form. For a radical vector \(v\), add \(\sum_i(E(\sigma)\ell(v))_i y_i\) to make it orthogonal to this symplectic summand. On the corrected radicals the induced form is unchanged from \(\ell(v)^{\mathsf T} E(\sigma)\ell(w)\), since the added \(y_i\) are mutually orthogonal and annihilate every \(\ell_j\). The image of the radicals under \(\ell\) is exactly the coordinate subspace on \(I\). This proves the formula.

For a genus-one block, \(i\notin I\) exactly when the local order consists of **two** nonempty decreasing runs in increasing block order, with no zero prefix or suffix. In fact a functional with value 1 on all chord vectors can exist on their binary symplectic quotient precisely when no chord vector is zero and at most two distinct nonzero types occur: the third nonzero vector is the sum of the first two. Thus arbitrary interleavings of these complete blocks add no genus beyond their individual handles. With \(k\) blocks of prescribed sizes \(s_i\ge2\), each internal split can be chosen in \(s_i-1\) ways. Their order on the opposite bank can be any permutation. Distinct choices give distinct registered matchings, recoverable from the prescribed source block lengths and the contiguous target intervals. This gives
\[
 k!\prod_{i=1}^k(s_i-1)
\]
matchings at genus precisely \(k\).

The group lengths can be varied without marks. In a block supported on target values beginning at \(L\), with first run of length \(h\), its first value is \(L+h-1\) and its last is \(L+h\). If a reverse run continued across a source block boundary, the two distinct target blocks would have equal interior cut values \(L+h\). This is impossible because their target intervals are disjoint. At the internal block split the values strictly increase. Thus the \(2k\) maximal runs of successive decrement by one recover the groups by pairing consecutive runs from the known start. Summing over the positive lengths of these \(2k\) runs gives exactly \(k!\binom{m-1}{2k-1}\) distinct always-genus-\(k\) matchings of this form.

## Spatial price of the remaining permutation

In this last family replace each decreasing run by one representative chord. Each discarded chord is a parallel copy of that representative. On the ribbon surface the parallel copies in a run bound successive face bigons and end at consecutive feet on each bank in reverse order. Going from the reduced chart to the complete chart inserts the extra parallel strips and their bigon fillings in the neighborhoods of the representative edges and their endpoint intervals. All changes take place in these strip and disk charts, with a total of \(O(m)\) boundary incidences. Compatible collars between the old and new charts can be triangulated in \(O(m)\) tetrahedra: retain the ordered sides of every strip and disk, install the marked ports along the side collars, then cone the boundary of each chart-times-interval ball. The same construction in reverse contracts the extra parallel strips at that cost. It applies independently on both registered ends of the product, with the same identifications inherited from the ribbon projection.

Consequently if \(t(\sigma)\) is the least size of a sphere completing the *two-chord-per-block* product chart for this block permutation, the optimum for the expanded chart is comparable to \(m+t(\sigma)\) by absolute constants. Both original end handlebodies can be retained in this comparison. The \(k!\) choices remain on the \(2k\) representative chords even for unequal and arbitrarily long blocks. Their general cost is \(O(k\log(k+1))\) above the linear ambient budget; shaving that term on a rich family would give the desired gain. The run-length freedoms themselves contribute only \(O(m)\) bits. The protected rank of local handles does not certify a complementary disk system of sublogarithmic cost per block.

[The verifier](verify_two_bank_batched_genus.py) constructs every raw two-bank phase through five pairs and compares both physical cusp links and the number of \(qG\) edges with the dipole formula. It checks the sphere and torus-product cases by recognition and verifies the genus-one count through eight pairs. It separately checks the block rank formula over all two- and three-block substitutions with local lengths at most three.
