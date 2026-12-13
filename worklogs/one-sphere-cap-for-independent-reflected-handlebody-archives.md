# One sphere cap for independent reflected handlebody archives

For \(h,k\ge1\), put \(M_h=\lceil (2h-1)!!/h!\rceil\). There are at least \(M_h^k\) different unmarked triangulations of \(S^3\) of size at most

\[
                   C\bigl(kh+h\log(2+h)\bigr)
\]

for an absolute \(C\). Each sphere retains an ordered list of \(k\) independently chosen rooted dessins on \(2h+1\) edges. One closed filling serves the whole list. The logarithm of the largest possible one-block inventory for the common spine used here is between \(h\log 2-O(\log(2+h))\) and \(h\log 2\).

## A common end for many distinct inputs

Use the degree-one reflected handlebody \(W\) on \(2h+1\) sites. Write \(r\) for its near-perfect involution and \(f\) for its fixed site. The cycles \(P=Sr\) and \(K=(TP)^{-1}\) are full and are reversed by \(r\). Starting at \(f\), write the \(P\)-cycle as

\[
                 (f,a_1,\ldots,a_h,ra_h,\ldots,ra_1).
\]

Take the dual rose on the \(h\) sites \(ra_i\) at one end of the surface product supplied by \(W\). At the other end, denoted \(E\), the complementary primal graph has two vertex disks joined by the bands at the \(h+1\) physical edges \(Pf,Pa_1,\ldots,Pa_h\). The band \(Pf\) marks the origin and joins the two disks as a spanning tree. At the two vertex disks the cyclic orders pulled back to the site labels are \(P\) and \(K\). The full original dessin, including its numerical root, can be marked on a parallel surface inside \(W\) before any products are joined. [Product with the two specified ends and their side annuli](relative-products-from-transversals-in-the-reflected-handlebody.md) · [Vertex orders of the retained spokes](completing-the-two-window-matchings-in-a-three-sphere.md#computing-the-two-endpoint-orders-without-constructing-any-disks-in-the-handlebody)

Starting immediately after \(f\), the black order of the retained bands is \(a_1,\ldots,a_h\). Their white order therefore specifies one permutation \(\lambda\) of these \(h\) names. Oriented vertex disks and untwisted rectangular bands in the specified cyclic orders determine the rooted ribbon surface \(E\); there are at most \(h!\) such charts. We use an actual common triangulation for each chart. Each band is a rectangle with the same bounded mesh. On its two vertex disks use a fan with the marked attaching intervals in their cyclic orders. Extra flags in an input mesh can be removed from the end by attaching a collar. In each disk or rectangle the two end meshes and their matching side intervals bound a ball, whose boundary can be coned. The sum of the sizes of these pieces and collars is \(O(h)\). The whole interior dessin remains marked.

There are at least \((2h-1)!!\) admissible numbered involutions \(r\). The count chooses their augmented perfect matchings while avoiding premature alternating cycles with either of the two fixed matchings. [Full-cycle matching count](longitudinal-surgery-on-short-elevations-in-the-two-window-covers.md#the-fixed-knot-and-the-original-chart) Hence some fixed \(\lambda\) occurs for at least \(M_h\) inputs. Let \(A_h\) be the largest such inventory. There is also the upper bound

\[
                 \frac{(2h-1)!!}{h!}\ \le\ A_h\ \le\ 2^h.
\]

To see the upper estimate, start the complete \(K\)-cycle at \(f\). Its first \(h\) sites contain precisely one site from each \(r\)-pair, followed by their partners in reverse order. If \(m\) of the retained sites appear in the first half, those sites are the first \(m\) entries of \(\lambda\). The remaining retained sites occur in its second half. We recover the first half by shuffling the first \(m\) entries of \(\lambda\) with the \(r\)-partners of its last \(h-m\) entries taken in reverse. There are at most \(\binom hm\) possibilities. Each gives the literal \(P,K,r\) on the abstract sites \(f,a_i,ra_i\). Then \(T=K^{-1}P^{-1}\), and the \(S=Pr\)-fixed site is numerical zero. Successive powers of \(T\) give all original numerical labels. Summing over \(m\) proves the upper estimate. The lower estimate equals \(2^{-h}\binom{2h}{h}\).

## Independent products and one closing tangle

Fix a common \(E\) attaining \(A_h\). For any input in that inventory, use its product \(W\) from \(E\) to its dual-rose end, followed by another copy with the two ends reversed. Glue the rose ends by their literal identity. The resulting double is a product from \(E\) back to \(E\) with identity end registration. Choose a product parameterization of the first \(W\) equal to the identity at \(E\), and use its reverse for the second copy. The induced boundary-circle identifications and any side-annulus twisting also cancel. Only the physical end charts are glued. The construction does not need an effective triangulation of the abstract parameterization.

Concatenate \(k\) independently chosen doubles at the common \(E\)-end charts. The result is a genus-\(h\) handlebody with the boundary parameterization of \(E\times I\), at size \(O(kh)\). This glues through the horizontal surfaces that carry the fundamental group. Gluing the original spotted-sphere banks instead gives a free product of the handlebody groups because the peripheral circles on those banks bound meridian disks.

To close the product, take the \(h\) co-core arcs \(b_i\) of the bands \(Pa_i\) in \(E\). Cutting on them leaves the two vertex disks joined by the fixed band, hence a disk. Thus \(\partial(b_i\times I)\) bound a complete disk system for the abstract \(E\times I\). On the actual chain their end arcs are the fixed co-cores on the two outside copies of \(E\). Transport their endpoints through the side annuli of the chain. For clarity one can install the cap first on a fixed \(O(h)\)-size reference product, then attach its boundary to the chain: each boundary-circle annulus in a double has a seam from the forward half followed by its identical reverse, so the seam has zero total winding. Fix one seam on each circle annulus, cut there, and use the disk-prism collars between the cap and chain charts. This matches the entire marked annuli at cost linear in their total end sizes, including all co-core endpoint marks on the cap. It avoids drawing \(h\) separate long tracks through every stage. [Doubled seams and relative chart registration](relative-products-from-transversals-in-the-reflected-handlebody.md)

Cut the reference product boundary on the short complete system and cap by paired disks. Its chart has \(O(h)\) triangles. A single relative tangle ball connects the \(h\) pairs at cost \(O(h\log(2+h))\). Glue its arc exterior by taking every tube waist to the specified meridian. The complementary ball with the arc tubes is a handlebody with exactly those co-cores, so the filled chain is \(S^3\). [Relative pairing ball](euler-pattern-pruning-by-unmarked-ball-replacements.md#a-relative-pairing-ball) · [Sphere identification](completing-the-two-window-matchings-in-a-three-sphere.md#the-cap-uses-only-the-paired-disks)

Mark the product region, its separating surfaces, the starting end, and the rooted dessin in each forward piece using a fixed finite palette. The components of the marked region cut at the seams form a path from the marked starting end. Reading alternate pieces in this order recovers the \(k\) labelled inputs, including repeated ones. The cap is outside this region. A recoverable finite-palette subdivision converts these charts to unmarked triangulations at a universal constant-factor cost. Thus separate input lists give separate unmarked spheres, establishing the stated count. [Encoding finite marks at linear cost](recovering-a-rooted-dessin-from-one-fibre-filling.md#retaining-a-finite-marking-at-linear-cost)

Forgetting the dipole has two different quantitative effects. In a fixed triangulated end of \(O(h)\) triangles, recording a present dipole as a marked subcomplex and recording its root costs \(O(h)\) bits. Hence a fixed literal mesh, with the dipole flags erased, still has at most \(\exp(O(h))\) possible inputs by the fibre bound above. If one remembers only the homeomorphism type of the end, its Euler characteristic is \(1-h\) and its boundary is nonempty, leaving at most \(h+1\) possible oriented surface types. Some type therefore occurs for at least \((2h-1)!!/(h+1)\) inputs. Turning this second inventory into independent stages requires actual collars between their different end triangulations. The common dipole supplies those collars for the first inventory.

## Varying the common end retains the factorial initial choice

Let \(m_\lambda\) count the admissible numbered inputs with outgoing order \(\lambda\). The bound \(C(kh+h\log(2+h))\) is uniform in \(\lambda\). Build all lists having a common end, allowing the end itself to vary from list to list. Their sphere triangulations distinguish at least
\[
        \sum_{\lambda\in S_h}m_\lambda^k
        \ \ge\ \frac{\bigl(\sum_\lambda m_\lambda\bigr)^k}{(h!)^{k-1}}
        \ \ge\ (2h-1)!!\left(\frac{\binom{2h}{h}}{2^h}\right)^{k-1}
\]
inputs. The first inequality is the power-mean inequality, including the zero fibres. The first recovered dessin already determines its outgoing order, so lists using different caps do not collide. In logarithmic terms this retains \(h\log h-O(h)\) from the initial choice and at least \(h\log 2-O(\log(2+h))\) for each additional independent stage. The factorial term is paid for by the one general cap; it is not multiplied at each stage.

## An explicit common end with linear cap cost

Take the identity white list \(\lambda=(1,\ldots,h)\). Its exact numbered inventory is

\[
                J_h=\frac{2^{h+1}+(-1)^h}{3}.
\]

Write \(b_i=ra_i\). The \(P\)-cycle is fixed as above. For an identity white list, the first half of \(K\) after \(f\) must be a shuffle of \(a_1,\ldots,a_m\) and \(b_h,\ldots,b_{m+1}\) for some \(m\). Thus the \(2^h\) candidates have a simple parametrization. Keep the interval of unused pair indices. Each step \(L\) removes its leftmost index \(i\) and appends \(a_i\) to the first half; each step \(R\) removes its rightmost index \(j\) and appends \(b_j\). If the resulting list is \(c_1,\ldots,c_h\), set

\[
                  K=(f,c_1,\ldots,c_h,rc_h,\ldots,rc_1).
\]

It remains to check connectedness of the alternating graph of \(S=Pr\) and \(U=rK\), which is equivalent to fullness of \(T=US\). The \(S\)-edges are \(f a_1\) and \(b_i a_{i+1}\) for \(i<h\), with \(b_h\) fixed. The \(U\)-edges are \(f\,r c_1\) and \(c_i\,r c_{i+1}\) for \(i<h\), with \(c_h\) fixed.

At each intermediate step erase the as-yet unprocessed interval and keep four open ends on the processed part. They are the original \(S\)-fixed end \(E\), the endpoint \(C\) waiting for its next \(U\)-edge, and the two \(S\)-leads \(l,r_0\) into the left and right extremes of the interval. Initially \(C\) is at \(f\), paired along the processed part with \(l\) by the \(S\)-lead towards \(a_1\). The right lead \(r_0\) is paired with \(E\), since its outer endpoint represents the fixed site \(b_h\). This convention allows a path of zero length between two ends.

At a left pop at index \(i\), the old left lead runs to \(a_i\), the new \(C\). The old \(C\) runs by its new \(U\)-edge to \(b_i\), whose \(S\)-edge gives the next left lead. Therefore the names \(C,l\) are exchanged and \(E,r_0\) are preserved. At a right pop at \(j\), the old right lead runs to \(b_j\), the new \(C\), while the old \(C\) runs to \(a_j\) and out the next right lead. This exchanges \(C,r_0\). Both rules only extend the two paths, so no closed component has been discarded. At the last pop use the same formal leads and join \(l\) to \(r_0\) across the now empty interval; this accounts for the last site's second \(S\)-lead. The final \(C\) represents the \(U\)-fixed site. If \(E\) is already paired with \(C\), the other two ends close a separate cycle. Otherwise the join makes a single path from \(E\) to \(C\).

Initially \(E\) is paired with \(r_0\). If it is paired with either \(l\) or \(r_0\), exactly one next letter changes its mate to \(C\); if its mate is \(C\), both letters move it away. Writing \(n_j\) for the number of length-\(j\) words ending with \(E\) paired with \(C\) gives \(n_0=0\) and \(n_{j+1}=2^j-n_j\). Therefore precisely \(2^h-n_h=J_h\) inputs pass. The recovered \(T\) and numerical origin are as in the fixed-fibre calculation, so each passing binary word gives a different numbered input.

This specific outgoing ribbon surface has an \(O(h)\)-size sphere cap. In its dipole put the fixed band in a spanning tree and insert bands \(1,\ldots,h\) in order. For each band, use the previous band as the earlier one-edge path between the same two vertices. At both vertices the turn has cyclic distance one in the prescribed full rotation. The positive Hopf-band construction therefore realizes this ribbon surface as a marked page in a triangulated \(S^3\) of \(O(h)\) tetrahedra. A regular neighbourhood of the page is the two-sided product \(E\times I\); its exterior gives the needed cap. Take a fixed derived neighbourhood, whose size is linear in the triangulation, and use the disk and rectangle collars above on the two product ends. [Ribbon pages with a cost for each insertion turn](ribbon-expander-hopf-pages.md)

Equivalently, in the reference product of this same-order dipole, cut \(E\) on the co-cores of its \(h\) nonfixed bands. The disk left over consists of the two vertex disks joined by the tree band. Cutting \(E\times I\) on the product disks gives a ball whose scar rectangles occur on two separate banks in identical orders, up to the orientation used on the second bank. An ordered product tangle between the banks has linear size, as does reversing a whole end diameter by a half-turn. Its exterior is the same type of sphere completion used above. Consequently the identity end gives at least \(J_h^k\) unmarked spheres with at most \(Ckh\) tetrahedra. [Four-end verifier](verify_identity_dipole_archive_inventory.py)

## General positive cycle relations at the first end

The exponential fibre estimate over a fixed outgoing dipole extends to the more general one-face surface construction with \(2h+1\) sites in which a noncrossing first chord chart gives \(h+1\) disjoint cycles of a permutation \(R\). Each cycle reads its positive \(p\)-letters in cyclic order. The cycles partition the sites. Omit one letter per cycle from the incoming rose, giving \(h\) retained letters and \(h+1\) complementary primal edges on the outgoing dipole. The \(R\)-cycles can now have any lengths. [Geometric handlebody criterion for positive cycle words](plane-partitions-that-fill-high-genus-matching-charts-to-spheres.md#a-tree-criterion-for-arbitrary-paired-charts)

All \(h+1\) cycle relations hold in the first handlebody: any \(h\) cycles form a complete disk system and the remaining one also bounds a disk. Algebraically eliminate the omitted letter of each cycle. The remaining presentation has \(h\) free generators before imposing the two old vertex relators. Its quotient by those relators is the handlebody group, free of rank \(h\). By Hopficity of finite-rank free groups, both vertex words reduce freely to the identity on the \(h\) retained letters.

To encode all inputs over a fixed outgoing rooted dipole, give each omitted site its rank in the black dipole order after the root. Specify the number of retained letters in each of its blocks, a weak composition of \(h\) into \(h+1\) parts. Canonically name the retained letters of each block by their positions in the inverse word replacing its omitted letter. In the black vertex word record which locations are occupied by omitted sites. Their order there is already known. Expand each omitted letter into its block of inverse letters. This gives \(2h\) positions, since every retained name occurs once as a standalone positive letter and once as an inverse in its assigned block. A free reduction to the empty word pairs these inverse occurrences noncrossingly on the circle: an adjacent cancellation can be drawn as an innermost chord. Thus one of at most \(\mathrm{Cat}_h\) matchings reads the name of every standalone occurrence from its matched block position. Do the same for the white vertex word, reading the inverse of the entire word so its original letters are positive, with the known reversed order of the omitted sites. The names in both readings agree because they refer to the very same ordered blocks. The expanded matchings, binary location patterns and weak composition together take \(O(h)\) bits.

This recovers both full labelled vertex rotations and all the \(R\)-cycles. The long face rotation and a choice of root give the numerical site names. Hence even over these arbitrary positive first charts the number of inputs over one fixed outgoing dipole is \(\exp(O(h))\). The argument uses the two full vertex words, the partition into positive disjoint cycles and one omitted representative per cycle.
