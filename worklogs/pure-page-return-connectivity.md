# Pure page returns for every matching on the square book

Take a two-direction book with the usual material vertices \(q,G,u,v\). Designate \(n\) disjoint pairs of consecutive virgin stations \((A_i,D_i)\) on one bank and \(n\) virgin targets \(B_j\) on the other. The indexing \(a_i=3i+1\), \(d_i=a_i+1\), \(b_j=3n+3+3j\) in a book of width \(7n+7\) suffices. Insert the 76-cell connector at \((A_i,D_i,B_{\pi(i)})\) in source order. The following holds for every permutation \(\pi\).

**Every insertion admits a sphere filling whose entire slope consists of true \(Guv\) triangles.** Its first two faces are the two copies of the source page. Any simple return avoiding their common \(Gv\) direction works, including a shortest one. These choices preserve the same assertion at every subsequent source. If the \(i\)-th polygon has \(L_i\) edges, the total number of tetrahedra is
\[
8(7n+7)+64n+2\sum_i L_i.
\]
Thus the geometric cost in this construction is the length of pure page returns. This existence theorem gives no sublogarithmic average-length estimate.

## A transverse page in the relative packet

In the link of \(G\), let \(K\) have one vertex for each true \(Gu\) and \(Gv\) direction and one edge for each true \(Guv\) face. Keep parallel edges. Number the four old port faces at each of \(A,D,B\) by their original tetrahedron offsets \(0,1,2,3\). Ports 0 and 1 contain respectively \(Gu\) and \(Gv\) on the \(qG\) page; port 3 contains both on the \(uv\) page. The packet keeps the three old port-to-port rail intervals of each type. The table lists its interior pure pages in order from port 0 or 1 to port 3.

| rail | \(A\) | \(D\) | \(B\) |
| --- | --- | --- | --- |
| \(Gu\) | empty | \(Y\) | \(M,X\) |
| \(Gv\) | empty | \(Y,X,M\) | empty |

These are the only interior pure faces. In the native chart, with \(t\) the pre-insertion tetrahedron count, \(M\) is facet 3 of \(8a+3\), also facet 3 of \(t+45\). The transverse face \(X\) is facet 3 of \(t+59\), also facet 2 of \(t+44\). The third face \(Y\) is facet 3 of \(8d+3\). From \(M\) toward \(X\) on the \(Gu\) interval one enters tetrahedron \(t+45\). From \(M\) toward \(X\) on the \(Gv\) interval one enters \(8a+3\). **These are the two opposite banks of \(M\).** The finite chart check follows the actual edge corners between ports. It checks that each interval ends at port 3 of its own station and that these intervals exhaust every packet tetrahedron incident to the relevant rail. [Verifier](verify_pure_page_return_connectivity.py)

Let \(M'\) be the source exterior port 3, represented by facet 3 of \(8a+5\). The old odd station between \(A\) and \(D\) joins source port 3 to anchor port 1 on \(Gv\). The angular interval from \(M\) to \(M'\) through \(X,Y\) therefore consists of part of the \(D\)-interval and that single intervening station. It contains no other designated station. Its other angular interval contains all future stations. The untouched odd station is available at each step because earlier returns avoid the common \(Gv\) except for their own two source pages.

## Connectivity after deleting the common rail

Inductively all future stations have one common \(Gv\) direction \(v_*\), and \(K-v_*\) is connected. At the start there is just one \(Gu\) vertex after the deletion. Inserting a packet preserves every old pure edge as an exterior or unaffected face and every old \(Gu,Gv\) direction by the port table. Its only new pure faces are \(M,X,Y\), incident to \(v_*\). The endpoints \(p_0,p_1\) on the \(Gu\) side of \(M,M'\) may differ. Choose a simple path from \(p_1\) to \(p_0\) in \(K-v_*\), using the empty path for coincident endpoints. Prepending \(M,M'\) gives a simple circle \(C\) in the link, including the two-edge circle when the path is empty.

Cutting the link along \(C\) and capping gives two boundary copies \(C^+,C^-\) in the new pure graph. Each edge and vertex on \(C\) splits into its two banks. The cap fans only add faces containing the new centre, apart from the boundary copies themselves. At \(v_*\), the child on the long interval between \(M,M'\) contains all future stations and becomes the new common direction. Delete that child. Each boundary copy is still connected, since at most one vertex was removed from that copy. Face \(X\) joins them. Indeed its \(Gv\) end lies at the child on the short interval, and its \(Gu\) end is on the opposite bank of \(M\). The return cannot separate \(X\) from \(M\) at this \(Gu\) end since there is no intervening pure face in their angular interval. Every vertex outside the copies has a path to one of them. Take an old path in \(K-v_*\) to the circle and stop at its first vertex on the circle. That initial segment survives on one bank. This proves the induction.

## Why the filling is a sphere

The relevant exterior can have split \(Gu\). The common rails are \(qu,qv,Gv\), while the consecutive source and anchor share \(Gu\) and the target may have a different \(Gu\). Unused original station balls retain their characteristic corners and page diagonals. The connector preserves exterior edge identifications and creates no new \(qu,qv\) rails. Cutting a pure \(Guv\) polygon does not touch either of those rails. [Relative table and port identifications](returning-through-private-bridge-directions-on-the-connector-cusp.md)

For completeness the verifier exhausts the angular orders in this version of the rotation model. On each common rail the exterior continuation is one of two 3-cycles. On \(Gu\) one may also have the transposition \((A\,D)\) fixing \(B\). Thus there are 24 labelled possibilities. The old station disks at each material hub meet in a connected set, since at each hub there is a common rail. The exterior-triangle cone construction reconstructs the oriented regular neighbourhood from these angular orders, using the complementary disks in the hub sphere links. Twenty orders have a nonspherical old hub link. For the other four, Regina recognizes the old closed model as \(S^3\) and the replacement as a solid torus with sole ideal vertex \(G\). The exterior cone vertices retain sphere links, with three such vertices for common \(Gu\) and two for split \(Gu\). Removing their open balls gives the relative replacement. In the actual sphere the old complementary cavities are balls by PL Schoenflies, so putting the actual exterior back still gives a solid torus. [Regular-neighbourhood argument](topology-of-the-three-packet-connector-for-every-exterior-order.md) · [Split-\(Gu\) certificate](verify_pure_page_return_connectivity.py)

In each admissible model the two \(Gvc\) and two \(Avc\) faces of the packet give a proper disk after truncation of \(G\). Its boundary uses the fresh \(Gc\) and the common \(Gv\) directions. At the latter the two sides bound an eight-tetrahedron source sector internal to the packet. Precisely one of \(M,M'\) lies in that sector. A pure return avoids \(v_*\) in its interior and uses no \(Gc\), so its circle crosses the disk boundary once. Consequently it gives a sphere filling of the solid torus. This completes the geometric induction along with the graph induction. [Private disk calculation](returning-through-private-bridge-directions-on-the-connector-cusp.md)

## A return that preserves every centre disk

There is a stronger choice of returns. At the birth of a local \(Gv\) child, forbid the internal edge \(Y\) and the copy of \(M'\) on that child in every later return. On the boundary copy through the local child this removes just one cycle edge, \(M'\). That boundary therefore remains connected. The other boundary is still connected after deleting the common child, and the transverse edge \(X\) still joins the two boundaries. In the first-hit argument use the previously restricted graph. No previously forbidden face was slit, since the two mandated faces at the new source are fresh. This proves the same connectivity induction with all the accumulated exclusions.

Let \(h_i\) be the centre of the \(i\)-th cap and \(c_i\) its packet's private centre. At the source-occurrence vertex of its polygon the two cap banks have true triangles \(Gvh_i\) sharing their \(vh_i\) edge. The two true \(Gh_i\) edges bound a disk \(E_i\) with the following six faces.

| Faces | Incidences |
| --- | --- |
| Two \(Gvh_i\) | one \(vh_i\), distinct \(Gh_i\), one common-child and one local-child \(Gv\) |
| Two \(Gvc_i\) | the same pair of \(Gv\) edges, one \(Gc_i\), two distinct \(vc_i\) |
| Two \(A_ivc_i\) | the same two \(vc_i\), one \(A_iv\), one \(A_ic_i\) |

The indicated identifications form an embedded disk. At \(v\) its link is the cycle through the two \(Gv\) directions, the \(vh_i\) direction, the two \(vc_i\) directions and the \(vA_i\) direction. At \(G\) its link is an arc from one \(Gh_i\) direction to the other through the two \(Gv\) directions and \(Gc_i\).

Here is the angular condition that keeps the six faces joined. The two cut faces \(M,M'\) split the old \(Gv\) circle into two intervals. Close each by the new \(Gvh_i\) germ. On the local child's circle the arc from \(Gvc_i\) through the \(D\) station and the old intervening odd station to \(Gvh_i\) contains exactly the two pure faces \(Y,M'_{\rm local}\). On the common child's circle one of the arcs from \(Gvc_i\) to \(Gvh_i\) has just one intermediate face, the common-child copy of \(M\). These facts follow by inserting the two cap banks into the packet intervals above. The short arc at the local child is never cut by a later return, by the two exclusions. The short arc at the common child stays in the old part of every later common rail, since later source slits there remove only their fresh local packet interval. Thus the upper and middle faces of each disk keep the same \(Gv\) incidences for the entire history. Other identifications in the table are unaffected by a slit on pure faces. [Disk and sector verifier](verify_persistent_pure_page_disks.py)

In the final sphere all the disks \(E_i\) share the whole common edge \(Gv\). Their local \(Gv\) descendants are distinct. All other vertices of \(E_i\) are private apart from \(G,v\), so two distinct disks intersect exactly in that common edge. The union is contractible by successively gluing disks along an interval, and it contains the entire graph on \(G\) and the \(h_i\). The two receipt germs at \(A_i\) lie on opposite sides of \(E_i\), as seen in the six- and eighteen-tetrahedron sectors of the private lower bigon. Cutting along the disks therefore requires a separate geometric argument to retain the matching at small volume.
