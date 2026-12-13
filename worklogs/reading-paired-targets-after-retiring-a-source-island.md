# Reading paired targets after retiring a source island

Let \(n\) be the even number of targets. A successful history of the construction below stores a pair of target ranks on three physical edges
\[
 b_i\,W_i,\qquad W_i\,W_j,\qquad W_j\,b_j.
\]
Each target is still registered on the original numerical \(qu\) edge. There is a subcomplex carrying all these paths with exactly \(236n+56\) tetrahedra. Its first homology determines when we can discard all the long returns in the cost of producing a sphere. The [verifier](verify_retired_pair_cores.py) checks the returns, true edges, cell count, and homology on a supplied history.

## The relative construction

Use the [two source folds](two-bigon-folds-at-the-source-of-a-cap.md). In the two-direction book of width \(12n+7\), install an initial sensor for each successive pair of writes. Its three sites have offsets \(0,1,12\) in a block of 14. Put the two fresh source packets inside this island, using offsets \(2,3\) and \(6,7\) respectively for their sources and adjacent stations. Put target \(b\) at site \(7n+4+5b\) on the common exterior rail, numbering from zero. Process the two writes in each island consecutively.

At the pole \(G\) use actual \(Gv\) directions as nodes. A fresh island has the two-triangle passage \(v,s,v\) through its sensor. A retired island has the four-triangle passage \(v,t,W,t,v\) described below. Slit along a simple path from the fresh source to the chosen target. Require the path to pass first through the present sensor and then along complete retired passages. For a cap with a nonempty retired portion, separate its first five sides by [refanning the prefix](verify_target_transport_of_the_connector_bridge.py). These sides run from the target \(v\) through \(q,A,v,s\) to the other exterior occurrence of \(v\). They have six distinct parameter tips. Denote the new centre on the short part by \(W\) and the old centre on the remaining part by \(H\). On a five-sided cap keep its original centre as \(W\). Perform both source folds and insert the target pillow on the shared \(qv\) of \(qvW\) and \(qvb\).

At the end of the two writes, group the six \(Gvs\) faces by their three physical \(Gs\) edges. Fold the lower bigon through the sensor's own source anchor to merge the relevant \(vs\) edges. On the shared \(Gs\) of \(GsW_i,GsW_j\) insert a pillow. This prints the middle edge \(W_iW_j\). Exactly two pairs of the original \(Gvs\) faces are now bigons with two common edges and distinct \(Gv\) boundaries. Fold those bigons and keep the third pair. Its interior material vertex is a daughter \(t\) of the sensor. Its \(vt\) edge is shared and its \(Gt\) edges differ. On the printed pillow, two \(GtW_i\) faces use the two \(Gt\) directions and the same \(GW_i\) direction and \(tW_i\) edge. Together these four faces give the advertised passage. The path on its base goes out and back on the same two physical edges. The verifier checks these incidences as each pair is used. The criterion here requires a successful history, including the single \(qu\) rail and the three-edge readings in its final table.

Write \(K\) for the total number of traversals of retired passages and \(d\) for the number of writes meeting one or more. The chronological sphere has
\[
 236n+56+8K+4d
\]
tetrahedra. The initial book contributes \(96n+56\), each of the \(n/2\) sensor installations costs 70, and each write costs 92 before retired passages and refanning. Each retirement costs 26. Each retired passage adds eight fan tetrahedra, and each refan adds four. In a write with \(k>0\) such passages, the long centre belongs to precisely the two fans of a \((4k+2)\)-gon. Thus the closure \(R\) of all tetrahedra outside the long centres has exactly \(236n+56\) tetrahedra. The marked targets, short heads, printed edges and numerical sectors belong to this closure.

## Counting the outputs of the homology test

Use coefficients in \(\mathbb F_2\). If \(H_1(R)=0\), a regular neighbourhood of the connected \(R\) has boundary a union of spheres. Its inherited regular-neighbourhood model and caps have \(O(n)\) tetrahedra and retain the three-edge paths and the rooted numerical rail. The same argument applies after adjoining \(t\) actual triangles whose addition gives zero first homology, at cost \(O(n+t)\). The constant is independent of the chronological volume. [Regular-neighbourhood construction and preservation of numerical orders](linear-size-sphere-fillings-from-the-retained-connector-cells.md#keeping-the-local-orders-at-linear-cost)

A concrete choice of repair triangles comes from the link of \(G\). Every discarded tetrahedron has both \(G\) and exactly one \(H\) as corners. Check that each opposite base edge belongs to \(R\). Each private equatorial disk at \(H\) has its boundary in \(R\), even if that boundary walk uses an actual edge more than once. Cut the open complement of \(R\) at all these open disks. Every remaining point has a positive coordinate of \(G\) in its characteristic simplex. Radial projection then retracts the cut space onto the complement of the structural subcomplex of the link of \(G\). Putting a disk's open bicollar back adds a single interval between the two regions containing its \(GH\) directions. Keep a maximum-weight forest of this region graph, with weight the size of the equatorial disk. Adjoin to \(R\) the actual disks for edges outside the forest. The remaining rank is the sum of the first Betti numbers of the planar regions. The verifier computes the initial and final ranks on the actual face-edge matrices. [Proof of the region formula and the disk repair](retaining-matchings-by-cutting-cycles-of-cap-regions.md#the-complement)

Let \(M_n(t)\) be the number of **distinct pairings** of the \(n\) numerical targets admitting a successful order and a zero-rank repair of at most \(t\) triangles. Then for an absolute \(C\),
\[
 \sum_{N\le C(n+t)} S_N \ \ge\ M_n(t).
\]
Give the two end edges and middle edge fixed roles and mark the rooted numerical rail. The protected paths are vertex-disjoint across pairs. Reading the resulting matching forgets the order of installation and the choice of first endpoint in a pair. Bounded facet subdivisions encode these finite marks injectively in the uncoloured output. [Flag and facet encoding](partial-surgeries-for-a-permutation-of-guarded-groups.md#how-many-suffixes-survive-in-the-uncoloured-sphere)

| Target order, with consecutive entries paired | Chronological tetrahedra | Tetrahedra in \(R\) | Initial rank | Equatorial triangles added | Final rank |
|---|---:|---:|---:|---:|---:|
| \(0,3,1,4,2,5\) | 1504 | 1472 | 0 | 0 | 0 |
| \(1,7,0,4,3,6,2,5\) | 2028 | 1944 | 0 | 0 | 0 |
| \(0,13,1,11,2,9,3,12,4,15,5,8,6,10,7,14\) | 4220 | 3832 | 1 | 10 | 0 |

The last row develops a cycle even though the left endpoints are processed in increasing order. Keeping ten triangles resolves it. Regina recognises the chronological sphere in all three rows. Bounding the repair cost on an asymptotically large set of distinct pairings is necessary to use the displayed inequality for superexponential growth.
