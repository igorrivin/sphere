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

## Short repairs through the cap centres

There is a second repair that depends on a graph distance, independently of the lengths of the individual equators. Assume that all the basal edges are in \(R\), as above. Each long centre \(H\) has two physical \(GH\) edges \(a_H,b_H\). At a slot of its equator, the two faces \(GHx\) share the same edge \(Hx\). Write \(g_s^+,g_s^-\) for their two \(Gx\) edges and put \(z_s=g_s^++g_s^-\) as a binary edge chain. The sum of the boundaries of these two faces is
\[
 a_H+b_H+z_s .
\]
Choose one reference slot \(s_H\) of each centre with both \(Gx\) edges in \(R\). The native test checks this reference hypothesis. If a second slot \(s\) also has its two \(Gx\) edges in \(R\), its four faces with the reference supply the cycle \(z_s+z_{s_H}\). Choosing slots whose cycles give independent classes in \(H_1(R)\) kills those classes at four triangles each. In the 16-target example in the table, a single such choice repairs the entire rank.

Here is a complete version for slots with missing spokes. Make one graph vertex for each physical \(Gx\) edge outside \(R\), and identify every retained spoke with a single root for this computation. Each nonreference slot gives one graph edge with ends \(g_s^+,g_s^-\) and chain label \(z_s+z_{s_H}\). Parallel edges and loops are allowed. If the graph is just its root, its radius is zero.

The graph is connected on the stated hypotheses. Its rooted closed walks give labels spanning \(H_1(R)\). To prove both assertions, first adjoin **all** side faces \(GHx\) to \(R\), obtaining \(R'\). All physical edges are then present. An omitted tetrahedron \(GHxy\) has just two faces through which the complement of \(R'\) can continue, namely \(Gxy\) and \(Hxy\). Both use the same true basal edge \(xy\). Around each \(xy\) the tetrahedra form a cyclic list, which contains at least one structural tetrahedron because \(xy\) belongs to the structural closure. Every component left in this list is an interval. In the barycentric dual description the complement therefore retracts to a disjoint union of paths. Alexander duality gives \(H_1(R')=0\).

For the relative chain calculation, first attach one reference \(Hx\) edge per centre. Each attaches the new vertex \(H\) at one point. Adjoin its two reference faces. The first eliminates \(a_H\) and the second eliminates \(b_H\), using the retained reference spokes and the reference \(Hx\) edge. For every other slot eliminate its \(Hx\) edge with one of the two faces. Adding the other face imposes the comparison \(z_s+z_{s_H}\). Equivalently the residual presentation adds one generator per missing \(Gx\) spoke and these comparison columns, expressed using edge chains with endpoints in \(R\). In each column, the missing coordinates are exactly the incidence column of the corresponding graph edge with the root row removed. A component missing the root would leave a nonzero generator after quotienting by \(H_1(R)\), contradicting \(H_1(R')=0\). Combinations that cancel all missing coordinates are precisely the graph cycles, and their projected labels must kill all of \(H_1(R)\).

For a quantitative bound choose a shortest-path tree from the root. Let \(D\) be its depth and \(r=\dim H_1(R)\). A fundamental closed walk uses at most \(2D+1\) edges, including its paths to the root. Select \(r\) walks giving a basis and keep the two slot faces and their two reference faces for every used edge. Every selected walk is rooted, so these relations leave no extra homology on its newly used spokes. This gives a zero-rank repair of size
\[
 t\le 4r(2D+1).
\]
The verifier selects independent walks in order of their length bound and checks the rank on the actual triangles. Only the depths of the selected walks need be charged. For 24 targets in order \(0,13,1,21,2,17,3,15,4,23,5,19,6,12,7,14,8,16,9,18,10,20,11,22\), the retained rank is two. The individual four-face comparisons remove one class. The rooted walks give a full repair with 16 triangles. A stock of \(\exp(\Omega(n\log n))\) distinct pairings with \(r(1+D)=o(n\log n)\) would give a superexponential sphere lower bound. The finite computations do not establish this asymptotic estimate.

## Several readable positions on one printed edge

There is a local way to create more choices for a later return without copying the whole source packet. Immediately after retirement, the middle edge \(W_iW_j\) has degree two. Both incident tetrahedra have vertices \(G,t,W_i,W_j\). Their two \(Gt\) edges are distinct. They are glued across the two faces containing \(W_iW_j\), one through \(G\) and one through \(t\). Subdivide the edge stellarly into \(p\) edges. This replaces the two tetrahedra by \(2p\), a total increase of \(2(p-1)\). The endpoints of the subdivided marked path still give the same numerical pair.

For every one of its \(p+1\) vertices \(z\), the two \(Gtz\) faces on the opposite banks have the original two \(Gt\) edges and share both \(Gz\) and \(tz\). Thus in the unused passage there are \(p+1\) choices for the four triangles of \(v,t,z,t,v\). All have the same cap length. A cap centred on that passage gains an actual edge to the chosen \(z\), whose ordinal is read along the marked path from its specified endpoint. If a later operation keeps these incidences, this ordinal costs no external vertex label. This statement covers one use of a fresh set of positions. A slit through one position changes the available sectors for later uses, so counting \(p+1\) independent choices at every subsequent write requires an additional argument.

## A factorial input family with neighbouring fixed targets

For a permutation of \(k\) letters use \(n=12k\) numerical targets. The low members of successive pairs are \(6k-1,6k-2,\ldots,0\). Add \(6k\) to each high rank in the following list. Write the values \(6i+3\) in increasing order, then \(6i+1\) in the chosen permutation order, then \(6i+5\) in decreasing order, and finally all even values in increasing order, with \(0\le i<k\). These are exactly the \(6k\) high ranks. The pairings themselves distinguish all \(k!\) choices because every low position has a fixed predetermined rank. The neighbouring odd ranks give each variable target a nearby higher target written before it and a nearby higher target written after it.

The native verifier accepts this input using \(\texttt{--guarded-order}\). Some complete repairs are as follows. The face counts are additions to the structural closure, before taking its regular neighbourhood.

| Variable order | Numerical targets | Initial rank | Added triangles from rooted walks | Final rank |
|---|---:|---:|---:|---:|
| \(0\) | 12 | 1 | 4 | 0 |
| \(1,0\) | 24 | 2 | 8 | 0 |
| \(1,0,2\) | 36 | 3 | 24 | 0 |
| \(2,0,1\) | 36 | 3 | 24 | 0 |
| \(1,3,0,2\) | 48 | 4 | 46 | 0 |

For the 48-target row the four selected walks have lengths \(1,1,4,6\); their reference faces overlap. This family would prove a superexponential lower bound if \(\exp(\Omega(k\log k))\) of its choices admit successful histories and repairs of \(o(k\log k)\) triangles. The fixed neighbours alone do not prove this cost bound.

## Sparse markings on several retired pairs

Consider a successful ranked return history. On a retired pair with \(r>0\) designated future visits, give each designated target a singleton position. Put every nonempty intervening block of undesignated targets, in numerical order, at one further position. There are at most \(2r+1\) positions. Install them as interior vertices of the original degree-two middle edge. This costs at most \(4r+2\) tetrahedra regardless of the number of undesignated visits. The cap still takes four sides through this pair. The verifier checks each chosen path in the current link and the final edge from its long centre to its registered position. Prescribing a numerical order for these positions requires an admissible return on every subsequent slit.

Here is a word family in which the matching of the input stations can be held fixed. For an alphabet of size \(B\) and a word of length \(k\), set \(q=B+k\). Use successive low targets \(q-1,\ldots,0\) and add \(q\) to the successive high ranks
\[
 k,k+1,\ldots,k+B-1,\quad 0,1,\ldots,k-1 .
\]
The first \(B\) pairs are the landmarks. Letter \(j\) at position \(x\) designates the return of target \(q+x\) on landmark \(j\). At most \(2k+B\) interior vertices suffice in total. Each landmark has its own numerical high endpoint and its own marked middle path.

For the reading at \(x\), let \(W,H,z\) be its short head, long centre and selected position. Require faces \(GHW, GHz\) on the same true \(GH\), with both \(GW,Gz\) in the core. Including the two faces preserves first homology. Indeed, their free edges \(HW,Hz\) eliminate the two triangles, after which \(H\) is a leaf on \(GH\). The fresh \(H\)'s make these additions independent. In the enlarged complex the three marked edges \(bW,WH,Hz\) lead from the target on the numerical rail to exactly one landmark path. The three edge roles and the landmark paths use a fixed palette. The landmark index is recovered from its endpoint on the rail. The verifier follows the actual edge IDs from the independently checked order around that rail.

Write \(A_{B,k}(t)\) for the number of distinct words with successful registered histories whose core **including these readers** admits a zero-rank repair of at most \(t\) triangles. The regular-neighbourhood and marking construction above gives, for an absolute constant \(C\),
\[
 \sum_{N\le C(k+B+t)} S_N\ \ge\ A_{B,k}(t).
\]
Thus the printing and reading costs are linear even for a growing alphabet. For instance, when \(B\to\infty\) and \(B\le k\), a stock with \(\log A_{B,k}(t)\ge c k\log B\) and \(t=o(k\log B)\) would give unbounded exponential rates.

## An exact graph test for triangle repairs

Use binary chains. Start with the structural core, optionally with the two reader faces per used centre. Anchor each long centre by the two faces of one reference slot, as in the four-face calculation above. Denote the resulting subcomplex by \(K\). With readers present, the first bank already has a \(GH\) edge. A reference at a new slot then adds its radial edge with the first face and the other \(GH\) edge with the second. At the reader's own slot, the existing face can be reused. The verifier checks rank before and after anchoring. Every vertex, every basal edge and both physical \(GH\) edges of each cap now belong to \(K\).

Make a graph with one vertex for each missing spoke and a root for the retained spokes. Each remaining triangle contributes an edge. For \(Gxy\) and \(Hxy\) its fixed side is the retained basal \(xy\). For \(GHx\) the fixed side is the retained \(GH\). Its two other sides specify the graph endpoints. Label the edge with the entire binary boundary of the physical triangle. Let \(F\) be any set of graph edges, let \(u(F)\) count its nonempty components missing the root, and let \(L(F)\) be the span in \(H_1(K)\) of the sums of labels around graph cycles in \(F\). Then
\[
 b_1(K\cup F)=b_1(K)+u(F)-\dim L(F).
\]
Here \(K\cup F\) includes the indicated triangles and all their sides. In the relative chain complex all vertices are already in \(K\). The boundary from the added triangles to the added spokes is precisely the incidence matrix of \(F\) with the root row removed. Its cokernel has dimension \(u(F)\). Its kernel is the graph cycle space, and the connecting map sends a cycle to the sum of its full labels. Exactness of the homology sequence of the pair proves the formula. Taking all triangles includes the ambient two-skeleton and gives zero first homology. In particular the full graph is rooted and its labels span all of \(H_1(K)\).

Consequently a rooted connected support carrying independent cycles spanning \(H_1(K)\) gives a repair with one triangle per graph edge, in addition to the references. The verifier builds a shortest-path tree, selects independent fundamental cycles and checks the actual repaired complex. It also tests a weighted version that allows a single outer face \(Gxy\) alongside the older four-face comparisons. The latter search repaired the 48-target guarded order \((1,3,0,2)\) with 28 added triangles. The earlier four-face search used 46.

For the word \((1,2,0,1,0,2)\) on three landmarks, 13 interior positions cost 26 tetrahedra. The chronological sphere has 4,498 tetrahedra and its structural core has 4,330. Its initial rank is ten. The twelve reader faces preserve all ten classes. A further 15 actual faces kill all ten while keeping every reader. Regina recognises the chronological sphere. The repair estimate on a growing alphabet in the preceding counting inequality remains to be proved.

Run `python3 -B worklogs/verify_retired_pair_cores.py --landmark-word 3 1 2 0 1 0 2 --outer-faces --all-triangles --recognise` with Regina available. Individual visits on any supplied history can be designated with repeated `--mark-return PAIR TARGET` options.
