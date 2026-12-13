# Spanning surfaces from a coherent cut of the register graph

Let a PL disk $D$ span a return rim in a triangulated oriented three-sphere. Let $G$ be the protected embedded graph, disjoint from the rim. Suppose $D$ meets $G$ transversely once on each of $q\ge 1$ edges and nowhere else. Cutting those edges at the intersections must divide $G$ into two connected shores $A,B$, with the retained half-edges included as stubs. Orient $D$. At all $q$ points the stub from $A$ must approach the same local side of $D$. The stub from $B$ then approaches the opposite side.

Write $h_A,h_B$ for the cycle ranks of the shores and $j$ for the cycle rank of $G$. The same rim bounds an embedded orientable surface disjoint from the whole protected graph of genus

$$
                 q-1+\min(h_A,h_B)=j-\max(h_A,h_B).
$$

This is the genus of the surface constructed below. Other spanning surfaces may have smaller genus. If the graph and disk with their crossing vertices are simultaneously simplicial in a triangulation of $N$ tetrahedra, a fixed number of derived subdivisions and a linear number of local cells suffice to carry this surface. Long branches are charged to their actual incident tetrahedra.

## Construction

Cut open along $D$. Each crossing has one tip on each of its two copies. All tips of $A$ lie on a single copy by the side condition. Take a small regular neighbourhood of $A$ in the cut manifold, truncated at that copy in $q$ disjoint little end disks, one per stub. Choose it disjoint from $B$ and the rim. The neighbourhood is obtained from vertex balls and edge tubes. A spanning tree gives a ball, and each of its $h_A$ remaining edges adds one handle. Thus its boundary consists of a closed genus-$h_A$ surface partitioned into $q$ end disks and their connected complementary frontier. The protected graph crosses the centres of the end disks and misses the complementary frontier.

In $D$ remove the interiors of the end disks. Glue in that complementary frontier along the $q$ circles and round the seams. Since it approaches the same side at every seam, the two orientable surfaces glue orientably. Their interiors are disjoint, and the new surface has the original rim as its only boundary component. Its Euler characteristic is

$$
                (1-q)+(2-2h_A-q)=1-2(h_A+q-1).
$$

Using $B$ gives the other choice of genus. Contract a spanning tree of each shore. Of the $q$ joining edges, one joins the two resulting vertices and each other one adds an independent cycle. Hence $j=h_A+h_B+q-1$, giving the stated identity.

For the size bound, cutting at the two-sided disk separates incident sectors and duplicates the faces of the disk. It uses $O(N)$ incidence flags. In the cut triangulation the truncated vertex balls, edge tubes, end disks and frontier can all be taken in fixed derived neighbourhoods, with the predetermined copy of the disk as their boundary chart. A fixed-dimensional simplex supplies a bounded number of these flags after fixed subdivision. Upon regluing, use the same subdivisions on both copies of $D$. The construction therefore charges the actual size of this common chart even if some vertex or edge has large degree.

## A disk return and simultaneous use

If $q=1$ and either shore is a tree, its truncated neighbourhood is a ball with one end disk. The complementary frontier is another disk, so this gives a *triangulated disk* return preserving every recorded path. Knotting or winding of the embedded branches creates no additional term beyond their ambient incidences. The other shore can have arbitrary cycle rank.

For several returns, suppose the spanning disks have disjoint interiors, the chosen shores have pairwise disjoint truncated neighbourhoods, and each neighbourhood misses every other disk. Assume these data occur in one compatible triangulation. The separate replacements are then simultaneous. The total size is linear in the common ambient incidence size when the disk and neighbourhood pieces have bounded multiplicity there. This gives, in particular, simultaneous disk returns for distinct singly attached tree shores under the stated disjointness hypothesis.

The [integer potential test](linking-of-a-printed-socket-path-with-the-return-bigon.md) is algebraic. The construction here requires the actual cut incidences and their sides. For the sparse-star proposals with cycle rank $j$, a connected coherent cut supplies an explicit return of genus at most $j$. Applying the [two-pole edge fold](merging-the-two-pole-edges-across-an-embedded-bigon.md) requires genus zero. Converting a positive-genus return into a disk or another sphere-preserving edge identification at sublogarithmic cost per cycle is a separate geometric step.
