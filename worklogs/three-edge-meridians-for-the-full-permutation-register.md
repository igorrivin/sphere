# Three-edge meridians for the full permutation register

For each permutation on $n$ letters there is a simply connected two-dimensional complex of $O(n)$ flags from which one can read the whole permutation with a fixed palette. The construction starts with an actual registered sphere and replaces every cap relation by a triangle. The triangle for a cap has vertices $q,A_i,v$, independently of how many earlier bridges the cap traversed. This gives a lower-bound criterion in terms of planar rotations of an explicit linear-size family. [Native sphere, loop construction and decoder](independent-pairing-loops-on-the-gu-rim.md)

## The graph and its exterior

In the chronological sphere $M$ put $C=\{G,H_1,\ldots,H_n\}$, where $H_i$ is the filling centre of job $i$. The full subcomplex on $C$ is a graph $\Gamma$. Each $H_i$ has exactly two physical edges to $G$. No later cap uses $H_i$ as a tip, and the four tetrahedra of each loop marking omit all filling centres. Thus $\Gamma$ is a bouquet of $n$ two-edge circles.

Let $Y$ be the full subcomplex on vertices outside $C$. The complement of $\Gamma$ deformation retracts to $Y$ by normalizing the barycentric weights of the corners outside $C$. This formula agrees on every characteristic face. The complement also deformation retracts onto the exterior of a regular neighbourhood of $\Gamma$.

The flag size of $Y$ is $O(n)$. Each of the $92n$ structural tetrahedra contributes boundedly many cells. In a cap tetrahedron with vertices $G,H_i,x,y$ the only possible additional noncentre face is its bottom edge $xy$, including its endpoints. The three head edges are structural. Every edge of a bridge excursion is one of the two physical $vc_j$ edges or the single $c_jz_j$ edge of an earlier marked packet, also structural. Repeated visits create no new bottom edges. Both actual $uz_i$ edges of each write survive in $Y$.

## Shortening the relators

Choose one of the two $GH_i$ edges for each $i$. Its meridian, a transverse circle about an interior point, retracts in $Y$ to the cyclic word on the bottom of polygon $i$. To see this, take the transverse directions successively through the tetrahedra on that bank of the cap. The consecutive sectors project to the consecutive bottom edges, with their true identifications. The circles chosen in this way form a complete meridian system of the regular neighbourhood of $\Gamma$. Cutting the $n$ graph handles on transverse disks leaves a ball, since deleting one chosen edge from every two-edge circle leaves a tree. Gluing back this neighbourhood therefore kills the normal closure of the chosen meridians in the exterior group and caps the remaining sphere. The group after killing them is $\pi_1(M)=1$.

Each traversal of an old bridge $j$, in either direction, contributes a path with material vertices $v,c_j,z_j,c_j,v$. The two middle edges are the same true edge traversed in opposite directions. The remaining two true $vc_j$ edges cobound the private two-triangle disk $\Delta_j$ through $A_j$. Its cells omit $G,H_1,\ldots,H_n$ and belong to $Y$. The traversal thus contracts relative to its endpoints in $Y$, even when another traversal uses a different upper copy of that bridge. Deleting all excursions gives the three-edge head word $vqA_iv$. The triangle always attaches along the particular $qv,qA_i,A_iv$ edges specified by that head.

Attach one abstract triangular disk to $Y$ along each shortened head. Van Kampen and the preceding meridian calculation give a simply connected complex of $O(n)$ flags. Replacing the meridian curves on the boundary of an embedded exterior by these short words would require a simultaneous geometric realization.

## A two-dimensional planar-rotation test

First retain the two-skeleton of $Y$ together with the head triangles. Removing three-dimensional interiors preserves the fundamental group. For each job $i$ one may also collapse the edge $A_iB_{\pi(i)}$ with its sole incident triangle $qA_iB_{\pi(i)}$. The two original tetrahedra incident to this edge have vertices $q,G,A_i,B_{\pi(i)}$. Deleting $G$ leaves just the stated triangle at the edge. The new heads omit $B_{\pi(i)}$, and the collapses for the different jobs have disjoint free pairs. [Incidences and the collapse](head-disk-splices-and-the-numerical-edge-order.md)

Subdivide the $2n$ different edges $uz_i$ at distinct midpoints. In the order of their occurrences around the original physical $Gu$ edge, join consecutive midpoints by a new edge and attach the triangle they span with $u$. Each new boundary edge is free in its triangle. These elementary expansions attach a marked disk with apex $u$ and rays on just the specified half edges. They preserve simple connectivity. For $n=1$ its two boundary edges are parallel. The endpoints of the other halves of the original $uz_i$ edges identify the repeated letters on the rim of the disk. One starting flag, a sense, and the division into the two blocks recover $\pi$. A fixed palette suffices. In particular this decoder prescribes no order on the $qu$ edge. Let $X_\pi$ be this complex, subdivided twice by flags if necessary to obtain an ordinary simplicial complex. Its size is still $O(n)$.

By Carmesin's planar-rotation criterion, $X_\pi$ embeds in three-space if and only if its edge rotations admit compatible planar vertex links. A PL thickening can equivalently be constructed from such rotations. In an embedded realization take a regular neighbourhood. It is simply connected, its boundary components are spheres by duality, and capping them gives $S^3$. To construct the thickening and caps in $O(n)$ tetrahedra, replace vertices by small balls with their planar link graphs, edges by products respecting the cyclic orders, and faces by thickened triangles. The sum of the sizes of these charts is linear in the flag count. The complex with its finite marks can be retained in a bounded subdivision of this construction. [Rotation-system theorem](https://arxiv.org/abs/1709.04643) · [Linear thickening and cap count](linear-size-sphere-fillings-from-the-retained-connector-cells.md#keeping-the-local-orders-at-linear-cost)

Consequently, if $P_n$ permutations in this family pass the rotation test, then for uniform constants $b,d$
$$
             \sum_{N\le bn} S_N \ \ge\ P_n/d^n .
$$
A bound $\log P_n=\Omega(n\log^* n)$ would give the proposed margin along a subsequence by pigeonholing over $N$. All $n!$ inputs pass the fundamental-group test. The required lower estimate for the proportion admitting compatible rotations has yet to be proved.

The [native generator](verify_three_edge_permutation_register.py) checks the face incidences, the marked order and the mod-two boundary rank. It exports the triangle boundaries with explicit physical edge numbers and orientation signs so that simultaneous rotations can be tested independently.
