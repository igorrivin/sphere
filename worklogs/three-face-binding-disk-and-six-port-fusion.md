# A binding loop and a two-edge replacement for six boundary sectors

Two finite relative constructions concern the edges used for numerical
readout. The first gives a material loop bounding an embedded disk of three
actual triangles. The second merges two noncrossing triples of boundary
edges and equips the two resulting edges with an embedded reference bigon.
[Regina incidence verifier](verify_loop_rail_and_fusion_filler.py)

## The three-face disk

In the nine-station square book perform a 0–2 move on the numerical edge
between the flags of stations 6 and 7. The two true numerical edges have
degrees 5 and 33. Pinch the short edge. Its original endpoints were distinct
material vertices, so the ambient manifold remains a three-sphere. The move
identifies those vertices and leaves the long edge as a material loop.
The implementation inserts its two-tetrahedron gadget at a face incident
to the short edge. [Regina `pinchEdge` documentation](https://regina-normal.github.io/engine-docs/classregina_1_1Triangulation_3_013_01_4.html)

In the resulting table let \(l,s\) be the long and short edges. Both are
loops based at the new vertex \(O\). One gadget triangle is a disk coned
from a third vertex over \(s\): its other two sides are the same true edge.
Two pillow triangles have boundary edge lists \((l,a,b)\) and \((s,a,b)\),
with \(a,b\) distinct true edges from \(O\) to the same private vertex.
This vertex differs from the cone point. Glue all three triangles along
the listed common sides. The two intervals contributed at \(O\) by the
pillow triangles are joined by the interval from the pinched cone. The
result has a single boundary interval at \(O\), circular links at the two
interior vertices, and boundary \(l\). The verifier builds the intrinsic
surface from the actual edge maps, checks it is a disk, and verifies that
its map on vertices is injective. In this fixture the face indices are
150, 105, and 101. Subdivision of \(l\) at a point \(x\) turns its boundary
into two distinct edges from \(O\) to \(x\).

When three or more distinct registered slots use the same true \(xH\)
direction on both numerically marked edges \(f,g\), their orders in the two
positive edge links cannot agree if both edges are oriented \(O\to x\).
In the oriented sphere \(\mathrm{lk}(x)\), each registered slot gives a
path from the direction of \(f\) to that of \(g\) through its own \(xH\)
direction. The paths are internally disjoint. Their cyclic orders at the
two ends of this embedded dipole are opposite. This observation requires
the shared true directions. Two independent sets of marked slots do not
satisfy that hypothesis.

## The six-port filling

Let an embedded disk between two different vertices \(O,x\) be decomposed
into three consecutive bigons along two interior \(O\)–\(x\) edges. Suppose
the four edges running between \(O,x\) are distinct true edges. Slitting
along this disk gives a spherical boundary with six distinct edge
occurrences from \(O\) to \(x\). The two boundary edges of the disk occur
once each and the two interior edges occur twice each. The six intervening
patches are disks and constitute the double of the original strip. The
reader must check this embedded-strip hypothesis in its own construction,
including the endpoint links.

Let the six edges of the resulting sphere be in circular order. Choose a
partition into two triples consecutive in this circular order. There is
a relative replacement leaving two true \(O\)–\(x\) edges such that every
exterior sector on an old edge attaches to the edge of its own triple.
There is an embedded bigon between the two new edges. The cost is linear
in the boundary flag count and independent of the old exterior edge
valences. In particular it is bounded for a bounded-size strip.

Fill the sphere with the suspension of a disk \(D\), writing its fibres
as intervals with common endpoints \(O,x\). Put six points on \(\partial D\)
for the boundary edges. Draw a Y-tree for each triple, joining its three
points to an interior vertex. Draw the trees disjointly and add one edge
between their central vertices through the common complementary region.
Triangulate the rest of \(D\). For the standard constant chart each
suspended transverse vertex is ONE edge \(O\)–\(x\). Triangulate the bigon
over each transverse edge by two cones from a new bigon centre. The
suspension of a transverse triangular chamber is a ball; cone its six
boundary triangles from a fresh chamber centre. Different boundary meshes
can be accommodated by a collar, coning between the supplied and the
standard triangulations on each disk sector relative to its two edges.

In each of the two trees fold the three bigons between its leaves and its
centre, successively. Each unprocessed leaf remains different from the
centre; the other folds use other leaves. The folds use no exterior edge
as an interior seam. Their cost depends on their disk sizes. The bigon
over the central transverse edge retains both of its triangular faces,
and its two boundary edges remain distinct. [Embedded bigon fold](merging-the-two-pole-edges-across-an-embedded-bigon.md)

At a merged edge the three old exterior intervals have the cyclic order
of the leaves of its planar tree, with the orientations induced from the
ambient manifold. The reference bigon meets it in the central region
between the first and last leaves of that triple, on the side facing the
other tree. These endpoint gaps are part of the construction. The
verifier caps the transverse disk with another disk to obtain an explicit
suspension three-sphere, performs all six true bigon folds for each of
the three possible partitions, checks the six exterior incidences and
verifies the surviving two-face disk for each case.

## How many choices the two ordered lists permit

Consider the following list update separately from the problem of recovering its history in a sphere. At a marked gap write the two lists of unused jobs as \(P i T\) and \(Q j U\). Select one job from each list and replace the lists by \(T Q\) and \(U P\), rooted at their starts. This is the order on the unused jobs when the two consecutive triples join a suffix of each input to a prefix of the other. Each selected job can occupy its own short block of adjacent sectors. Deleting that whole block from the list of unused jobs gives the update above.

The concatenation of the lists preserves the original circular order of all unused jobs. Before deletion this order is \(P i T Q j U\). Afterwards it is \(T Q U P\), a rotation of the order obtained by deleting \(i,j\). More precisely the two new lists are the two open circular intervals between \(i\) and \(j\), restricted to the unused jobs. The next chord may therefore be any chord with one unused endpoint in each interval. The condition only tests its alternation with the immediately preceding chord.

For even \(n=2m\), start with the lists \(A_1 A_2\) and \(B_1 B_2\), where each letter denotes a consecutive block of \(m\) individually numbered jobs. Choose any bijection from \(A_1\) to \(B_1\) and independently any bijection from \(A_2\) to \(B_2\). Every chord of the first bijection alternates with every chord of the second, by the four-block order. Process the two types alternately, in numerical source order within each type, using the rail on which each endpoint now lies. Every step is legal. This proves that the update accepts \((m!)^2\) different endpoint matchings, even with that fixed schedule. Its logarithm is \(n\log n-O(n)\).

The same count is possible with one end staying near the preceding cut. Start with the sources \(1,\ldots,2m\) on one rail and the targets in numerical order on the other. Use the source order \(2,1,4,3,\ldots,2m,2m-1\). Alternate an arbitrary permutation of the upper half of the targets with an arbitrary permutation of the lower half, starting with an upper target. For two chords between these banks, their endpoints alternate precisely when their two source indices and their two target indices have the same relative order. The signs of both successive differences alternate, starting with a decrease. The schedule therefore works for all \((m!)^2\) choices. Between successive source endpoints there are at most two intervening positions in the original source order. This controls one side of the cut in the list model. A bound on the number of incident tetrahedra along a return on the other side requires a separate geometric argument.

There is a specific loss of information in the direct attempt to read this count from the two new edges. Write the full selected blocks as \(I,J\) and temporarily keep them on the two new rails. In the mixed arrangement just described, the two rooted lists are \(I T Q\) and \(J U P\). At their root gaps the end of \(Q\) abuts \(I\), and the end of \(P\) abuts \(J\). If the two flanking source flags on either rail identify the selected jobs, this exposes the pair at the current step. The reference bigon is incident to both of these very gaps. Printing an edge by a 0–2 move across such a gap leaves the reference face on the small daughter edge, while the other daughter carries the pending jobs. Continuing via the original two rails also opens those gaps on the next step. Its interior joins at the previous roots bring the end of \(Q\) to the start of \(J\), and the end of \(P\) to the start of \(I\), restoring their separate job labels. Thus the two-list calculation supplies the inventory. It still needs a marking that persists after reopening the root, or an inverse bounding the multiplicity of a sphere output.

If an implementation with at most \(Cn\) tetrahedra recovers all the endpoint matchings up to \(e^{O(n)}\) readings, the finite simplex markings and the choice of an exact size give \(\log S_N=\Omega(N\log N)\) along a sequence. The relative six-port verifier above checks the sector joins and the position of the reference bigon. The global inverse remains unproved.

## The slope when the middle panel is an annulus

Replace the middle bigon by an annulus with the same outer bigon and an additional boundary circle \(K\). Assume the resulting strip \(F\) is an embedded orientable annulus. The end panels are disks attached along complete boundary edges, with the stipulated disjointness at \(O,x\). Its regular neighbourhood is a solid torus. Its frontier is the double of the annulus, with collars at the two rims. One may use the face-slitting description in which the outer rim gives the two extremal physical edges.

Call the rails on that torus \(b,a_+,c_+,d,c_-,a_-\) in circular order at one pole. The two copies of the end disks give relative homotopies from \(b\) to either \(a\), and from \(d\) to either \(c\). The positive middle panel identifies the homology class of \(a_+-c_+\) with that of \(K\) up to sign. This primitive longitude along the strip, denoted by \(k\), generates the homology of the removed solid torus. In a replacement solid torus the loops on the boundary that vanish in homology are exactly the multiples of its meridian. The mixed fusion of \((b,a_+,c_+)\) and \((d,c_-,a_-)\) identifies \(a_+\) with \(c_+\), forcing the filling meridian to be \(\pm k\).

There is a relative construction for this slope. Compress the interface torus along the circle in the inner rim collar parallel to \(K\). Keep the two resulting disk spots distinguished. The compressed sphere has six disk sectors, with a disk spot in each of its two middle-panel sectors. Use the two-triple filling, keeping the spots in the interiors of their respective sectors and away from the six folding disks. Reidentify the spots in the orientation-compatible way. Before the local folds this constructs a solid torus from a ball by identifying two disjoint boundary disks. The identified disk is meridional. Equivalently one may use a product one-handle between small copies of the spots. The folds can be performed after the identification and preserve the filled ambient manifold. The two inner sectors now communicate across a common material disk. The two new rails still bound the central two-face bigon, since its faces avoid both spots. These costs are bounded for a bounded input strip, independently of the exterior rail valences.

Suppose the core is an unknot in a ball and write \(k=\lambda_0+t\mu\), with \(\lambda_0\) the disk longitude and \(\mu\) the meridian of that unknot. This local surgery glues two solid tori whose meridians meet \(|t|\) times in minimal position. For \(t=0\) it adds an \(S^1\times S^2\) summand. For \(|t|=1\) it preserves the ambient three-manifold. These follow by capping the ambient ball for the calculation, then removing the cap. A Hopf annulus has the latter framing. Removing a small interior disk from the newly supplied ordinary bigon gives framing zero. An annulus retaining the spanning disk's framing along the whole outer rim also has framing zero, since its inner boundary is isotopic in the complement of that rim to the annular push-off. Repeating the unit-framed construction requires a new inexpensive representative with that framing and the correct slots for future operations. The ordinary two-face bigon alone supplies neither the framing estimate nor the inverse needed for counting spheres.

There is a bounded-cost unit framing if the entire corner of one end panel has a bounded closed star in the vertex link. A Dehn twist about that corner encloses the directions of both of its rails and leaves the opposite panel attached. The bound is independent of the opposite rail degrees. The hypothesis includes every intervening direction at the chosen corner. [Private end panel and relative cost](a-unit-framed-annulus-at-a-private-reset-disk.md)
