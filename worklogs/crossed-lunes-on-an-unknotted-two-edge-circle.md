# Crossed lunes on an unknotted two-edge circle

An orientable crossed lune on an unknotted two-edge circle in an ordinary triangulated $S^3$ produces the exterior $T^2\times I$. A short spanning disk for the circle also supplies a filling slope. The other slope comes from the first gate itself. The two slopes have intersection number one, so their Dehn fillings give $S^3$. These statements apply before any filling. Further writes require a separate check of the remaining station incidences.

## The local exterior

Let $e_1,e_2$ be distinct embedded edges with the same two distinct endpoints $q,G$. Choose embedded triangular faces $F_1=e_1*a$ and $F_2=e_2*b$, where the four vertices $q,G,a,b$ are distinct. Here $e_i*a$ denotes the triangle with edge $e_i$ and third vertex $a$. The intersection of the two closed faces is exactly $\{q,G\}$. Write $K=e_1\cup e_2$.

Open both faces. Add two tetrahedra with vertex names $q,G,a,b$, glue the two $qab$ faces together and the two $Gab$ faces together, and attach the four free faces to the opened shores by matching names. Up to swapping the two new tetrahedra, there are two choices. Once the ambient orientation and the first attachment are fixed, the new tetrahedra have opposite orientations. The orientation induced on $qGa$ by the ordered tetrahedron $(q,G,a,b)$ is opposite to the one it induces on $qGb$, each oriented in the displayed order. This fixes exactly one pairing of the second pair of shores for an orientable result.

**Exterior theorem.** Suppose $K$ bounds an embedded PL disk in $S^3$. Truncating $q,G$ after this orientable operation gives $T^2\times I$.

To see why one small model suffices, consider the ordered pair of gate triangles in the original sphere. Each is a PL disk attached to its half of $K$ along one boundary interval. Its other two edges, including the marked third vertex, are free. In the closed triangle one can isotope these two edges into an arbitrarily thin collar of the attached interval, fixing the interval. This isotopy extends across a bicollar of the triangle and the end balls at $q,G$. On each endpoint link the two attached intervals point in distinct directions. Use disjoint neighborhoods of these directions for the two isotopies. After shrinking, the flaps give a choice of one normal ray along each open interval. In oriented normal disk coordinates for that interval, two such rays are carried to one another by a continuously varying rotation. The two intervals have independent end rays since their directions are distinct in both endpoint links. Extend the rotations across small disks in the endpoint links and then across the endpoint balls. This gives equivalence of the flaps in a fixed neighborhood of $K$ by an ambient isotopy. In particular a twist of one interval can be removed by rotating its free end ray during the isotopy. Straightening the marked unknot $K$ first therefore identifies all of these oriented gate pairs. The labeled, oriented local operation commutes with this identification.

For an explicit representative, take the join $C_2*C_4$ of circles with two and four edges, respectively. Put $q,G$ on the first circle and take $a,b$ opposite on the second. Each gate uses its specified edge of $C_2$. The first factor bounds its cone to any point of the second factor, and the join is $S^3$. The verifier below constructs the eight original tetrahedra and both ten-tetrahedron outputs from their face pairings. Regina recognizes the orientable output as $T^2\times I$ before simplification. Its simplification has isomorphism signature `dLQacccbjkg`. The other pairing gives a nonorientable triangulation. This finite recognition step concerns the one universal marked gate pair.

## A disk in the material triangulation

Let $W,X,u,v$ be distinct further vertices, all distinct from the four gate vertices. Require the four material faces

$$
 qGs,\quad qXs,\quad WGs,\quad WXs
$$

for each $s=u,v$. Faces with the same two vertex names in this list must use the same physical edge, with the sole exception of $qG$. At $u$ this edge must be $e_1$, and at $v$ it must be $e_2$.

For either $s$, the four faces are the cone from $s$ on the quadrilateral $q,G,W,X$ in that cyclic order. The two cones share the three-edge boundary arc $q-X-W-G$. Their two remaining boundary edges are precisely $e_1,e_2$. Thus their union $D$ is an embedded eight-face disk bounded by $K$. All face interiors are distinct, all unintended vertex identifications are excluded by the stated vertex conditions and all boundary-edge identifications are checked physically. Its interior misses both gates.

## The two slopes

The crossed lune identifies $e_1$ and $e_2$ by the endpoint-preserving map. Consequently the image of $D$, with its two boundary edges identified, is a sphere. At either former endpoint the link trace closes the former interval joining the two edge directions. Removing the two ideal vertices gives an annulus. Its boundary traces are

$$
 \lambda_q=(G,u,X,v),\qquad \lambda_G=(q,u,W,v).
$$

Entries are physical directions in the indicated vertex link, and the last joins back to the first. In particular the first slope has four edges.

The two new copies of $F_1$ share the three physical edges $qG,qa,Ga$ and have disjoint interiors. Their union is a second sphere passing through $q,G$. Truncation gives an annulus transporting the two-edge gate curve $\gamma_q=(G,a)$ to $\gamma_G=(q,a)$. In a two-edge curve, the outbound and return arcs are the two distinct copies of the gate face.

In the old sphere link of $q$, open the two disjoint intervals from the respective $qG$ directions $E_1,E_2$ to the $a,b$ directions. The completion of this cut surface is an annulus. At its first boundary circle the two copies of the gate interval meet at $E_1$. After installing the two new link triangles the directions $E_1,E_2$ become a single vertex $E$. In its new cyclic link, between the two first-gate half-edges one sees the entire old fan at $E_1$. The complementary interval contains the entire old fan at $E_2$, with one new corner at either end. The trace of $D$ ran from the interior of the first old fan to the interior of the second. It meets the gate bigon only at $E$, and its two branches alternate there with those of the bigon. A local smoothing gives exactly one transverse intersection. The annulus for the doubled gate carries the gate slope to the other boundary torus. Hence the filling slopes $\lambda_q,\gamma_G$ on the two ends of the torus product have determinant $\pm1$. Attaching the two solid tori gives the standard genus-one Heegaard splitting of $S^3$.

## Two native quadrilateral caps

Fill $q$ first along $\lambda_q$. Triangulate its link quadrilateral $(G,u,X,v)$ by the diagonal $uv$. On each side take the cone from $q$ on the two triangles, glue the corresponding opposite bases, and attach the four coned boundary edges to the two shores of the old material faces. This costs four tetrahedra.

For the local topology of this attachment, truncate the apex and look at its product collar. A collar on the simple link curve is an annulus. Inserting the two cones and pairing their bases compresses that annulus by a disk on each bank, the usual 2-handle attachment. Equivalently, away from the apex one has opened the coned side faces by a thin interval, whose width tapers to zero on the polygon's outer boundary. The paired opposite bases are the middle polygon of this inserted region. This also describes the operation when distinct boundary corners of the abstract polygon have the same material name. Its radial germs must be distinct at the apex, its open side faces must be embedded and distinct, and the cones must have disjoint interiors away from their common radial sides and their outer rim. Along the outer rim the tapered widths vanish, so existing identifications there are inherited. At an outer vertex this can be seen in its link by thickening each two-edge path through a radial germ to a disk, tapering at its two tips. The paths have distinct interiors, and the thickening can be done within their sectors even if some tips coincide. These conditions hold in the two squares here. Capping the resulting spherical apex link recovers the indicated Dehn filling.

At $G$ the only new triangles in its link have corners in directions to $q,u,v$. Cutting along the path $u-Q-v$ splits its interior vertex $Q$, the original direction to $q$, into directions $Q_1,Q_2$. The two new triangles fill the diamond $Q_1-u-Q_2-v$ with diagonal $uv$. The old gate bigon used one half-edge in each former side of $u-Q-v$, by the alternating-branches argument. Opening this path turns its old edges into $aQ_1$ and $aQ_2$. Rejoin them by $Q_1-u-Q_2$. Collapsing the inserted diamond back to the old slit identifies this detour with an out-and-back along $Q-u$, so the new four-edge simple loop represents the transported gate slope.

Fill $G$ on this square, taking its diagonal $au$. The two occurrences of the material name $q$ are opposite corners with distinct physical directions $Q_1,Q_2$. They belong to different triangles of the square and to different tetrahedra in each cone. Every new tetrahedron has four distinct vertex names. Thus these two fillings use **eight tetrahedra in total**, in addition to the two tetrahedra of the crossed lune. Every added tetrahedron misses $W$. The operation can split directions at $q$ or $G$ that a later write intends to reuse. Its lookup requirements must be checked on the filled output.

## Verification on the native marked triangulation

[Run the universal model and the stock check](verify_unknotted_crossed_lune.py) with Regina as in the [crossed-source verifier](verify_crossed_source_lunes.py). The stock check stops the eight-pair writer before filling its third write, after target prefix $(5,3,6)$ with zero-based station indices. Removing the two added tetrahedra gives a 424-tetrahedron sphere. The gate axes have physical edge numbers 48 and 0. The two disk stations have indices 10 and 0. Their eight physical faces have numbers $823,703,316,518,0,693,297,501$. The shared $qX,WG,WX$ have physical edge numbers $515,309,412$.

On the unsimplified 426-tetrahedron exterior the verifier independently computes integral peripheral coordinates. It contracts a spanning tree of the dual graph, eliminates the edge relations using unit pivots over the integers, and follows the cusp loops around the incident tetrahedra. In the resulting free basis both disk traces have class $(1,-1)$, up to orientation. Both gate bigons have class $(1,0)$, up to orientation. This checks the determinant directly on the material loops before capping.

The serial implementation checks the intermediate solid torus and both oriented readings of the second square. Both fillings give a native 434-tetrahedron sphere.

A second route in this same stock avoids $X$ as well as $W$. In the old $q$ link the spent path has directions $48\to 32\to 19\to2\to0$, with material names $(G,s_{10},G,s_1,G)$. After merging 48 and 0 it gives a square. Capping this square on diagonal $s_{10}s_1$ and then capping the transported gate on a square uses eight tetrahedra. Both choices of an intermediate direction $s_1$ or $s_{10}$ in the return detour work. The $qX$ and $WG$ registry lengths remain 85 and 95. The [direct station writer](direct-station-pair-writes-through-the-spent-disk.md) uses a separate fresh centre to handle spent paths of any length.
