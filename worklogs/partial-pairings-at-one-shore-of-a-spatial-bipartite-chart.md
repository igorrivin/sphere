# It suffices to register unordered pairs at one shore of a complete bipartite chart

There is a direct three-dimensional marking target with independent choices in many rows. It uses only unordered pairs of column neighbours at a row. The columns require no order, and the rows require no common clock. A projection of the whole marked graph is unnecessary. Below, actual arcs and the cost of triangulating them in the individual row neighbourhoods still matter.

## A marked sphere and its inverse

Take a triangulated sphere with a marked subdivision of \(K_{k,k}\), whose row and column vertices have distinct finite roles. Edges in the subdivision must have identifiable continuations. Around each row take a small, disjoint vertex ball. Each of its incident graph edges exits at a point on that ball's boundary sphere. Keep one material copy of the row vertex at the centre. Suppose that on this boundary sphere some disjoint unordered pairs of the \(k\) exit points are joined by disjoint embedded arcs. Require the boundary sphere, the exits and the chosen arcs to have compatible triangulations with the outside at the claimed cost; arbitrary retriangulations of an unidentified port are not free. The arcs need only be subcomplexes after the priced refinement. No graph-data sheet is prescribed at the column vertices.

Replace each row ball by the cone on its triangulated boundary. This is a relative ball replacement, so the ambient manifold is still \(S^3\). Retain marked radial edges to the exit points of all the old incident edges. Colour the paired arcs in a separate role. There is no need to trace their individual projected crossings with objects outside this ball. If a chosen arc initially has no internal vertex, subdivide it once in the boundary triangulation and extend the subdivision over the adjacent collar at the supplied cost. Alternatively the arc's two exit endpoints already determine the pair. In the modified marked sphere, look at a named row, follow any one of its marked arcs between exits, and continue the two old \(K_{k,k}\) edges to their columns. This determines all the original incidence triples \((i,\{j,l\})\), up to independent permutations of the row and column names. Unordered pairs from other rows may share columns without any further ports there. The cone adds one tetrahedron per boundary triangle. Existing exit paths and outside meshes are counted just once. This gives a direct sphere marking in three dimensions.

## One common equator with two independent hemisphere collars

In the join of two \(k\)-cycles there are \(k^2\) tetrahedra and the required complete bipartite edges. Assume \(k\ge3\). Each row link is the suspension of the column cycle; its \(k\) column directions are on the equator. Truncate the row stars simultaneously in disjoint small vertex balls. One fixed subdivision scheme per original tetrahedron gives a bounded total multiple of the old size, even when an original edge joins two rows. The old boundary sphere at each row has two hemisphere disks of size \(O(k)\) and the prescribed equatorial exits.

Draw the disjoint partner arcs on a fresh copy of this sphere. End them at their \(2r\) designated exits, and allow them to recross the equator transversely at \(m_i\) distinct other points. No other exit lies on an arc. On each hemisphere the remaining arc segments form disjoint properly embedded intervals. Subdivide the equator at the new points. The intervals and equator then give a mesh of the hemisphere of size \(O(k+r+m_i)\): use a private middle vertex per interval if needed for short boundary segments, and cone or triangulate the complementary polygons. The two new hemisphere meshes agree on this refined equator.

Use an equatorial annulus to pass from the old circle to the new one. For each of the \(k\) original exit sites put an actual arc across the annulus to its corresponding new exit, in order. Fan or triangulate the sectors between the arcs, respecting the new vertices in the respective gaps. This costs \(O(k+m_i)\). For each sign, the old hemisphere, the new hemisphere, and this common annulus form a triangulated boundary sphere. Cone it from one private vertex to obtain a triangulated copy of the corresponding hemisphere prism. The two resulting balls are attached to each other along their common annulus, using exactly the same annular mesh. Their union is the collar of the row sphere, as seen by extending the boundary parameterizations over the two PL prism balls. The cone fillings do not require an overlay of old fan radii with new arcs. Attach the collar at its old end and cone the new end to finish the row ball. The marked annular exits join the new arc endpoints to the actual old column stubs.

This constructs one genuine sphere for the entire array at size

\[
                        O\!\left(k^2+\sum_i m_i\right).
\]

Each row may use unrelated diagrams on its two sides. If the pairs there are the union of two partial matchings, each noncrossing in the common cyclic order, place one on each hemisphere to achieve \(m_i=0\). For arbitrary matched pairs the bound charges only their recrossings of that one row equator. Crossings in a projection of arcs in different row balls do not occur in the estimate.

The [face-table verifier](verify_one_shore_matching_collar.py) replaces all row stars simultaneously at widths four and six in a barycentric subdivision, retains actual material paths from inner exits to original column vertices, and reads both paired paths in each row. Half the rows use a genuine equatorial recrossing. Regina recognizes the two completed triangulations, of 700 and 1,506 tetrahedra, as spheres.

For this **fixed common equator**, arrays admitting drawings with \(m=\sum_i m_i\) have cardinality at most \(\exp(O(k^2+m))\), even with row and column names. Encode the number of added points in each equator gap in unary, and record which original points are paired and on which side they start. At a transverse recrossing a strand has one end on either side. On each hemisphere the interval pieces are a noncrossing pairing on the indicated ordered ends. Its parenthesis word has length at most the number of ends. Matching the two ends at each recorded equatorial recrossing reconstructs all pairs. This directly prices the restriction to a common equator, independently of the count of triangulations. Arrays with greater entropy at small volume require additional freedom in the spatial port charts or a different observable.

## The entropy needed from each row

Prescribe \(r\) disjoint unordered pairs at each of the \(k\) rows. There are

\[
                 P(k,r)=\frac{(k)_{2r}}{2^r r!}
\]

possibilities in one named row. The named input count is \(P(k,r)^k\); passing to anonymous rows and columns divides by at most \((k!)^2\). Finite roles on any sphere with \(N\) tetrahedra have at most \(\exp(O(N))\) assignments. Thus if a fraction \(f\) of the independent arrays admit such charts of total cost at most \(N\),

\[
   \log\sum_{n\le N} S_n\ \ge\ k\log P(k,r)+\log f-2\log(k!)-O(N).
\]

For \(r=\lceil k\log^* k/\log k\rceil\) and large \(k\), one has \(2r\le k/2\), and \(P(k,r)\ge ((k/2)^2/(2r))^r\). Hence \(k\log P(k,r)=\Omega(k^2\log^*k)\). At baseline volume \(O(k^2)\) this allows \(O(\log k/\log^*k)\) average additional tetrahedra per chosen pair, on a fraction \(\exp(-O(k^2))\) of the arrays. The whole pair relation on each row is independent of any choice of orientation, ordering of the pairs, or a cyclic ordering among the columns at the opposite shore.

## A collapsible carrier with the same targets

There is also a small simplicial 2-complex realizing every one of these arrays. Start with the full cone on \(K_{k,k}\), with apex \(o\), row vertices \(s_i\) and column vertices \(t_j\). For each chosen row pair attach a new private vertex and its cone on the two-edge path \(t_j-s_i-t_l\). Each new cone collapses back onto this path: collapse its two triangles across the two free edges to the path endpoints, then remove its remaining edge and private vertex. The original cone collapses as well. The resulting complex has \(O(k^2+kr)\) faces, and its finite simplex roles recover the arrays as above.

All links except that of the cone apex are planar. At \(s_i\) the link is the star with centre the direction of \(o\) and leaves the column directions, together with a two-edge path for every selected pair of leaves. The paths are disjoint away from their ends, and each leaf participates in at most one. At \(t_j\) the link is a star with some of its arms extended by one edge. Each new private vertex has a path link, and the apex link is exactly \(K_{k,k}\). This separates individual planarity of all the subsidiary link graphs from the simultaneous foot identifications needed in a sphere realization. In particular a predetermined cyclic order at a star centre can impose constraints on the matching even when the star and its paired arms have an abstract planar drawing. The direct vertex-ball marking above asks only for the paired exits in the physical central chart.
