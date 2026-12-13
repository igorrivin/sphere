# Reading a matching from a linear subcomplex of the square book

A completed square-book filling can have long cap polygons. Some of its source–target pairs survive in a different sphere with at most \(Cn\) tetrahedra for \(n\) writes, regardless of the polygon lengths. The test below selects such pairs from the final physical triangulation. A single selected write gives both numerical addresses. The four-write history \((3,0,2,1)\) passes for every write. For \((1,4,6,2,0,3,5)\) it passes for source indices \(0,1,2,4,6\). A growth bound requires an asymptotic count of selected pairs across a sufficiently large stock.

Use the dense stock of three slots per write, with the restricted returns that forbid \(Y\) and the local copy of \(M'\). The exterior target page is facet 3 of tetrahedron \(8b+3\) for target station \(b\). Its source counterpart \(M'\) is facet 3 of \(8a+5\) for source station \(a\). Both are \(Guv\) faces. Their numerical positions are read on the \(qu\) link through the \(quv\) face on the same true \(uv\) edge. The source and target runs each have one marked origin and orientation. [Square-book construction and port table](pure-page-return-connectivity.md)

## The test

Take every \(quv\) face. Also take every \(Guv\) face incident to an original stock or connector tetrahedron whose \(uv\) edge belongs to a \(quv\) face. There are \(O(n)\) such faces, since the stock and connectors use \(88n\) tetrahedra altogether. In the link of \(G\), these latter faces form a bipartite graph \(K\) on the retained \(Gu,Gv\) directions. Split \(G\) into one vertex per component of \(K\).

The two original packet tetrahedra on the sides of \(M\) expose two final \(Guv\) faces. **Select the row if one of these faces has both its directions in the same component of \(K\).** Call that face \(P\), with private basal edge \(e_M\). Include \(P\). For the transverse page \(X\), take both final faces exposed by its two original packet tetrahedra. They still share a single private edge \(e_X\), even when a later cap separates them. Include the following four physical triangles from the packet.

- Take the \(uvc\) face on \(e_M\) and the \(uvc\) face on \(e_X\). They share their \(uc\) edge.
- Take the two \(Avc\) faces. They separate the same two \(vc\) edges and share their \(Av\) and \(Ac\) edges.

These four triangles form a disk with boundary \(e_M\cup e_X\). The disk meets the preceding carrier precisely along \(e_M\). The private vertices and edges for different rows are distinct. These assertions are true-face incidence checks in the fixed connector. Capping a pure return introduces faces at \(G\) and preserves the lower triangles.

Retain just the barycentric corner at \(u\) of the original \(X\) side on the target \(Gu\) rail, and the corner at \(v\) of the original side on the source \(Gv\) rail. A corner is the union of the two small triangles from the vertex to the face barycentre through its adjacent edge midpoints. Its intersection with the carrier is the two-arm tree from that vertex to the marked rail and \(e_X\) midpoints. If the two corners belong to the same true face, the second attachment also includes the edge from the \(e_X\) midpoint to the face barycentre. Their intersection is still a tree. No private vertex names are needed to identify which corners go together: they meet the same marked \(e_X\) midpoint.

## Relative topology and numerical recovery

The initial \(quv\) union is a cone from \(q\) on its \(uv\) edges, with the two radial edges shared. Repeated triangles on the same basal edge, if present, preserve vanishing first homology. Adding the cone over each connected component of \(K\) introduces no first homology: equivalently the triangle for a clocked \(uv\) identifies the classes of its two radial \(G\) directions, and splitting the apex removes the \(\#\pi_0 K-1\) cycles between components. Adding \(P\) introduces its free edge \(e_M\). The private four-triangle disk and the two corner additions preserve vanishing first homology. This also works for an unselected stock with zero retained corners.

The split can be embedded in the original sphere. Truncate at \(G\). The components of the link graph are disjoint connected graphs on a sphere. Cone the first inside the truncation ball. Every other graph lies in a complementary disk on its boundary and can be coned inside the corresponding complementary ball. Induction gives disjoint cones with the original rotations. The regular neighbourhood (N) of the resulting connected complex has a triangulation with \(O(n)\) tetrahedra: its vertex links are planar, and their complementary planar regions can be triangulated with linear total size in the incident flags. Alexander duality and Mayer–Vietoris imply \(H_1(\partial N;\mathbb F_2)=0\). All boundary components are spheres. Capping them gives \(S^3\) by PL Schoenflies in the original sphere and preserves the marked carrier.

To read a target, follow its corner to the half of the numerical \(Gu\) edge incident to \(u\). The next marked target footprint on one side in the cyclic order has the required target address. The original packet has no competing target footprint between \(X\) and the exterior target port along this interval. Later cuts can duplicate its endpoint \(X\), and its original target-side corner follows the bank attached to this interval. On the source half-edge at \(v\) the protected \(Y,M'\) interval gives the same next-footprint rule. Splitting the far endpoint \(G\) preserves both half-edge rotations. The verifier checks the two true-rail and cyclic-neighbour conditions for every retained pointer. These conditions can also be imposed explicitly as part of the selection test.

The two numerical runs, their origins and orientations, the distinguished corners and feet, and one side bit per corner suffice. All these marks use a fixed palette on \(O(n)\) flags. Thus a sphere of size \(O(n)\) supplies at most \(\exp(O(n))\) decorated readings, including the choices of the retained subcomplex. If a stock of \(T_n\) permutations always retains at least \(k_n\) pairs, each reading has at most \((n-k_n)!\) completions. It follows for some \(N\le Cn\) that

\[
\log S_N\;\ge\;\log T_n-\log((n-k_n)!)-O(n).
\]

For the full permutation stock, retaining \(k_n\gg n/\log n\) would suffice for superexponential growth. The examples certify the geometry and decoder at their stated sizes. They do not establish this coverage estimate.

The verifier computes the first homology of the full retained triangles after splitting the apex. It then assembles the numerical clock and the corner/foot rotations, passes only those records to the decoder, and compares its candidate pairs to the original permutation. The two direction bits per pair select the original addresses. Run `python worklogs/verify_clocked_transverse_pages.py` with Regina available, or append the images of a permutation starting with the image of zero. [Native verifier](verify_clocked_transverse_pages.py)
