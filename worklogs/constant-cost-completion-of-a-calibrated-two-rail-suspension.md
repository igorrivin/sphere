# Constant-cost handle pairs with two persistent lookup directions

Fix a bijection between two lists of \(m\) slots. A one-vertex, one-face ribbon graph encodes the bijection on a surface of genus \(m+1\). Its suspension has two singular poles. Every data handle can be removed at a cost of 18 tetrahedra while all unused data still meet the same two true directions at the first pole and one true direction at the second. Closing the calibration handle gives a triangulation of \(S^3\) with \(58m+60\) tetrahedra in the marked-corner implementation below. The inverse question is whether the completed triangulation remembers the original matching.

## The two rotations

Number the slots \(0,\ldots,2m+1\) cyclically. Pair 0 with \(m+1\) for calibration. Pair \(1,\ldots,m\) with \(m+2,\ldots,2m+1\) according to the chosen bijection. Call the resulting involution \(p\). At the one vertex \(W\) put successive half-edges \(s_k,t_k\) at each slot \(k\). Pair \(s_k\) with \(s_{p(k)}\), and similarly for \(t_k\). All bands preserve surface orientation. If \(\sigma\) advances a half-edge in the vertex rotation and \(\tau\) exchanges the ends of a band, the face walk is
\[
     s_k\xrightarrow{\sigma\tau} t_{p(k)}
        \xrightarrow{\sigma\tau} s_{k+1}.
\]
The single face, single vertex and \(2m+2\) edges give genus \(m+1\). Write \(a_i,b_i\) for the two bands associated to the pair at first-list slot \(i\), including calibration \(i=0\).

Put a point \(O\) inside the face, and give each polygon corner its own material marker \(T\) on the spoke toward \(O\). The sector of one polygon side is a pentagon with its two old corner occurrences, their two spoke markers and \(O\). Triangulate it by a fan from its own sector point. There are \(4m+4\) sides and five triangles per sector. Suspend this triangulation between \(Q,H\), with \(40(m+1)\) initial tetrahedra. The circular order of the \(T\) points around \(QO\) records the face order throughout.

Initially both pole links are copies of this surface. A triangular face above a loop \(e=WW\) represents one link edge at that pole. When its two radial sides coincide, this link edge is a one-edge simple closed curve. Opening the face and inserting a one-triangle cap on each bank costs two tetrahedra. In each inserted tetrahedron the two radial faces are joined to each other, and the two tetrahedra meet along the true face opposite the old pole. The old pole link is the cut and capped surface. The shared true face of the new material centre \(Z\) and the loop \(e\) supplies a monogon disk spanning \(e\): its two radial \(ZW\) sides coincide.

Perform this operation at \(Q\) on the calibration \(a_0\). The two occurrences of its germ separate the two data lists in the rotation, so every data \(a_i,b_i\) is now a pair of parallel edges from one true \(QW\) direction to the other. Their successive germs at either end bound a small sector containing precisely their private between-germs corner marker among all old markers. At \(H\) all data still use a single true \(HW\).

## The local cancellation

For slot \(i\), compress the pole \(Q\) along the oriented two-edge loop consisting of \(a_i\) followed by the reverse of \(b_i\); orient the two bands from the first list to the second. Its two triangular faces share the two different \(QW\) sides and have distinct material rim edges \(a_i,b_i\). Apply the four-tetrahedron double-cone disk insertion. The two rim visits to \(W\) have disjoint arcs in its sphere link: their central directions are the two different \(WQ\) rays, and their outer ends are the four distinct half-edge directions of the two loops. This separated-corner condition permits the same slit as for a disk with four distinct material corners. The new cone centre \(Z\) has a *bigon disk* \(D_{ab}\) consisting of its two true faces on \(a_i,b_i\). Its two radial \(ZW\) edges are distinct, one for each rim corner.

At \(H\) insert the two-tetrahedron monogon cap on \(b_i\) with centre \(Y\). It supplies a disk \(D_b\) with boundary \(b_i\). The germs of \(a_i\) alternate with those of \(b_i\) in the current \(HW\) rotation. Thus the true face \(HWW(a_i)\) now joins the two different \(HW\) daughters. The four faces
\[
             HWW(a_i)\ \cup\ D_{ab}\ \cup\ D_b
\]
form an embedded disk with boundary precisely those two \(HW\) edges. To see the identified-corner geometry, first attach \(D_b\) to the bigon along \(b_i\). Both old corners at \(W\) become the one boundary corner of a monogon on \(a_i\). Attaching the remaining triangle turns this into a bigon from \(H\) to \(W\). Its two interior vertices \(Z,Y\) are distinct and regular. The five interior edge classes are the two different longitudinal edges \(a_i,b_i\), the two \(ZW\) directions, and the single \(YW\) direction. They are distinct. The resulting parameter vertices map injectively to \(H,W,Z,Y\).

[Fold this embedded bigon](verify_folding_an_embedded_bigon.py). The two \(HW\) daughters become one true edge. The operation adds \(2(4+2)=12\) tetrahedra. Its interior lies at regular points. At the boundary pole \(H\) the link change is supported on a regular disk neighbourhood of a simple arc joining different directions, which preserves the compact-core topology. The two pole cap attachments before the fold kill the words \(a_i b_i^{-1}\) and \(b_i\). Their independence can be tested in the initial surface itself: the original \(2m+2\) band classes are a basis for integral first homology, since the single oriented attaching face has zero cellular boundary. The compact core initially is the surface times an interval. After adjoining the earlier stated relations, the two fresh classes are still successively nonzero. Each cap circle is therefore nonseparating in its current pole link.

## Iteration and closing

In the \(Q\) link, cutting the two chosen arcs splits each of their two endpoints into a direction carrying the small sector and one carrying its complement. The unused data germs all lie on the latter. At \(H\) the alternating order has the form
\[
         a_i\ I\ b_i\ J\ a_i\ K\ b_i\ L,
\]
where \(I,K\) are the two small between-germs sectors and contain no unused packet. The monogon cut at the two \(b_i\) positions opens this rotation into two. Folding at the two \(a_i\) positions rejoins them, keeping the internal order of each oriented interval. On deleting the retired packet and the new cap germs the remaining two intervals \(J,L\) occur once in the same cyclic order. Thus the unused packets retain both their tight sectors and their alternating bank pairs. This argument does not require an order restriction on the data pairs. The opposite-pole fold uses no face at \(Q\), so it preserves the two large \(QW\) directions and their remaining data. Each retired packet also leaves two small true \(QW\) directions, each with one of its original tight corner markers.

Let the calibration edge \(b_0\) wait while all data packets are removed. At \(Q\) its two original germs remain on opposite large directions. At \(H\) the four calibration germs still alternate. Cap \(H\) on \(b_0\); fold the two \(QW\) sides on \(b_0\) using this fresh monogon, then the two \(HW\) sides on \(a_0\) using the original calibration monogon. Each of these last fold disks has two faces. The resulting links are spheres at both poles. The data relations and the two calibration relations kill every loop of the original one-face ribbon graph. Van Kampen and the Poincaré theorem give \(S^3\). The calibration costs \(2+2+8+8=20\), and the data cost \(4+2+12=18\) per pair.

The [native verifier](verify_calibrated_two_rail_suspension.py) checks true directions for every still-unused edge at every step, the tight corner tags on the small rays, and the exact tetrahedron and homology counts. Its `--recognise` option checks the resulting sphere in Regina. Its `--all-orders` option counts distinct unmarked isomorphism signatures across the input bijections.

In the bare marked-corner construction all six width-three inputs gave the same unmarked 234-tetrahedron signature. All 24 width-four inputs gave the same unmarked 292-tetrahedron signature. Each of these thirty outputs passed sphere recognition, as did the width-nine, seed-710 output with 582 tetrahedra. The small rays in these instances retain one corner marker each. Recovering the matched pairs from modified or more heavily populated small rays requires an additional construction.
