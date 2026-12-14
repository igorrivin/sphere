# A guarded bulk permutation read on one true edge

Every permutation \(\pi\) on \(p\ge3\) letters has a \(6p+2\)-tetrahedron orientable ideal face table with a single ideal vertex of link genus \(p\). A single oriented true edge \(e_*\) reads both linear orders of the \(p\) distinct matching edges. The guard fixes both cyclic offsets. This reading persists through any sequence of the [two-edge compressions at the ideal vertex](bulk-permutation-on-two-exterior-edge-registers.md) for which the indicated physical four-tetrahedron move is available, including compressions using \(e_*\) as one rim edge.

## The guard face

Start the host with \(C_3*C_p\). The short circle has vertices \(Q,H,d_0\). Write \(b_0,\ldots,b_{p-1}\) around the long circle and put the guard between positions 0 and 1. The two tetrahedra at \(Hb_0b_1\) have distinct opposite vertices \(Q,d_0\). Flip that face. The new \(QHd_0\) face uses the original true \(QH\) and \(Hd_0\) and the new true \(Qd_0\). Another edge with endpoints \(Q,d_0\) already existed. All \(QHb_i,Hd_0b_i\) faces survive. In the \(Hd_0\) rotation the flip inserts precisely one \(Q\) position between \(b_0,b_1\). The donor is identical with short vertices \(Q',D,h_0\) and long vertices \(h_j\).

Open the \(p+1\) book faces on each side. Weld opposite banks at
\[
 QH b_i \longleftrightarrow Q'h_{\pi(i)}D,\qquad
 QH d_0 \longleftrightarrow Q'h_0 D.
\]
The two initial short rails of the working book are \(QH,Q'D\). Each real host radial edge \(Hb_i\) and its matched donor edge \(D h_{\pi(i)}\) occur on just one cut face, with both banks matched to one another. They therefore become a true edge \(e_i\), distinct for every real position. The same argument identifies \(Hd_0,h_0D\) in a separate true guard edge \(e_*\). The endpoint values on the guard are \(H=h_0=h_j\) and \(D=d_0=b_i\), two distinct finite material vertices. At \(Q=Q'\) each input vertex sphere is slit along a star of \(p+1\) arms, leaving a disk. The two boundary polygons have \(2(p+1)\) paired edges in the weld and exactly two vertex classes. Each old leaf joins the ends of one gap at the opposite centre. This identifies all centre directions on each side. This cell decomposition gives Euler characteristic \(2-2p\). The finite vertex links remain spheres as in the transverse weld. At each old leaf the link opens along just one interval and it supplies a disk for the corresponding cut at the opposite binding vertex. Each initial join has \(3p\) tetrahedra and each flip adds one.

## Filtering the actual edge circle

Give the guard an endpoint order \(H,D\) and walk its true edge circle. Each old guard rail was slit exactly once. Its old edge circle became an interval with two boundary occurrences of \(Q\), and the two intervals concatenate into the guard circle under the weld.

On the host interval, each occurrence from \(Hd_0b_i\) has third material vertex \(D\). From the occurrence of the \(H\) endpoint to this third corner runs the true edge \(e_i\). On the donor interval every real occurrence has third vertex \(H\), and from the occurrence of the \(D\) endpoint to that corner runs the corresponding true edge \(e_{\pi^{-1}(j)}\). This uses the actual local tetrahedron corners even when a triangle has two corners at the same material vertex.

Discard all positions whose third corner is neither \(H\) nor \(D\). The filtered circular word consists of one \(D\)-run of length \(p\) and one \(H\)-run of length \(p\). Start each run at its change of type. In its own original numerical coordinates each run reads
\[
                 1,2,\ldots,p-1,0
\]
or exactly the reverse. This is the interval cut at \(b_0b_1\) or \(h_0h_1\). Hence there are at most four interpretations after fixing the oriented guard, even when one allows the two reversals independently. Matching the identical physical edge indices across the two runs recovers \(\pi\). For a table with \(N\) tetrahedra there are at most \(12N\) directed-edge flags if one takes one directed edge per local tetrahedron-edge occurrence. These include a representative for every oriented true edge. Thus the initial unmarked tables number at least \(p!/(48N)\).

A two-edge compression changes the pairings of two \(QHD\) triangles. Their two different \(HD\) sides are rim edges of the cut disk, so those true edges do not split or merge. A compression omitting the guard preserves its circle outright. If it uses the guard, opening its one selected \(QHD\) face and inserting the four cone tetrahedra only replaces that local position in the guard rotation. It preserves the cyclic order of the other positions. Every new position there has third vertex a \(Q\)-bank or the new cone tip. Neither is \(H\) or \(D\). Both filtered runs and their matched side edges survive inductively.

The [native verifier](verify_single_edge_bulk_register.py) reconstructs the two runs from the oriented edge and verifies their exact linear offsets against untouched original flags. For each tested permutation it checks all four bank choices at a first compression involving the guard and a first compression avoiding it. It also follows a sequence of up to four independent rim relations, reading the permutation after every move. Widths three and four complete in these checks and Regina recognizes the resulting spheres. At larger widths the four-step check leaves a completion cost to be determined.
