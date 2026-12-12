# A two-ended registered splice through a shared triangle

A four-tetrahedron receiver registers both ends of an arbitrarily long two-lane strip. One extra triangle per selectable page suffices to keep all of its ranks proper. A second strip can be joined at the registered end using two further tetrahedra. The splice can be located from the flagged receiver even after concatenation.

## Why the pages enter the receiver

Write \(Q=A-C-V\) for the binding of a pure strip \(Q*I\), with rail ordered \(s,\ldots,z,x\) and \(z\) immediately before \(x\). The old proper pages are \(ACw\cup VCw\). An attaching disk on the boundary that reaches both \(s\) and \(x\) must meet the boundary of every intermediate proper page in its relative interior. Indeed, if its relative interior misses the page, it belongs to one of its two complementary chambers, and its closure cannot contain the two off-page endpoints on opposite sides. After attaching a ball along this disk, each affected page needs an extension or replacement.

Use the four boundary triangles
\[
             Azx,\quad Vzx,\quad ACx,\quad ACs.
\]
They form a triangulated hexagon with rim \(A,z,V,x,C,s,A\). In particular \(AC\) is one of its interior diagonals. Make the receiving ball from tetrahedra \(ACxT,ACTs\) sharing \(ACT\). Layer \(AxTz\) on \(AxT\), and then \(xTzV\) on \(xTz\). Its four boundary triangles with the indicated names form the same hexagon. Glue the two balls along those whole disks. Both physical ends \(x,s\) now occur in the two distinguished receiving tetrahedra, and both remain on the boundary.

In the resulting ball \(AC\) is interior; \(AT,TC,CV\) are exterior. For every intermediate selectable \(w\) distinct from the neutral \(z\), the disk
\[
             ACT\ \cup\ ACw\ \cup\ VCw
\]
is proper. Its interior edges are the actual \(AC,Cw\) and its boundary is \(A,T,C,V,w,A\). Distinct candidate disks can share the whole triangle \(ACT\); exactly one is cut. Its intersection with the receiver is that triangle. Cutting separates the two named terminal tetrahedra and splits the previously interior \(AC\) into two exterior physical edges on the two shores. The cut separates exactly the two ordered rail portions, including the endpoints on their respective shores.

## A registered foreign suffix

The receiving tetrahedron \(ACTs\) still exposes \(ATs,TCs\). Together with \(CVs\) on the strip they form the terminal disk \(W=(A-T-C-V)*s\). Start with a foreign strip \((A-C-V)*[s,\ldots,u]\). Layer one tetrahedron \(ACTs\) on its end face \(ACs\) with a fresh \(T\). The three indicated faces are now available on that strip as well. Glue the two copies of \(W\), matching their physical vertices. The foreign \(ACT\) is still exterior, as is \(ACu\) on the same foreign edge \(AC\). Layer \(ACTu\) along both exterior triangles. This makes the foreign copy of \(AC\) interior and leaves the far terminal \(ATu,TCu,CVu\) outside.

Every old selectable site on either bank now has a proper three-triangle disk. The two banks use distinct copies of the diagonal \(AC\) and their own interior \(ACT\). Their physical outer binding \(A-T-C-V\) is common, since these three edges were identified on the \(W\) interface. The former seam \(W\) itself is an embedded proper disk. Its \(ATs,TCs\) are the two faces of the flagged receiver tetrahedron, and its third face is the specified terminal \(CVs\) of the source strip. Given the marked receiver and that third incident bank, cutting those three faces exactly recovers the two pieces. In the distinct-site plain strip the edge \(Cs\) on the marked \(TCs\) and the actual common \(CV\) select \(CVs\); in a generalized chart one must keep its specified incidence.

After any ordinary cut the exposed pentagon \(ACT,ACw,VCw\) on each shore has a constant normalization. Layer \(ACTw\) along its first two faces to expose \(ATw,TCw\). Together with the original \(VCw\) these form the standard terminal \((A-T-C-V)*w\). The new tetrahedron count is one per shore. The unaffected side of the cut keeps its remaining physical rail cells.

The receiver additionally has the unconsumed lateral patch \(ATz,VTz\). In the [split clean-prefix registration](writing-a-rank-edge-and-cutting-its-hidden-carriers.md), an opaque cut face pair \(A U_{\rm old}x_o,V U_{\rm old}x_o\) has the same shape under \(U_{\rm old}\mapsto T, x_o\mapsto z\). This is a candidate attachment of the receiver to the historical sheet; its use requires the actual common rim and sheet incidences in that donor.

The [native verifier](verify_two_ended_socket_curtain.py) checked 69 possible rank cuts in separate two-ended strips and 39 cuts in concatenated unequal banks. It checks properness using true edge identities, verifies both balls after cutting, tests the two one-tetrahedron normalizations at every concatenated cut and reverses the marked seam in each of three unequal fixtures. The geometry here gives a single two-ended readout. Repeated use must keep each historical receiver recoverable while handling the two physical interior diagonals and their two registration triangles after a bank has itself acquired older splices. Normalizing the newest pentagon proves the terminal shape and does not by itself supply this induction.
