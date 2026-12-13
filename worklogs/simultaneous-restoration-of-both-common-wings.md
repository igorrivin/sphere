# Restoring both common wing edges after one disk cut

A single local fold can reassemble the two copies of a vertex \(W\) and both pairs of true edges \(OW,xW\) at once. For the four-triangle disk below the restoration adds zero tetrahedra. This allows every unused station in the two-stream sphere to recover its two original common-edge incidences after the first choice. [Sphere host and six-face disks](two-private-pole-streams-with-a-common-link-vertex.md) · [Native incidence and gluing check](verify_simultaneous_wing_restoration.py)

## The four triangles

Let \(O,x,W,Z\) be distinct vertices, with two different true edges \(h_0,h_1\) between \(W\) and \(Z\). For each \(k\), suppose there are actual triangles \(OWZ,xWZ\) using \(h_k\). The two \(OWZ\) triangles must use the same \(OW\) and the same \(OZ\). Require the analogous equalities of \(xW,xZ\). These four distinct triangles form an embedded sphere. The two triangles at \(O\) constitute a disk with boundary \(h_0\cup h_1\), and the triangles at \(x\) form the other disk.

Cut and fold an embedded bigon between two numerical edges \(Ox\) as in the host construction. Assume the bigon meets this sphere exactly in the arc \(O-W-x\) and puts the open edges \(h_0,h_1\) on opposite shores at \(W\). The fold then leaves two vertices \(W_0,W_1\), two copies of the true \(OW\) and \(xW\) edges, and a single \(OZ\) and \(xZ\). Each \(h_k\) now connects \(W_k\) to \(Z\). The same four triangles form an embedded disk with rim \(O-W_0-x-W_1-O\) and interior vertex \(Z\). Checking these latter four-face incidences directly also suffices.

Slit this disk. On each of its two shores pair the \(OW_0Z\) face with \(OW_1Z\), fixing \(O,Z\) and matching \(W_0\) with \(W_1\). Likewise pair the two faces at \(x\) on that shore. On the exposed boundary sphere this is reflection fixing the simple circle \(O-Z_+-x-Z_--O\). Filling a sphere collar by this boundary reflection gives a ball, as in the embedded-bigon fold. The quotient agrees with the original manifold outside this ball. Only four old face pairings change. The images of \(OW_0,OW_1\) are the same material edge, and the images of \(xW_0,xW_1\) are also the same material edge. Both recovered edges have the same \(W\) endpoint. The interior vertex \(Z\) splits. [Embedded-bigon reflection](merging-the-two-pole-edges-across-an-embedded-bigon.md)

A retained station triangle whose interior misses the restoration disk and which meets it only along the rim keeps its face and its flag there. More generally a registered graph disjoint from the disk except at \(O,x\) keeps its incidences. An additional required circular order around a restored edge calls for its own check.

## Where the opposite shores occur

In the one-row-per-job host the two original end caps each supply an old \(WZ\) edge. The joined pillows supply a third. Each occurs with the same \(OZ,xZ\). At \(OW\), suppress the directions except the private gate wings and these three \(WZ\) incidences. The circular word, up to reversal and cyclic shift, is
\[
 A_1\cdots A_n\ h_A\ h_B\ B_m\cdots B_1\ h_* .
\]
The circle at \(xW\) gives the reverse word. Here \(h_A,h_B\) are the old end-cap edges and \(h_*\) is the pillow edge. The ordering can be read from the spare tetrahedra: the two seam sectors at each row's \(OW\) are consecutive across the \(OxW\) face. Removing them exposes one interval containing that row's gate. Splicing rows concatenates these intervals. The two long end caps contribute the old \(WZ\) directions, and matching the short pillow tetrahedra identifies their new \(WZ\) edges. Thus adding rows extends each gate block at both pole circles without inserting additional incidences with this particular \(Z\). The same argument at \(xW\) has the reverse cyclic orientation.

For each choice of one gate in each block, \(h_*\) is on the opposite shore from both \(h_A\) and \(h_B\). Using either old edge with \(h_*\) gives the required restoration. The verifier builds the native \(1\times2,2\times3,4\times5\) hosts, performs all 28 initial six-face folds, checks the post-cut disk from its actual edge and vertex identifications, and performs the second reflection directly on the face pairings. It checks both pooled edges in every unused station and independently recognises a restored three-job example as \(S^3\).

The restoration spends the chosen interior \(Z\). Repetition needs another four-face sphere that straddles the *next* chosen gates and preserves earlier records. In particular, if a proposed spare sphere separates two recorded tips and their material connecting path avoids it, Jordan separation gives a contradiction. Supplying parallel copies before the first operation does not by itself establish the necessary later incidences or the count of distinct outputs.
