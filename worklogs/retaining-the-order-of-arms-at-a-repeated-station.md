# Retaining the order of arms at a repeated station

An edge rotation can be turned into a separate, readable path for one extra tetrahedron per adjacent pair. A degree-four condition on the intervening rays reduces this price to zero and puts the path in both working links. This applies even when every separating flag in that rotation has the same material vertex.

Let the link circle of a true edge $UJ$ contain a run of flags with tips
$$
 M_1,Q_1,M_2,Q_2,\ldots,Q_{k-1},M_k .
$$
The $M_i$ are distinct material vertices. The $Q_i$ may repeat. At each separator assume its two incident tetrahedra are distinct and its five local vertices $U,J,Q_i,M_i,M_{i+1}$ are distinct. Assume the run has distinct tetrahedral sectors. At the face with corners $U,J,Q_i$, replace the two tetrahedra by three around the diagonal $M_iM_{i+1}$. Take the new tetrahedra to be $M_iM_{i+1}UQ_i$, $M_iM_{i+1}JQ_i$ and $M_iM_{i+1}UJ$. This is a ball replacement with exactly the original triangulated boundary. If another edge has the same endpoints the new diagonal is a separate true edge in this generalized triangulation. At different separators the ball interiors are disjoint, so the replacements need $k-1$ extra tetrahedra altogether.

The $k-1$ diagonals form a simple path that misses $U$ and $J$. Marking its edges and one end reads the entire order after forgetting the tetrahedral flags used to build it. The old $UQ_i$ and $JQ_i$ edges are boundary edges of the replaced ball. In the link of $Q_i$, the old one-edge lookup between their directions can now pass through either $M_i$ or $M_{i+1}$. The two faces at the chosen intermediate arm use the same true $Q_iM$ edge. Thus the new path also leaves a two-step lookup on exactly the requested radial directions at every former separator. All of these statements hold for arbitrary run length.

In the repeated-station experiment, write each next pivot to one common station $J$. At eight arms and at 32 arms the true $UJ$ edge has such a run in reverse priming order. Before the replacements each pivot is joined to its own $M_i$ by a private two-edge path. These paths survive the replacements and meet the new ordered path at distinct, consecutive vertices. This gives a linear-cost numbered inventory without individually naming the pivots. The [native verifier](verify_primed_arm_order.py) checks the true radial edges against untouched exterior flags, the arm order and the separate pivot paths. The edges used as permanent marks still have to survive the subsequent writes that encode the assignments.

## A four-tetrahedron exchange with zero size increase

Assume the particular $Q_iJ$ edge at the separator has degree four, with link circle $U,M_i,G,M_{i+1}$ in that order, and all six local material vertices are distinct. Assume these four-cell supports have disjoint interiors across indices. Exchange its diagonal for $M_iM_{i+1}$. The four new cells are
$$
 M_iM_{i+1}Q_iU,\quad M_iM_{i+1}Q_iG,\quad
 M_iM_{i+1}JU,\quad M_iM_{i+1}JG .
$$
The boundary flags stay fixed. Consequently the very same true edge $M_iM_{i+1}$ is coned by $U$ and $G$, as well as by $J$ and $Q_i$. The tetrahedra containing $J$ on the two sides give the two cones over the triangle $JM_iM_{i+1}$. The old $Q_iJ$ lookup is consumed. The $Q_i$ link has two alternatives from its original $U$ direction to its original $G$ direction, via $M_i$ and via $M_{i+1}$. Either lookup designates an individually numbered arm. A mixture of the two local schemes can retain direct $J$ rays at chosen intervals.

The eight- and 32-arm instances above meet the degree-four condition at every intervening separator. The zero-increase construction gives 532 and 2,020 tetrahedra, respectively. All numbered branches survive. At 32 arms, every one of the 32 possible next targets can be written, in exactly 38 additional tetrahedra, while the entire order and all 32 identifying paths remain. The 32 resulting spheres of size 2,058 also have 32 different unmarked Regina isomorphism signatures. Reproduce this count with `--arms 32 --double-cone --recognise --signatures`. Recognition applies to the archived stock. Each subsequent single write preserves the sphere by the ball replacements in its construction. A full history still needs sufficient branching and a surviving reading after repeated writes.
