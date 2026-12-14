# A material matching of two facial orders after four compressions per slot

For any permutation \(p\) on \(m\) letters there is a triangulation with \(180m\) tetrahedra, two ideal vertices of genus \(m\), and a material matching on two consecutive runs in the rotation of a single edge. The matching reads \(p\). The construction starts with both poles of genus \(3m\) and installs the matching during \(4m\) nonseparating pole compressions. The surviving edges available for a further filling have explicitly determined incidence classes.

## The initial surface

Use a one-vertex oriented ribbon graph. Upper case denotes the opposite dart of the corresponding lower-case band. In the vertex rotation at \(W\), first put the following block for each \(i=0,\ldots,m-1\), then append the separate run \(Y_0,\ldots,Y_{m-1}\):
\[
 B_i\ d_i\ g_i\ a_i\ s_i\ x_i\ b_i\ G_i\ A_i\ D_i\ y_i\ X_i\ S_i .
\]
Match opposite cases at the same index except for \(y_i\), paired with \(Y_{p(i)}\). Face successor means advancing one place in the vertex rotation after taking the mate. Its cycles are the \(m\) bigons \(x_i S_i\) and a main face with these two successive portions:
\[
 \prod_{i=0}^{m-1}(B_i G_i a_i D_i g_i A_i s_i),\qquad
 \prod_{j=0}^{m-1}(Y_j X_k b_k d_k y_k),\quad k=p^{-1}(j).
\]
The surface has one vertex, \(7m\) edges and \(m+1\) faces, hence genus \(3m\). Mark the corner immediately preceding each dart \(v\) by a distinct point \(T(v)\) on its spoke to the face centre. As in the [two-rail suspension](constant-cost-completion-of-a-calibrated-two-rail-suspension.md), triangulate the pentagon of each side by a fan from a different point in that sector. Suspend between poles \(Q,H\). The \(14m\) sectors give \(140m\) tetrahedra. Let \(O\) denote the main face centre.

## A slot and its surviving edges

First cap \(Q\) on every \(g_i\), adding two tetrahedra per cap. This separates the four internal germs \(a_i,s_i,x_i,b_i\) from the global true direction \(QW\). The resulting direction for the four germs is private to slot \(i\). At \(H\) all the slots still share a common direction.

Process the slots in index order. Cap \(Q\) along the two-edge curve \(a_i b_i^{-1}\), whose two darts have distinct common endpoints in the link. Cap \(H\) on \(b_i\) and fold its two \(HW\) edges using the four-face disk on \(a_i\) supplied by those two caps. These are exactly the separated-corner slit and the embedded return disk of the two-rail suspension. Their costs are 4, 2 and 12. On the private \(QW\) direction the small resulting sector now runs from \(a_i\) to \(b_i\) through \(s_i,x_i\). The two ends of that sector contain \(T(s_i)\) and \(T(b_i)\). Insert a two-tetrahedron pillow between the two true faces \(QWT(s_i)\) and \(QWT(b_i)\) sharing that numerical \(QW\). The transverse edge of the pillow is the desired material edge \(T(s_i)T(b_i)\). The two interior germs \(s_i,x_i\) are on one of its two split \(QW\) directions. At the other end of \(s_i\), the germ \(S_i\) is on the global direction.

Cap \(H\) on \(s_i\) at cost 2. Use its monogon and the face on \(s_i\) to fold the two just-described \(QW\) directions together, at cost 8. This returns the germ \(x_i\) to the global \(QW\). Finally fold the two \(HW\) directions along \(g_i\) using its original cap, at cost 8.

For the rotation check, write an alternating row as \(a I b J A K B L\). Capping one band and folding via the other restores one direction with the four intervening intervals in cyclic order \(I,L,K,J\), with their internal orders preserved, after omitting retired germs. Applying this rule to \(a_i,b_i\) leaves the \(g_i,G_i\) germs alternating with \(s_i,S_i\), so the final fold joins distinct \(HW\) edges. All other unspent slot blocks lie in the same outside interval and each keeps its order. In the \(Q\) link the small sector of the original global direction runs from \(B_i\) through \(d_i\) to \(A_i\) after the first calibration cut. Its surviving \(d_i\) germ has its own direction, while \(D_i\) stays on the global one. Neither of the last two folds involves either facial marker. Each source or destination point retains its original spoke to \(O\). None of the operations opens a face containing the true edge \(QO\).

The compact core initially is the genus-\(3m\) surface times an interval. Its first homology has the band generators with the independent relations \(x_i=s_i\) up to orientation, from the small bigons. The main face relation is dependent. The added cap classes in each packet are \(g_i,a_i-b_i,b_i,s_i\) with consistent band orientations. They are independent successively modulo all earlier ones, so the cap curves are nonseparating in their respective pole links. The two-face pillows and embedded bigon folds preserve compact-core topology. The only ideal vertices at the end are \(Q,H\), both of genus \(m\), and the remaining first homology is \(\mathbb Z^{2m}\). The tetrahedron count is \(140m+2m+(4+2+12+2+2+8+8)m=180m\). Every \(x_i,y_i\) has both ends on the same global \(QW\), while the \(d_i\) each have one end there and one on their separate private direction. At \(H\) all three families still have their two ends on a single true \(HW\).

## Reading the matching

Mark \(QO\), its orientation and starting position in the angular order, and the vertices in each of the two readout runs with two different colours. There is exactly one edge between the two marked sets per slot. The original pentagons have no edges from one \(T\) to another. Each designated pillow adds its own transverse edge; each cap or fold uses only its pole, \(W\), and the indicated cap centres. The two readout colours therefore induce exactly the printed matching in the final edge graph. In the filtered rotation of \(QO\) the first run is ordered by \(i\), the second by \(p^{-1}(j)\). Following the edge from the \(i\)-th source gives the \(p(i)\)-th destination. These decorations cost \(\exp(O(m))\) possibilities on a given triangulation, giving at least \(m!\exp(-O(m))\) unmarked ideal triangulations of size \(180m\). An extension to closed spheres needs a filling that retains these vertices, edges and their grading.

The [native replay](verify_two_order_archive_on_calibrated_suspensions.py) runs all four compressions per slot, tests the degree classes of the remaining edges and reads the permutation back from the material matching. Its optional `--all-orders` reports the number of distinct unmarked signatures for the requested width. The [closed two-rail baseline](constant-cost-completion-of-a-calibrated-two-rail-suspension.md) has a different readout and separate signature counts.

At width three the native replay reads all six permutations correctly and gives six distinct unmarked signatures with 540 tetrahedra each. At width four it reads all 24 permutations and gives 24 distinct unmarked signatures with 720 tetrahedra each.
