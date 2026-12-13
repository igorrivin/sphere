# An adjacent connector and short fillings on its torus link

Two native station edges can share a connector whose original numerical position is later removed. If the targets retain their positions, the length-two path through that connector records their pairing. This works for both permutations of two pairs and all six permutations of three pairs, including the matching in which every pair crosses every other pair in the original circular order.

## Construction and cost

Use the square-page book with poles \(q,G\) and helpers \(u,v\), and take \(3n\) stations. The first \(2n\) occur as adjacent pairs \(A_i,D_i\). The next \(n\) stations are \(B_1,\ldots,B_n\). For a permutation \(\pi\), the two target stations in the \(i\)-th operation are \(D_i,B_{\pi(i)}\). The station \(A_i\) supplies their common connector. Begin with \(24n\) tetrahedra. The following description is conditional on the indicated native incidences and filling. The two verifiers test these conditions at every stage of their examples.

1. Write the actual edge \(A_iB_{\pi(i)}\) across the \(qG\) diagonal and recover its numeric endpoint using \(Gu\). This uses 22 tetrahedra. Use the independent \(uv\) diagonal at the same \(A_i\) to write \(A_iD_i\), with the shared first-pole direction \(uq\) and the second-pole helper \(G\). This uses 26 tetrahedra. Only the adjacent pair needs the same physical \(vG\) direction for the second operation. The two marked edges both have degree two. [Endpoint recovery](recovering-the-station-edge-after-folding-the-common-direction.md)
2. Use the four triangles of the two square pages immediately bordering \(A_i\). In their abstract disk the two boundary paths are \(u,G_0,v\) and \(u,G_1,v\). The corners \(G_0,G_1\) have the same ambient vertex and distinct incident edges to both \(u,v\). All other edges are identified exactly as in the abstract disk. Slit the four faces and cone each bank over the sphere obtained by capping the abstract disk with four triangles. In each cone pair the cap triangles by reflection taking \(G_0\) to \(G_1\) and fixing \(u,v\). This adds sixteen tetrahedra. The implementation checks the physical edges, continuations of both banks, and vertex links. In the tested instances the result has a single ideal vertex at \(G\) with torus link. Of the two daughters of \(q\), one retains the original \(qu\) rim order with exactly the peeled connectors removed.
3. Take a simple cyclic edge path of length \(\ell_i\) in the torus link of \(G\) and slit the incident faces. Insert two fans of \(\ell_i\) tetrahedra, compressing the link along this slope. A slope giving \(S^3\) and preserving the remaining station gates is needed. The sphere test in the verifiers is Regina's native recognition. In the second fully interleaved write, the four-step slope used for the nested writes has no continuation on the prescribed material edges. A five-step slope works. Its two appearances of \(v\) use different physical \(Gv\) edges.

If these operations succeed on all \(n\) pairs, the total volume is exactly

\[
N=88n+2\sum_{i=1}^n\ell_i.
\]

The input order on the \(qu\) rim gives the relative order of every \(D\) and \(B\). A finite vertex colouring by the three station roles and other, along with the two ends of this edge, suffices to read the recorded matching whenever the only edges between stations are the prescribed two per connector. Each unmarked \(N\)-tetrahedron complex has at most \((4N)^2 4^{4N}\) such markings, with another linear factor if a choice of physical edge is necessary. Consequently, a verified family of \(n!\) matchings with worst-case volume \(o(n\log n)\) would give a superexponential subsequence after forgetting these marks and pigeonholing the sizes. The same conclusion holds for a subfamily when the logarithm of its cardinality dominates its worst-case volume.

## Finding and shortening the cap

A nonzero mod-two dual cocycle on a one-cusp manifold with first mod-two Betti number one gives a two-sheeted covering of the cusp link. In the dual cellulation set the cocycle to zero on a spanning tree and impose parity zero around every primal edge. To evaluate a cusp edge, choose a representative tetrahedron at each endpoint direction. Traverse the star of each corresponding physical edge to reach the tetrahedron containing the cusp edge. The resulting change of sheet is independent of the path around this star because the dual cocycle sums to zero around it. A cusp loop switching sheets is a candidate for filling. Breadth-first search between the two lifts of the same allowed direction finds a shortest such walk from that basepoint. The verifier tries the projected simple cycles in length order, checks the filling, and checks the still-unused adjacent pairs. The parity test by itself does not recognize a sphere.

The effect of a cap on future distances is explicit. Cutting the torus on its simple nonseparating cycle produces two copies of that cycle. Each copy receives its own conical disk in the new sphere link of \(G\). Thus any two directions represented on the *same bank* of the former cycle are at distance at most two through that bank's cone tip. The two new tip directions are generally physically distinct. The existence of these shortcuts is exact, but controlling their banks over a long sequence is necessary to deduce a bound on total cap length.

For three pairs the moving-cusp verifier recognizes six non-isomorphic unmarked spheres. The following cap lengths are for the implementation's deterministic choices. The entries of \(\pi\) use zero-based indexing.

| \(\pi\) | Cap lengths |
|---|---|
| 012 | 3, 5, 7 |
| 021 | 3, 5, 5 |
| 102 | 3, 3, 7 |
| 120 | 3, 5, 3 |
| 201 | 3, 3, 5 |
| 210 | 3, 3, 3 |

On the fully interleaved five-pair input the same search in an exploratory run returned lengths \(3,5,7,7,7\). In particular the cost of every later crossing need not accumulate separately. A uniform sublogarithmic average bound for a factorial-sized family, or a different inequality giving the same count-to-volume gain, still needs a proof.

The computations are in [the two-pair verifier with explicit slopes](verify_adjacent_connector_cusp.py) and [the dual-cocycle cap search](verify_short_caps_on_the_connector_cusp.py).
