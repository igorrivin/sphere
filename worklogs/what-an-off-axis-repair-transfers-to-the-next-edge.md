# What an off-axis repair transfers to the next edge

The off-axis station writer can keep its single physical \(qG\) edge and return the two active \(GW\) edges to one. In a two-slope repair that uses the far \(WX\) direction, a short filling actually achieves this. It transfers the entire old partition of the unvisited stations to \(WX\). Below is a geometric test that applies independently of the cap triangulation and of the local receipt edge.

## Station witnesses for the two repair slopes

Consider an ordinary sphere in which the relevant virgin stations \(s\) have the four faces
\[
 qGs,\qquad qXs,\qquad WGs,\qquad WXs.
\]
For each station the faces agree at their three pairs of shared station edges along the quadrilateral. The axes \(qG,qX,WX\) used by these stations are each physically common. The \(GW\) axes form two nonempty groups or wings. Rejoin the two \(GW\) axes by an orientable crossed lune at two other station faces, so that the tips of the gates are different from the witnesses below. The new cusps are \(G,W\).

For any virgin \(s\) in the first wing and \(t\) in the second, the four faces at each of them form an eight-face disk spanning the two old \(GW\) edges. The crossed-lune theorem identifies the new compact exterior with \(T^2\times I\). The disk's boundary edges are identified by their endpoints in the new table; truncation gives a properly embedded annulus with boundary curves
\[
  \lambda_G=(W,s,q,t),\qquad \lambda_W=(G,s,X,t).
\]
Both are essential: each meets the corresponding bigon of the doubled lune gate once. This is the [physical spanning disk and peripheral intersection calculation](crossed-lunes-on-an-unknotted-two-edge-circle.md) applied with \(G,W\) as the cusps.

Suppose a filling curve at \(G\) uses none of the four displayed directions on its boundary torus, and a filling curve at \(W\) likewise avoids its four displayed directions. Each curve is disjoint from its end of the witness annulus. Every simple essential curve disjoint from an essential curve on a torus is parallel to it. The two fillings would therefore have the same slope across the product; they cannot give \(S^3\). This remains true if the first compression has already been done in a different chart, provided the other trace of the annulus is still present with its original slope. Filling the first end parallel to the trace gives a solid torus with that trace as its other peripheral meridian.

It follows that a pair of simple cap cycles which avoids **all four axial directions** (at \(G\) these are \(W,q\), at \(W\) they are \(G,X\)) must touch at least one of each opposite-wing pair of virgin stations in order to fill to \(S^3\). Thus it touches *all* the stations in at least one wing. If the wing sizes are \(r_1,r_2\), at least \(\min(r_1,r_2)\) distinct station incidences are required, counting the gate stations separately if they were initially included. Enlarging a local neighborhood of the recorded endpoints by a bounded number of guards cannot avoid this condition while two unvisited witness stations remain. Rearranging the pair receipt within that neighborhood has the same limitation whenever the witness faces and radial directions stay intact.

## Exact transport of the partition

Keep the \(G\) cap away from \(W,q\) and all virgin stations. Suppose the \(W\) cap avoids the direction to \(G\) and all virgin stations, uses the common direction to \(X\) once, and the two fillings yield \(S^3\). Assume the first cap keeps the \(W\) trace and the old \(WX\)-to-station incidences, as it does when it omits the true vertex \(W\). For every opposite-wing pair the \(G\) cap is parallel to \(\lambda_G\); the \(W\) slope must consequently have algebraic intersection \(\pm1\) with \(\lambda_W\). The two curves on this end can meet only at the common physical \(WX\) direction, as the cap avoids all three other vertices of the witness quadrilateral. A small smoothing there is transverse with nonzero intersection exactly when the two station half-edges are on opposite sides of the cap at \(X\). Therefore every untouched station from the first wing lies on one bank at \(X\), and every untouched station from the second wing lies on the other. The cap splits the old \(WX\) direction along these banks; the \(WX\) partition on the surviving data is **exactly** the old \(WG\) partition, up to exchanging its two parts.

At the beginning of a main \(qG\) write the two candidate axes already have a short unknot certificate without \(WX\). They are daughters of the immediately preceding ordinary \(qG\) lune on two guards. The two copies of either guard face share the \(q\)-station and \(G\)-station edges and have the two distinct daughter axes as their remaining sides, hence form a two-face spanning disk. A subsequent main write can consequently be meaningful even with a changed far edge. Reusing that far edge for another cheap repair requires its actual station partition.

## Native check

[The verifier](verify_off_axis_wing_transfer.py) performs a main write, rejoins its \(WG\) wings on the two source guard stations, caps \(G\) along a two-edge guard bigon through neither axial pole, and caps \(W\) on the triangle through the source, target and \(X\). It recognizes the product, solid torus and final sphere in succession. It compares the complete partitions on virgin station vertices before and after the repair, in three different sizes, and checks the three other registers each carry a single common direction. This is a constant-price transfer of a numerical partition between physical edges.
