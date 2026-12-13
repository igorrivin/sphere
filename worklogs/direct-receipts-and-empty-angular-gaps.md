# Direct edges between numbered stations in the connector spheres

A registered high write can print an actual edge from its original numerical source anchor \(D_i\) to its chosen numerical receiver \(B_{\pi(i)}\). The two rows of vertices occur in their original orders in the link of the same true \(qu\) edge. The readout consequently survives later cuts of the \(Gu\) edge originally used to print it.

Use the [paired source islands](reading-paired-targets-after-retiring-a-source-island.md) with decreasing low receivers and an arbitrary order of the high receivers. On a registered high write, use a simple return in the cusp link from its source to its target with the two-edge prefix through its own sensor. Check that the polygon crosses the fresh private disk once at its source. The standard [packet charts](topology-of-the-three-packet-connector-for-every-exterior-order.md) then give a sphere. A cap visiting \(Gu\) retains the individual source and target slots needed below provided the cuts leave the two local printing sectors accessible. This is checked in the algorithm by its actual face and edge incidences.

## The three printing moves

In the fixed packet the structural centre \(c\) has two separate \(Guc\) face germs with the same true \(Gc\) and the material tip \(u\). Use the [subdivided \(uu\) loop](independent-pairing-loops-on-the-gu-rim.md) between these germs on \(Gc\), adding four tetrahedra. This works even if an earlier portion of the cap has put the two \(Guc\) faces on separate true \(Gu\) edges. The loop is created on \(Gc\) and both of its endpoints are the same material \(u\). After subdivision its midpoint \(z\) has two \(Guz\) faces and both contain the same true \(Gz\).

At the source, take the \(GUD_i\) and \(Guz\) triangular flags on its own \(Gu\) rail. Apply a 0-to-2 move to this rail between the two flags. The new edge is \(D_i z\) and one of the internal faces of the pillow is \(GD_i z\). At the target do the same with \(GUB_{\pi(i)}\) and the target \(Guz\) flag. This prints \(B_{\pi(i)}z\) with the internal face \(GB_{\pi(i)}z\). Both internal faces still use the original true \(Gz\): the move divides its axis \(Gu\) and retains the \(Gz\) side of the selected triangular flag. A third 0-to-2 move on this common \(Gz\) therefore creates a single edge \(D_i B_{\pi(i)}\). The three moves add six tetrahedra. The numerical endpoints lie on the original \(qu\) at their respective source and receiver positions. Nothing requires distinct colours for the individual jobs.

Do the usual lower \(V A_i c\) bigon fold, leaving the upper \(GVc\) register open. Use the normal numerical receiver print and the two-fold island reset. Their interiors do not contain \(D_i\) or \(B_{\pi(i)}\). The numerical endpoints and the printed edge persist. Caps of later jobs duplicate traversed radial directions at \(G\), preserving the material base edges. The later local pillow moves have axes \(Gu\), \(Gz_j\), or the ordinary private and receiver axes, and leave old \(D_iB_{\pi(i)}\) edges intact. All visits of future packets to old numerical slots are excluded.

## Permitting cuts of Gu

Immediately before inserting each packet, check its three virgin sites share the true \(qu,Gu,qv\), and that its source and anchor share the true \(Gv\), with the orientations of the ordinary book. To preserve the \(Gu\) requirement at future sites, mark the \(GuX\) triangles for every pending virgin station \(X\) in the cyclic link of their common \(Gu\). A simple return can use any private \(Gu\) direction without affecting the common rail. On the common \(Gu\), permit the incoming and outgoing triangles only when they lie in the same gap between marked flags. Cutting between them then leaves all pending flags on the same daughter. Use the same gap test for the two local station prints. Receipts that have already been printed impose no condition on this angular partition.

This gives a shortest-path algorithm. Fix the two-edge sensor prefix and exclude its previously used directions, the part of the head already traversed, and pending reserved stations. In each search permit only one of the free angular gaps at the common \(Gu\). Internal traversals of private \(Gu\) directions are free of the gap restriction. Breadth-first search gives a shortest admissible simple return, if one exists. Test its incidence with the private disk before filling.

## Cost and counting

For a specific fixed initialization, take \(k+3\) source islands and \(n=2(k+3)\) writes. The first three islands comprise one ordinary landmark and two pilots whose high writes bracket all \(k\) data highs. The verifier fixes their order and the decreasing unregistered low targets. If the \(2k\) data returns have lengths \(L_i\), the resulting size is exactly
\[
  1528+490k+2\sum_i L_i .
\]
The standard base of \(236n+56\) includes two return edges per write and the partial retirement of each island. Each pilot high uses four extra return edges and a four-tetrahedron prefix refan. Both pilots and all data pairs get two additional eight-tetrahedron terminal folds. Each data write gets a four-tetrahedron prefix refan. Each registered high saves the eight-tetrahedron upper private fold and pays four for its subdivided loop and six for its three printed edges. All additional return edges cost two tetrahedra each. These contributions give the formula.

Mark the registered edges and an oriented numerical \(qu\) link with the two coloured blocks of stations. The resulting marked triangulation recovers the permutation. The fixed palette and choice of root cost at most \(\exp(O(N))\) markings at volume \(N\); a pigeonhole over \(N\le T\) costs another factor \(T\). Thus any \(P\) successful permutations with volume at most \(T\) imply
\[
 \max_{N\le T}\log S_N\ge\log P-O(T)-\log T.
\]
In particular a family with \(\log P=\Omega(k\log k)\) and \(\sum L_i=o(k\log k)\) would suffice for an unbounded exponential base.

The [native verifier](verify_direct_receipts_through_rail_gaps.py) tests physical packet charts, actual sector and pillow flags, the single \(qu\) link, and every final direct matching edge. The input \((3,6,1,5,0,4,2)\) yields all seven lows of length two and all highs of length four, at 5,042 tetrahedra. With the `--recognise` flag the output simplifies to a sphere recognized by Regina. The verified local printing move and the reduction to these path lengths do not establish an asymptotic estimate on the lengths.

The following 23-entry input passes the same checks, including sphere recognition after simplification. The direct matching contains 23 edges. All 23 low returns have length two. The high lengths in write order are \((4,4,4,4,4,4,4,4,6,4,6,4,4,6,6,4,5,4,7,4,4,4,4)\). The 46 returns have total length 150, giving exactly 13,098 tetrahedra. Thus the four-edge high return seen at width seven does not describe every successful run of this rule.

```sh
python3 worklogs/verify_direct_receipts_through_rail_gaps.py --recognise \
  12 2 4 10 19 20 7 1 17 16 11 0 3 14 8 22 18 6 15 9 21 13 5
```
