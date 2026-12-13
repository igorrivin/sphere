# Recovering the station edge after folding the common direction

The ten-tetrahedron write puts an edge between chosen stations \(a,b\). Folding its four triangular faces \(qcu,qcu,qca,qca\) restores the shared edge \(qu\), but separates the corner of \(a\) on the old ordered rim from the endpoint of the recorded edge. There is a way to put this endpoint back on the original station with zero additional tetrahedra after the fold. The operation uses the two copies of the auxiliary vertex \(c\).

## How to rejoin the endpoints

Use \(G\) for the second pole of the write. After the fold, write \(a_0,a_1\) and \(c_0,c_1\) for the two pairs of daughter vertices. The rim sees \(a_0\), while \(a_1 b\) is an edge. The two sets of old tetrahedron corners track these identifications independently.

The following operation on vertices \(x,y\) is available when faces \(Pwx,Pwy\) use the same physical edge \(Pw\). Insert a triangular pillow by a 0–2 move between these two faces and contract its new degree-two edge \(xy\), provided the contraction is legal. This consumes the common direction \(Pw\) and identifies the original vertices \(x,y\). It also identifies the two old edges to \(P\) from the tips in the selected faces. To see this, look at their corners in either of the two inserted tetrahedra before contraction. They are the sides \(Px,Py\) of the same triangle \(Pxy\). The analogous identification holds at \(w\). The operations insert and remove two tetrahedra.

1. Apply this operation to the faces \(Gu c_0,Gu c_1\) when they use the same physical \(Gu\). This joins \(c_0,c_1\) into a single vertex \(c\) and identifies the two incident edges to \(G\).
2. In the square cap on the \(G\) side there are faces \(Gca_0,Gca_1\). The first operation places their corners on the same physical \(Gc\). Apply the operation again on that edge. It joins \(a_0,a_1\).

Now the original station on the rim is the endpoint of the degree-two edge to \(b\). The tetrahedron count is \(10+12=22\). The \(qu\) directions stay together, and the two sectors of \(Gu\) become separate edges. These conclusions require the stated incidences and the two legal contractions. They can be checked on the resulting face pairings, without using simplex descriptions or remembering an external matching.

## Interleaved pairs on a square-page book

Use \(2k\) square disk pages on one binding, with vertices in cyclic order \(q,u,G,v\). Alternate the diagonal \(qG\) with \(uv\). Cone the four faces bounding each consecutive sector from an interior site, taking the sites of the even sectors as the \(k\) stations. There are \(8k\) tetrahedra. This is the disk open book of \(S^3\). An explicit model uses the disk pages of constant argument of the second coordinate on the unit sphere in \(\mathbb C^2\), with binding where that coordinate vanishes.

The second helper \(v\) is available on both sides of the first write. For each \(c_i\) use its private \(qG\) edge shared by faces \(qGc_i,qGv\). A 0–2 move there exposes a face \(Gvc_i\) on the old \(Gv\). The two such exposures cost four tetrahedra. If the exposed faces use the same physical \(Gv\), perform the two endpoint joins above, first on \(Gv\), then on \(Gc\). This write costs 26 tetrahedra and leaves \(qu\) joined even when the two \(Gu\) sectors differ.

The companion verifier checks the chords \((1,5),(2,6)\) on the ordered rim at \(k=7,8,12\), independently interchanging the two poles and the two helpers. At every stage it tests sphere recognition, the legality of both contractions, the cyclic station orders on both first-pole helper edges, and the gates at every unused station. The complete set of edges having both ends among the stations consists of exactly the prescribed degree-two edges. A single colour suffices to distinguish the station set when reading this assertion, and the two named poles and two named helpers require a constant number of marked vertices.

There is also a third direction available before the book uses up these common edges. The \(uv\) page diagonals supply another set of wing gates. After the preceding writes have separated \(Gu,Gv\), the edges \(uq,vq\) are still joined. Use \(u,v\) as write poles and \(q\) as the common helper. For example, on twelve stations the three chords \((0,6),(1,7),(2,8)\) cost \(22+26+22=70\) beyond the 96-tetrahedron book. Each new chord crosses all the preceding chords in the order along the same \(qu\) rim.

For the counting application the outstanding cost is the reuse of a separated helper edge. The endpoint joins establish how to keep the station identities and the edge joining them through the fold. Each such pair still leaves a side edge of the book separated. An unbounded sequence would require further common directions or a way to repair the side edges sufficiently cheaply.

The relevant implementations are [the common-direction write](verify_common_direction_crossed_writes.py), [the disk fold](verify_folding_an_embedded_bigon.py) and [the station-edge verifier](verify_recovered_station_edges.py).
