# A factorial family read on edges of degree at most 40

Fix \(g\ge1\). There are
\[
                 H_g=\frac{(4g-1)!!}{2g+1}
\]
different matchings of \(4g\) numbered source positions in the construction below. Every marked triangulation uses \(122(4g-1)+24\) tetrahedra, has two singular vertices with links of genus \(g\), and has spherical links everywhere else. One material edge orders the positions. For each matched pair a different edge of degree at most 40 is incident to both of its numbered stations. Subdividing that edge once gives a private midpoint joined to both stations by actual edges. Thus the same factorial count is available with uniformly bounded local cost per mark. The two singular links are the remaining filling problem.

## The local face table

Use the square book of width \(4n+3\), where \(n=4g-1\). For each \(i=0,\ldots,n-1\) the consecutive source stations \((R,A,D)\) are \((3i+1,3i+2,3i+3)\). The target is station \(B=3n+2+\pi(i)\). Begin with the four-station replacement using helper \(u\) and add the four tetrahedra of the two-edge cap on the two source faces \(M,M'\). Regard the two intervening odd spacers at the source as part of the tile. The two source faces of the cap lie in this tile, including the side on the odd spacer between \(A\) and \(D\). The entire filled table can consequently be installed at disjoint source and target positions irrespective of the order in which tiles are installed. It adds 90 tetrahedra. [Four-station table](connector_four_station_replacement.py) · [Native port and link verifier](verify_matchings_on_bounded_degree_book_edges.py)

The following gives the whole angular continuation on the four side edges. Write \(S_-,S_+\) for the source ports preceding \(R\) and following \(D\), and \(T_-,T_+\) for the corresponding ports at \(B\). Numbers count tetrahedral sectors along a passage. Internal circles have no exterior ports.

| Edge | First passage | Second passage | Internal circle |
| --- | --- | --- | --- |
| \(Gu\) | \(S_-\to T_+\), 4 | \(T_-\to S_+\), 12 | 20 |
| \(qu\) | \(S_-\to S_+\), 22 | \(T_-\to T_+\), 14 | none |
| \(Gv\) | \(S_-\to S_+\), 12 | \(T_-\to T_+\), 2 | 14 |
| \(qv\) | \(S_-\to S_+\), 12 | \(T_-\to T_+\), 2 | none |

The verifier traces the actual tetrahedra and checks the endpoints and lengths of every entry. Away from these four side edges each boundary page diagonal occurs on just one port page and continues into a virgin exterior spacer. No two tiles share such a diagonal. An arbitrary sequence of the tables therefore has one exterior direction on each of \(qu,Gv,qv\). On \(Gu\) it switches the source and target continuations at every write. Let \(s\) be the number of resulting exterior circles on \(Gu\).

Here is a link check valid for the whole stock. At a hub, the number of link triangles is the sum of its tetrahedral corner counts. In a closed link its Euler characteristic is its number of directions less half its number of triangles. All corner changes are additive over disjoint tiles. The number of private directions changes by a fixed amount per tile. The only variable contribution at \(G,u\) is the replacement of one exterior \(Gu\) circle by \(s\) circles. For the single tile in the standard book, \(s=2\) and the output is a recognized sphere. This calibrates the additive term to \(-1\) per tile in the two Euler characteristics. Thus both equal \(2-n+(s-1)=1-n+s\). At \(q,v\) the Euler characteristics stay two. The hub links remain connected. All exterior sectors at each pole connect via its unchanged common direction (\(Gv\) at \(G\), \(qu\) at \(u\), and \(qv\) at the other two). Any wholly internal component would also occur in the single-tile reference. Private vertices retain their reference links. Oriented gluings give orientable links throughout.

## Reading the involution using only source stations

Number the \(n+1\) gaps of the source run from \(0\) to \(n\), including an exterior gap at each end. Mark the untouched odd station \(Z_j\) just after even position \(3j\) for gap \(j\). Its two triangles \(qvZ_j\) and \(GuZ_j\) persist. The former gives its rank on the common \(qv\) circle from one marked origin and direction. The latter identifies the true \(Gu\) edge on which its mark lies.

Put \(\alpha=(0\,1\,\cdots\,n)\) and extend \(\pi\) by \(\pi(n)=n\). Starting on source gap \(j\), follow the switched \(Gu\) circle to the next source gap. At source \(j\) the path leaves at target \(\pi(j)\), advances one target position and crosses back to the source assigned to it. It then advances one source position. The wrap at the end of either run uses the corresponding exterior gap. Hence the first return on these marks is
\[
                      \theta=\alpha\pi^{-1}\alpha\pi .
\]
In particular \(s\) is the number of cycles of \(\theta\). Equivalently, insert an extra edge joining the two banks at their ends and view the two ordered banks as the two vertices of a ribbon graph. The first return traverses one sector at each vertex per step. Erasing the extra edge joins the two runs back together. For an ordinary first-return step, the two switches contribute \(4+12\) sectors and the two exterior gaps contribute \(2+2\). A virtual switch at a bank end was introduced when we added the extra edge. On erasing it, the passage from the final source to the first target goes through six exterior sectors, replacing \(2+4+2=8\) sectors. This subtracts two from the orbit through source gap \(n\). The passage from the final target to the first source has ten exterior sectors, replacing \(2+12+2=16\). This subtracts six from the orbit through source gap zero. These exterior lengths follow directly from the spacings: between even positions at distance \(d\) there are \(2d-1\) intervening stock sectors, each containing two tetrahedra on \(Gu\). Here \(d=1,2,3\) respectively. Thus an orbit with two source gaps has degree 40 with precisely these two possible seam corrections.

As \(\pi\) ranges over permutations fixing \(n\), the conjugate \(\pi^{-1}\alpha\pi\) ranges once over all \((n+1)\)-cycles. Select the fixed-point-free involutions \(\theta\) for which \(\alpha^{-1}\theta\) is one cycle. These are the maximum-genus chord matchings on \(4g\) numbered ends. Their exact count is \(H_g\) by the one-face pairing recurrence. No selected matching pairs zero with \(n\), since that would fix \(n\) in \(\alpha^{-1}\theta\). Hence exactly two marked edges have degrees 34 and 38, and all remaining marked edges have degree 40. There are \(s=2g\) exterior circles, so each of the two exceptional links has Euler characteristic \(2-2g\). In the marked triangulation, collecting the two \(Z_j\) on each true marked edge recovers the involution itself. No order on the remote target bank is needed for the inverse. [Exact one-face pairing count](sphere-growth-from-fillings-of-one-maximal-genus-matching.md) · [Two-bank cycle statistic](https://arxiv.org/abs/1111.3061)

## How many midpoint marks must survive a sphere filling?

Suppose each input yields a sphere with \(N\le Cg\) tetrahedra and a fixed finite palette of marks from which \(J\) of its unordered station pairs are recoverable. The value of \(J\) may depend on the input. The remaining pairings have at most \((4g-2J-1)!!\) possibilities, taking \((-1)!!=1\). An unmarked output has at most \(\exp(O(g))\) distinct marked readings. For the uniform input, the entropy bound conditional on its reading gives
\[
 \log\sum_{N\le Cg} S_N
 \ \ge\ \mathbb E\!\left[\sum_{a=0}^{J-1}\log(4g-2a-1)\right]
           -\log(2g+1)-O(g)
 \ \ge\ \mathbb E[J]\log g-O(g).
\]
For the last inequality the sum of the negative parts of \(\log((4g-2a-1)/g)\) over the entire range \(0\le a<2g\) is \(O(g)\), by the factorial bound. In particular it suffices to keep \(\Omega(g\log^*g/\log g)\) midpoint pairs **on average** at linear cost to obtain the proposed iterated-log gain. The conditions still to prove concern which marks actually survive a sphere filling and the cost of that filling. The bounded-degree estimate applies before filling.
