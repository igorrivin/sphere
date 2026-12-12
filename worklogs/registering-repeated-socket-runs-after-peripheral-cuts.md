# Registering only the repeated socket runs after cutting the peripheral pieces

Use the [short relative cycles](short-residual-cycles-with-a-material-knot-return.md). The numerical central bank has \(m\) socket sites partitioned into \(c\) peripheral memberships. The sphere after the last cuts can retain this unordered partition at additional cost
\[
          O\!\left(m+E\log(2+\min(c,E))\right),\qquad E=R-c,
\]
where \(R\) is the total number of maximal consecutive runs of equal membership in numerical order. This estimate charges the already supplied return and the old cut-and-cap mesh separately. A member occupying just one long run needs no strand in the sorting port. The construction also works as a separate sphere donor with its own marked numerical bank, joined to the recoverable bank by a fixed-size flagged word.

## One forest in a central ball

On the central side reserve a parallel contour of the source bank with a short spur to each socket. This uses one more side track through each bounded original module. In the two-bank return construction the small neighbourhood of a return arc meets a source socket in a private foot. Put the new track on the other side of the source contour, outside the tangle-replacement ball, and stop its spur at the central face of the foot's outer interface. The tracks and their ball neighbourhood avoid the socket caps and the retained gluing interiors. Their total exterior chart costs \(O(m)\) on the dense standard banks. Equivalently, a separate ball contains a fresh path on \(m\) numbered sites with one spur per site. Its rooted order is the canonical correspondence to the recovered central bank. The latter donor construction suffices for counting even if an existing closed sphere has a particularly inconvenient local mesh. [Physical parallel bank and endpoint charts](longitudinal-surgery-with-a-different-return-matching.md#a-single-ball-beside-both-protected-banks) · [Four-tetrahedron two-donor join](two-tetrahedra-per-letter-in-a-folded-sphere-fan.md)

In a strip beside the ordered bank, merge the tips of each maximal run by a private tree and expose one new tip for that run in its original order. Fans over disjoint intervals or short trivalent combs use \(O(m)\) cells in total. Trees for the one-run members terminate here. The other \(q\) members have run multiplicities \(r_i\ge2\) and a total of
\[
                   R'=\sum_i r_i=E+q\le2E,\qquad q\le\min(E,c).
\]
A linear bank collar exposes the \(R'\) active tips in order, with the inactive trees outside. Stably group the active tips by their membership, assigning one group at a time to a leaf of a binary prefix tree. Merge each final consecutive packet by a tree. These disjoint new trees join the run trees into exactly the desired class trees. The fine tips remain attached to their numerical sockets. Connected components of the marked forest recover the unordered partition, including its singletons. One retained original interface per peripheral piece can anchor that piece to its component if needed. The generic port costs \(O(R'[1+\log(2+q)])\). More precisely the extra cost is \(O(m+\sum_i r_i\log(R'/r_i))\) by the prefix-weighted split; the sum is zero when no group recurs. Any already supplied cheaper relative grouping port can replace the generic one. [Prefix-weighted material class trees](../edge-partition-forest-routing.md#the-cost-for-prescribed-class-sizes)

If the sites in singleton blocks are known, they may first be omitted, at \(O(m)\) cost, and all run counts computed on the remaining sites. Given any prescribed subset of sites one may apply the same operation on its induced order and recover just that subset's restricted partition. The subset itself uses one finite mark per site. At \(E=O(m/L)\) the complete membership record fits \(O(m+(m/L)\log(2+m))\), including any number of isolated runs. Bounding the cycle length by \(L\) permits arbitrarily interleaved runs and gives no such bound on \(E\).

## Exact inventory with a given number of runs

With no upper bound on part size the exact number of anonymous partitions of \([m]\) with \(c\) members and \(R\) runs is
\[
            \binom{m-1}{R-1}\,{R-1\brace c-1}.
\]
The positive run widths are a composition of \(m\). A partition of the \(R\) positions of the run word must place consecutive run positions in different classes. There are \(x(x-1)^{R-1}\) proper colourings with \(x\) available names. Expanding in falling factorials \((x)_c\) gives the displayed Stirling number of the second kind, including \(R=c=1\).

With maximum part size \(L\), sum over all proper anonymous partitions \(P\) of the \(R\) run positions into \(c\) members. The exact count is
\[
       \sum_P [z^m]\prod_{A\in P}
            \left(\sum_{j=|A|}^L \binom{j-1}{|A|-1}z^j\right).
\]
When \(m=cL\) this becomes \(\sum_P\prod_{A\in P}\binom{L-1}{|A|-1}\), with value zero if any factor has an oversized run count. Indeed assigning widths to the runs of a fixed block at total size \(j\) is a positive composition into \(|A|\) parts.

There is a sharper inventory estimate for a fixed unordered profile of the repeated multiplicities. The slot-to-site expansion, the masks of the recurrent groups' run positions, and the identities of the cut positions each cost \(O(m)\) bits. Every remaining run itself defines its consecutive class. On the \(R'\) recurrent slots there are at most \(R'!/\prod_i r_i!\) run words for any fixed naming of the multiset of multiplicities, since erasing the names maps such words onto the anonymous patterns. Their log is at most \(\sum_i r_i\log(R'/r_i)\). Allowing all multiplicity profiles costs at most \(\exp(O(m))\), by the composition bound. Thus for any family with this weighted sum bounded by \(W\), the log inventory is \(O(m+W)\). In particular the run-sensitive geometric upper bound and the corresponding input inventory have the same available scale. The presence of the term \((m/L)\log m\) in a permissible budget does not add extra distinguishable partitions at fixed \(R\).

## Only a forest of correct membership comparisons is needed

Consider the exactly balanced source \(m=cL\), with every block of size \(L\), all partitions equally likely. A sphere of size \(T\) may choose a subset of sites and report a forest on them whose \(s\) edges assert equal block membership. On an \(e^{-Am}\) fraction of the sources, suppose these assertions are true. A fixed forest allows at most \(c^{m-s}\) labelled assignments by selecting one label per connected component. There are \(m!/(L!)^c\ge e^{-m}c^m\) balanced assignments. Every anonymous source has the same \(c!\) namings. Allowing bounded roles on the sphere consequently gives
\[
         \log\sum_{a\le T}S_a \ \ge\ s\log c-O(m+T).
\]
The proof still works if a sphere supplies \(O(m)\) candidate comparisons and the unknown true ones contain a forest of rank \(s\), by masking the edges with \(O(m)\) bits. For the full factorial fixed-knot source one can take the original permutation itself to have cycle type \(L^c\), with identity return. Each balanced partition then supports precisely \(((L-1)!)^c\) cyclic orders. The membership test already counts spheres across these inputs without any cyclic order archive. At \(T=O(mL+(m/L)\log m)\), \(c=m/L\), and \(L=\lceil\log^*m\rceil\), a rank \(s=\omega(m/L)\) gives superexponential growth. Rank \(s=\Omega(m)\) yields the full iterated-log margin at this budget.

For an accurate restricted partition of \(p\) selected sites into \(b\) nonempty groups, its forest rank is \(p-b\), independently of how many runs it has. Suppose an input-dependent selection on an \(e^{-Am}\) fraction always recovers a restricted partition with repeat-run charge at most \(W\). The subset mask, its run composition and the preceding inventory bound allow only \(\exp(O(m+W))\) different reports. Applying the same forest count to each implies \((p-b)\log c\le O_A(m+W)\) if \(p-b\) is a uniform lower bound. Thus adaptively dropping sites can be used with the physical run construction, but its generic run-coding charge alone cannot furnish an unbounded factor on the dense source. A cheaper geometric way to share repeated-run choices, or a different physical list of comparisons, can be tested directly against the rank criterion.


At linear volume there is another scale with a small per-block requirement. Take \(L\asymp\log m\) and use the balanced source itself, so the return is the identity and no corrective port is needed. Then \(c=m/L\). Recovering a forest of \(s\ge\alpha c\log^*m\) true relations, for any fixed \(\alpha>0\), already gives \(\log \sum_{a\le T}S_a=\Omega(m\log^*m)\) at \(T=O(m)\). This asks for only order \(\log^*m\) independent comparisons per logarithmic block on average. The relations may concentrate unevenly among blocks.

Even long lists of candidate relations suffice when their number is charged only for the true forest. If a reading lists at most \(B\) edges containing a true forest of size \(s\), a fixed reading has at most \(\binom Bs\) possible witness forests. The same balanced-assignment proof therefore gives
\[
 \log\sum_{a\le T}S_a\ \ge\ s\log c-\log\binom Bs-O(m+T).
\]
For example \(B\le m^{2-\epsilon}\), fixed \(0<\epsilon<1\), still gives an iterated-log margin at the linear-volume scale just given. Indeed \(\log(eB/s)\le(1-\epsilon)\log m+O(\log\log m)\), while \(\log c=\log m-O(\log\log m)\). The list may be computed from the sphere. Only its decoding ambiguity and the sphere volume enter the estimate. This is a sufficient readout criterion; the run construction supplies its own true forest at the cost calculated above.

The [partition verifier](verify_peripheral_socket_run_counts.py) compares the coefficient and Stirling inventories with direct enumeration, checks the candidate-edge counting inequality, and checks the number of full-cycle lifts of each small balanced partition.
