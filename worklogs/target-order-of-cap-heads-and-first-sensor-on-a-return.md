# Target order of cap heads and the first sensor on a return

In the ordinary rooted connector with a single physical \(qv\) edge, the new cap heads \(H_i\) occur around \(qv\) in the cyclic order of the **target stations** \(B_i\). One marked starting germ and an orientation fix the linear order. If the payload sources lie in disjoint sensor islands and their targets are outside, the first sensor encountered on the tree return from **source to target** always gives the source island. These two facts associate an ordered target to its source group without a source-mark pillow. Other sensors can occur twice or more on the same return. [Native port and return checks](verify_connector_qv_and_reversed_islands.py)

## The physical target germ

Use the fixed 76-cell packet, the rooted head \(v,q,a,v\) and private tree returns; add no mark cutting \(qv\). For a station at original position \(p\), follow the \(qv\) direction from the incoming exterior facet \((8p-1,3)\) to the outgoing exterior facet, with indices cyclic on the stock. Retain only the numerical \(qvD\) germ and the \(Gqv\) head facet on which the cap will be inserted. Include the entrance and exclude the exit when listing events.

| Station interval | Original exit, also the new exit | Events in the replacement |
| --- | --- | --- |
| Source \(a\) | \((8p+4,3)\) | None |
| Adjacent numerical station \(d\) | \((8p+4,3)\) | \(qvD\) |
| Target \(b\) | \((8p+4,3)\) | The \(Gqv\) head at the entrance |

These are identities of characteristic ports. Each follows by successively crossing the other face containing the current \(qv\) edge in the fixed packet. Consequently the identities persist when the three ports are put in a larger exterior. For the cap head, the two characteristic tetrahedra \(G,q,v,H_i\) attach to the two banks of the target facet and to each other across \(qvH_i\). They insert exactly one \(H_i\) germ at that position. The rest of the cap contains no \(qv\) edge. The other virgin station intervals continue in their previous order. [Fixed packet](connector_three_packet_replacement.py) · [Cap fan](verify_spent_paths_direct_crossed_lunes.py)

This also evaluates the alternate proposal of inserting a pillow between \(qvD_i\) and \(qvH_i\). Its two cut positions on the current circle are the original numerical slot \(d_i\) and the original target slot \(b_i\). The move replaces that circle by its two cut intervals closed as daughter circles. The packet and all ordinary rooted caps preserve the stock intervals on each daughter. Thus every collection of such pillows that is actually executable, whether installed immediately or at the end, has noninterleaving chords on the original circle. This necessary condition allows at most Catalan many perfect matchings of fixed cyclic slots. When all numerical slots lie on one arc and all target slots on its complement, only the matching pairing the two arcs in opposite boundary orders satisfies it. Earlier splits can also affect the common-\(qv\) hypothesis of the sphere construction. [Relative topology of the packet](topology-of-the-three-packet-connector-for-every-exterior-order.md)

## Reversed islands

Use disjoint marked intervals of the initial \(Gv\) stock. Each interval contains the source and adjacent numerical slots of \(r\) payloads. Put all payload target slots outside the intervals. First install one ordinary sensor bounding each interval, then perform the payloads in any order. Use the unmarked private-tree construction throughout. The actual tree cut endpoints for payload \(i\) are in the original **numerical interval** \(d_i\) and target interval \(b_i\): the source end of the cap, whose triangle uses the material vertex \(A_i\), lies in the \(d_i\) sector. The following crossing counts use \((d_i,b_i)\). Replacing \(d_i\) by the combinatorial source position \(a_i\) in an interleaving test gives the same answer only when no other tested endpoint lies between the adjacent pair. [Angular source-sector trace](target-island-sensors-and-source-marks-on-the-connector-tree.md)

Fix a sensor \(s\). Immediately after its installation, mark its inside tree node 1 and its outside node 0. More generally, label a node by the parity of the number of edges of colour \(c_s\) between it and an outside reference. A later path split gives both copies of a node the old label. New source bridges of other colours join copies with equal labels. In particular every copy of a different sensor edge has both ends on the 0 side for \(s\), since the initial islands are disjoint. All virgin buds keep their labels. A payload starting in \(s\) begins at a 1 node and ends at a 0 node. Its first sensor edge must therefore have colour \(c_s\). It traverses \(c_s\) an odd number of times and every foreign sensor an even number. The outbound order here is the tree portion of the slit polygon after the three head faces. [Rooted tree construction](returning-through-private-bridge-directions-on-the-connector-cusp.md)

For the following estimate, take the cyclic order of virgin buds to be the circular stock order, read with a consistent orientation at every step. The path split is the ribbon-tree operation that duplicates its two sides, attaches each incident branch to its original side, and reconnects the copies at the source. Indeed it can be drawn in the old thickened tree, a disk, using parallel copies of the path and a short new edge at its source. It keeps the surviving buds in their cyclic order on the boundary of that disk. When a payload colour \(c_i\) is born, deleting its new bridge separates the buds in the two open boundary intervals between \(d_i\) and \(b_i\). The binary labels of these intervals pull back through all subsequent splits by the same rule as above. Hence a later path \(j\) traverses \(c_i\) an odd number of times exactly when \((d_i,b_i)\) and \((d_j,b_j)\) interleave.

If \(i\) was born inside sensor \(s\), the two ends of every copy of its bridge \(c_i\) have label 1 for \(s\). A later path \(j\) from a different island has label 0 at both ends. When its chord interleaves the chord of \(i\), it traverses at least one \(c_i\) edge and consequently traverses at least two \(c_s\) edges. Charge that interleaving pair to \((s,j)\). At most \(r\) earlier payloads can give the same charge.

## Cost of retaining every sensor visit

Assume in addition that the \(m\) source islands form successive groups of equal size \(r\) along one arc, and that all \(n=mr\) targets are on the complementary arc. Let \(V\) be the total number of **occurrences** of sensor edges over all payload returns. For every write order the previous charging argument gives
\[
 K_{\rm different}\le r V/2.
\]
Here \(K_{\rm different}\) counts interleaving chord pairs from different source groups. Read the source arc in boundary order and the target arc in reverse boundary order, so interleavings are inversions of the source-to-target bijection.

Any assignment of source groups to ordered targets with \(V\le Cn\) has \((r!)^m\) refinements specifying individual sources. All refinements have that same intergroup inversion count. They each add at most \(m\binom{r}{2}\) intragroup inversions, irrespective of whether that particular refinement satisfies the visit bound. The number of permutations with at most \(k\) inversions is at most \(\binom{n+k}{n}\), by the inversion sequence and stars and bars. Taking \(k=\lfloor(C+1)nr/2\rfloor\) shows that the number of assignments with at least one such history is at most
\[
 \frac{\binom{n+k}{n}}{(r!)^m}
 \le \left[e^2\left(1+\frac{C+1}{2}\right)\right]^n .
\]
The estimate uses \(r!\ge(r/e)^r\) and is uniform in the common group size. It bounds the strategy of paying for every sensor occurrence in these reversed islands. Preserving only the distinguished first sensor incidence after compression has a different cost. The first-sensor rule specifies which incidence that construction would have to retain.

## Counting with only some adjacent pairs of sources

Suppose \(A\) of the \(n!\) bijections from linear source positions to numerical target positions produce spheres of size at most \(T\). Assume a marking with at most \(d^T\) readings per sphere recovers the numerical target list and an unordered family of \(k\) disjoint pairs in that list. For each pair its two sources must have been consecutive on the original source list. Which \(k\) adjacent pairs survive may depend on the input. The sphere need not remember their source positions, orientations, or order among the other pairs. Then
\[
       \sum_{N\le T} S_N \ \ge\
       \frac{A}{d^T\,2^k(n-k)!},\qquad 0\le 2k\le n .
\]

Indeed fix one output reading and contract each of its \(k\) target pairs to a block. There are \(n-k\) distinct objects. Ordering the objects and orienting each block specifies the entire source-to-target bijection. This gives the stated upper bound on the number of inputs per reading. If more than \(k\) pairs survive, retain the first \(k\) in order of smaller target member. A root and orientation on a cyclic target list cost at most \(2n\) readings, absorbed in the marking factor when \(T\) is at least linear in \(n\). For cyclic sources one may instead multiply the fibre bound by \(n\) by choosing a starting position.

In particular if \(A\ge n!\exp(-O(n))\) and \(T=O(n)\), then the logarithm of the cumulative sphere count is at least \(k\log n-O(n)\), since \(n!/(n-k)!\ge(n/2)^k\). Just \(k\asymp n\log^* n/\log n\) such pairings would give the iterated-log gain. This estimate concerns the observable pairs after the sphere filling. In a construction with a common sensor, two surviving printer traces joined in one available angular sector could mark a pair. A new construction still has to exhibit enough such disjoint connections and pay for their incidences.
