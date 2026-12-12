# From one anonymous partition to a full-cycle knot matching

Take \(m=bq\) ordered knot contacts and a partition \(P\) of the single numerical bank into \(q\) anonymous classes of size \(b\). Write \(F(P)\) for the tetrahedron cost of a ball with that bank on its boundary and a disjoint tree connecting the sites of each class. A marking around one sphere edge has the same cost up to universal factors, including the ambient sphere. [Partition realizations](../edge-partition-forest-routing.md)

There is a single \(m\)-cycle \(\pi\) for which the orbit partition of \(\pi^q\) is \(P\), and a triangulated \(S^3\) retaining the actual original fixed-knot matching by \(\pi\), of size \(O(F(P)+m)\). For **every prescribed** such \(m\)-cycle the bound is
\[
       O\!\left(F(P)+m+m\log(2+b)+q\log(2+q)\right).
\]
The marks are recovered on two ordered banks with their actual contact strands. The starting partition has no names on its classes and specifies no order inside them.

## Constructing the matching and the sphere

The class trees provide a relative port for one permutation whose cycles have exactly the prescribed supports. Take the frontier of a ribbon disk along each tree and cut it at its leaf turns. The remaining arcs take every leaf to its next leaf in that frontier order. The orbit-listing port therefore converts the single numerical shore into \(q\) consecutive packets with the sites of each class in some cyclic order. Both operations cost \(O(F(P)+m)\) and include their end charts. Either orientation of the listing can be used. [Tree-frontier strands](owner-partitions-as-permutation-orbits-and-sparse-packet-integrals.md) · [Listing all orbits in one port](reading-the-orbit-of-a-prepared-permutation-port.md#several-cycles-and-their-independent-powers)

Index the resulting packets by \(0\le j<q\) and their sites by \(t\bmod b\). Send \((j,t)\) to \((j+1,t)\) until the last packet, and send \((q-1,t)\) to \((0,t+1)\). One cyclic shift of the packet order, cabled by width \(b\), and a one-step rotation in one packet give this material permutation at cost \(O(m)\). Its \(q\)-th power is the one-step rotation in *every* packet, and the permutation is a single \(m\)-cycle. Conjugating by the listing gives the promised numerical matching.

A specified \(m\)-cycle with this partition commutes with its \(q\)-th power, so it sends each entire class to another and permutes the \(q\) classes in a single cycle. Use a port for that packet permutation and cable it by \(b\). Within each packet one arbitrary bijection to the corresponding output positions remains. The joint cost is \(O(m)\) plus the cost of the packet permutation and of these \(q\) local permutations together. Stable splitting gives the stated generic price. Feed the resulting actual numerical matching port back through the fixed-knot surgery as an exact return. Every relative orbit is a singleton, the result is \(S^3\), and every original marked contact and its two numerical banks survive. [Cabling with full boundary cost](prepared-strands-for-composition-and-cabling.md) · [Exact-return surgery](longitudinal-surgery-with-a-different-return-matching.md#the-cycle-blocks-in-the-completed-surgery)

In the other direction a relative port for any such \(\pi\) gives one for its power in \(O(m+t(\pi))\) cells by its single orbit listing and a cyclic shift by \(q\). Closing that port with the identity and breaking the orbit circles once gives disjoint class trees beside the numerical rail. Hence \(F(P)+m\) is, up to absolute factors, also the minimum possible \(m+t(\pi)\) over the full-cycle lifts of \(P\). This converse concerns a material numerical port. [From orbit circles to disjoint class trees](owner-partitions-as-permutation-orbits-and-sparse-packet-integrals.md#from-a-partition-to-a-permutation-and-back)

At the smaller linear overhead one can already realize a whole stock of lifts. Fix the one-step cyclic order within each packet given by the first construction. Choose **any** cyclic packet permutation, and for the first \(q-1\) packets choose arbitrary shifts modulo \(b\). On the last packet use the unique shift making the sum one modulo \(b\). The \(q\)-step return is then the fixed one-step rotation on each packet. Different packet permutations or shifts give different numerical matchings. These \((q-1)!\,b^{q-1}\) lifts all cost \(O(F(P)+m+q\log(2+q))\) by a single cabled packet port and disjoint internal shifts. At \(b\asymp\log m\) this is \(O(F(P)+m)\), with \(\Theta(m)\) nats of choices even for the same forest. The richer family below additionally allows all cyclic orders within the packets.

## Exactly how many inputs the partition forgets

There are \((q-1)!\) choices of cyclic successor on the distinguishable subsets forming \(P\). Fix a starting subset by its least site. On the first \(q-1\) successor steps choose any bijections between packets, independently, and choose any \(b\)-cycle for the return on the starting subset. The last bijection is then forced. Following the resulting matching makes \(q\) steps per return and one orbit of length \(m\). Conversely each requested matching has exactly these data. Thus the fibre over every \(P\) has cardinality
\[
       (q-1)!(b!)^{q-1}(b-1)! = ((b-1)!)^q (q-1)! b^{q-1}.
\]
Multiplying by the number \(m!/((b!)^q q!)\) of balanced anonymous partitions gives the full \((m-1)!\) source. In particular the packet orders and the local orders are costed on exactly the same inputs that are counted.

For \(b\asymp\log m\), the extra volume for **every specified lift** is \(O(m\log\log m)\), and forgetting the lift loses \(O(m\log\log m)\) nats out of \(\log((m-1)!)\). Both quantities are \(o(m\log m/\log^*m)\). Even if \(P\) itself has just an implicit ordering from the tree fronts, the first construction already gives one full matching per partition at linear additional cost. An inventory of \(\exp(\alpha m\log m)\) such partitions with \(F(P)=O(m\log m/\log^*m)\) would retain the iterated-log margin after the finite-role cost of forgetting the marks. The outstanding term is the number of different partitions admitting that geometric price. [Partial relations that already suffice](registering-repeated-socket-runs-after-peripheral-cuts.md) · [Sparse seeds for a supplied power](long-orbit-windows-with-one-shared-power-return.md)

The [partition verifier](verify_peripheral_socket_run_counts.py) enumerates all full cycles through eight sites and checks the fibre formula separately for every balanced partition and divisor of the size.
