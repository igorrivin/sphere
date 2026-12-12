# One active sphere chart repeatedly harvests any remaining numerical packet

A single active lookup can retire an arbitrary remaining packet at each step for constant cost. The proof below constructs the whole execution even if the next packet is selected at the last moment. It retains two complete lookups after every harvest. To obtain a sphere count from the number of possible histories, one must also recover sufficiently many associations between different harvests.

Prepare \(m\) disjoint triples \((P_i,y_i,Q_i)\) of consecutive original stations, along with a few extra blank stations. Use the sphere \(C_4*C_{3m+10}\). Name its axial vertices \(q,G,W,X\) cyclically. Declare one initial three-blank interval a dummy run and reserve one guard edge just outside each of its ends. At a general step the active \(G\) link is a suspension on \(q,W\). Along one padded portion of its station circle each consecutive edge has the four distinct axial corners \(q,G,W,X\); \(X\) is the parent of the previous retired run. All unspent numerical triples are consecutive in the active circle.

Choose any unspent triple. Peel the dummy interval and that triple into two run hubs; collect them at \(q\) into \(H\). The two complementary runs each have a guard supplied by its own side of the same dummy interval. Use the [reciprocal normalization](zero-net-reciprocal-coalescence-of-two-run-lookups.md) at those gates to collect the full complement into the new active \(V\). The \(qH,WH\) and \(qV,WV\) readings are single edges. The two new shared diagonals each go from a dummy end to a private endpoint of the chosen numerical packet. Each has the four-link \(q,H,W,V\). No move divides an unselected original triple, so all unspent packets remain eligible, independently of the sizes of the two complementary intervals.

For renewal, choose either shared diagonal. Subdivide it sequentially at nine new blank vertices. Stellar subdivision of a degree-four edge adds four tetrahedra, and the two daughter edges have the same four-link. Use the middle three blanks as the new dummy interval. Use the second-to-third and seventh-to-eighth blank edges as the next two gates, leaving the required spare ends. Thus \(H\) provides a single common fourth vertex at both future cuts. The two run peels cost eight, normalization has zero net cost, and renewal costs 36. For \(m\) harvests the final mesh has
\[
               4(3m+10)+8m+36(m-1)=56m+4
\]
tetrahedra. The [native verifier](verify_single_active_guard_harvests.py) executes all six orders on three packets and a five-packet order \(3,0,4,1,2\). It checks all unspent triples at both working poles after each cut and recognizes the resulting spheres. The cost for five packets is 284.

## Reading the two types of scars

Write the spent left edge as \(l^-l^+\) and the right edge as \(r^-r^+\), in order along the padded chain. In the tested two-run registration the two *second* seam diagonals are \(l^-r^+\) and \(l^+r^-\). The first joins the exterior ends of the old guard, and the second joins its interior ends. Accordingly the old fourth vertex can split into an exterior piece touching the previously harvested numerical site and an interior piece touching the current dummy. The first pair of shared diagonals still joins the current dummy ends to the new numerical packet. Distinguishing all numerical histories would require linking or matching some of the outer and inner records. If a positive proportion of disjoint pairs of original indices could be recovered, their unordered matching alone would suffice for superexponential growth. The direct numerical choice at every step and the linear price are established without this inverse.

## A sparse matching reader would suffice in this chart

The entire original path through \(P_1,y_1,Q_1,P_2,y_2,Q_2,\ldots,P_m,y_m,Q_m\) survives. The only original rim edges spent as reciprocal gates are in the initial blank interval. All later gate edges belong to the new blank chains. Each edge subdivided for renewal is a new interface edge, with one endpoint in the small dummy and one on the chosen packet. In the first round the dummy and the packet are separated in the original circle, and subsequent dummy ends are new blanks. The other discarded diagonals join two working vertices. Consequently we can select the material data path, designate its orientation and read all the original station indices in the final sphere. This requires a finite set of roles; there is no factorial loss from guessing the initial order. The checker tests every path adjacency after every harvest.

For even \(m\), prescribe any perfect matching of the \(m\) indices. Repeatedly harvest the least unused index and then its partner. This fixes a schedule for each matching. Suppose a fraction \(\exp(-O(m))\) of the matchings admit final spheres of size at most \(Cm\) whose data path and a candidate graph of at most \(Km\) edges can be read with \(O(m)\) bits of hints, including all simplex roles. Suppose at least \(\ell\) original partner pairs belong to that graph. The decoder need not identify which candidates succeeded or the order of the successful pairs.

For a fixed candidate graph the possible inputs number at most
\[
                   {\lceil Km\rceil\choose \ell}(m-2\ell-1)!! .
\]
Choose the successful edges and pair the remaining indices; counting overlapping guesses only enlarges the bound. Divide the source stock \((m-1)!!\) by that multiplicity and by the hint count. The logarithm of the number of uncoloured spheres of at most \(Cm\) tetrahedra is at least \(\ell\log m-O_{C,K}(m)\). Indeed the binomial factor is exponential in \(m\) and \(\log (m-1)!!=\tfrac m2\log m-O(m)\). This includes the all-success case with \((-1)!!=1\). Choosing a single size costs only \(O(\log m)\) more.

In particular an iterated-log gain only needs on the order of \(m\log^*m/\log m\) successful disjoint reads. The average extra volume may be as large as \(O(\log m/\log^*m)\) per successful read if the remaining transitions retain their established linear total price. This is a counting allowance for extra markings. The renewal alone does not certify these successful reads.
