# Short residual cycles with a material return on the fixed knot

Use the numerical orders of the two banks to regard the original matching \(\pi\) on \(m\) contacts as a permutation. For every \(1\le L\le m\) there is a **physical two-bank tangle** for a reference \(\tau\) such that every cycle of \(\rho=\tau^{-1}\pi\) has length at most \(L\). If \(d=\sum_C \lfloor(|C|-1)/L\rfloor\), summed over the original cycles of \(\pi\), the tangle costs
\[
                 O\big(m+d\log(2+d)\big),\qquad d\le m/L.
\]
The same \(\tau\) attains both the minimum possible transposition length and the minimum possible number of moved sites. In particular the original longitudinal surgery can have **all** its peripheral pieces bounded by \(L\) mouths. For \(L\asymp\log m\) the return and the whole surgery cost \(O(m)\) on the dense fixed-knot banks. For \(L=\lceil\log^*m\rceil\) the cost is \(O(m\log m/\log^*m)\), within the full factorial source's iterated-log allowance.

## Cutting and costing the actual permutation

In every cycle of length \(l>L\), choose a start and divide its cyclic list into \(k=\lceil l/L\rceil\) nonempty consecutive chunks of at most \(L\) sites. Close each chunk on itself to obtain \(\rho\). Then \(\tau=\pi\rho^{-1}\) is the cyclic shift of the \(k\) chunk starts in their old order, fixing every other site of this cycle. Short original cycles are kept whole and need no corrective shift. The transposition length is \(\sum (k-1)=d\); the support has size \(s=\sum_{l>L}\lceil l/L\rceil\le2d\), also at most \(2m/(L+1)\). For the latter inequality, \(l\ge(k-1)L+1\) gives \(2l-k(L+1)\ge(k-2)(L-1)\). A stable two-way separation extracts the support on an ordered bank in \(O(m)\) tetrahedra, a generic port on its \(s\) sites costs \(O(s\log(2+s))\), and the inverse separation returns the corrected sites to their numerical places. This includes identity strands, end disks and mating collars. [Relative stable partitions and prepared ports](adaptive-routing-of-sparse-catalogue-supports.md#relative-port-operations)

For optimality in transposition length, the potential \(\sum_C(\lceil |C|/L\rceil-1)\) drops by at most one under a transposition: a split drops it by zero or one by the ceiling identity, and a merge never drops it. For support optimality mark the heads at which the old incoming successor arrow changes. On an old long cycle the gaps between consecutive marked heads can use at most \(L\) sites each: each such segment is still one oriented chain in a residual cycle. Zero or one marked head cannot shorten an old long cycle. Thus at least \(\lceil l/L\rceil\) heads in each long cycle must change even when the reference also exchanges sites between different original cycles.

## The same reference fits in the physical comb digits

Let \(d_0=\lfloor m/L\rfloor\) and use a common ordered menu of all permutations of transposition length at most \(d_0\). The number of length-\(a\) elements is the elementary symmetric polynomial \(e_a(1,2,\ldots,m-1)\): inserting each new label into an existing cycle has one choice per predecessor and increases length by one, while a singleton leaves the length unchanged. Consequently the menu size is at most
\[
       \sum_{a\le d_0}\frac{[m(m-1)/2]^a}{a!}.
\]
For \(2\le L\le C\log m\) its logarithm is at most \((m/L)(\log m+\log L+O(1))+O(\log m)\). The native \(224^m\) slot strings can therefore name the reference with \(L=\lceil(\log m+\log\log m+C_0)/\log224\rceil\) for a sufficiently large absolute \(C_0\). Order the menu by canonical permutation tables, rank the reference, and inscribe that rank in target order using the existing contact slots. The material tangle still has the linear bound above. At the opposite orientation of the two banks use inverses throughout. The forward-cut comb gives a genuine \(S^3\) with all original contact edges and this numerical reference; the material return can also be supplied separately to the longitudinal construction. [Native slots and readout](keeping-every-matched-edge-in-the-fixed-knot-sphere-cover.md)

The leading constant is sharp for a uniform predictor using only that many choices. Let \(p_{m,L}\) be the fraction of permutations with every cycle of length at most \(L\). Each reference covers exactly this fraction of the possible inputs, by translation. For \(1\le L\le C\log m\), elementary cycle enumeration gives
\[
 p_{m,L}=[z^m]\exp\left(\sum_{i=1}^L z^i/i\right),\qquad
 -\log p_{m,L}\ge (m/L)\big(\log m-O_C(1)\big).
\]
For the inequality evaluate the series with nonnegative coefficients at \(z=m^{1/L}\). Its exponent is \(O_C(m/L)\): through \(L/2\) it is at most \(\sqrt m(1+\log L)\); above that use \(2/L\) times the geometric sum ending at \(m\), with \(1-z^{-1}\) bounded below in terms of \(C\). Thus \(224^m p_{m,L}\ge1\) requires \(L\ge(\log m-O(1))/\log224\). A prescribed first partner or a single flag of polynomially many locations changes the log menu size by \(O(\log m)\). This converse prices the native predictor only.

## What the short cycles preserve after surgery

With the actual return tangle, the fixed-knot sum has one central punctured sphere and one peripheral \(k\)-holed sphere for every residual cycle of length \(k\le L\). The peripheral piece retains the cyclic order of its visits. The combined manifold before the last cuts is \(\#^{m-c(\rho)}(S^1\times S^2)\). Cutting and capping all but one interface per peripheral piece gives \(S^3\). The central sockets that were capped lose their correspondence to that peripheral piece. The degree bound alone does not identify which numerical sites went to which piece. [Geometric cycle pieces, belts and caps](longitudinal-surgery-with-a-different-return-matching.md#the-cycle-blocks-in-the-completed-surgery)

An **unordered partition of the single numerical bank into the cycle memberships** suffices. Each part now has at most \(L\) sites. Order parts by their least site, start each cycle there and number its remaining sites in their recorded cyclic order. All the internal orders together then have at most \(\prod_C(|C|-1)!\le L^m\) possibilities. A fixed binary sphere-word donor of size \(O(1+m\log(1+L))\) records all these orders; attaching it costs a constant. If counting alone is wanted, the same bound prices forgetting all the orders, without adding the donor. Combining the resulting \(\rho\) with the recorded \(\tau\) gives the entire original matching. Thus the unresolved geometric cost for this scheme is the membership of the small pieces on the numerical bank. Both the return tangle and the internal order archive fit inside the iterated-log allowance even at \(L=\lceil\log^*m\rceil\). [Sparse numerical records and fixed-size joins](two-tetrahedra-per-letter-in-a-folded-sphere-fan.md)

At small \(L\) the numerical reference can exceed the native digit supply. In that case number its at most \(d\) transpositions in a fixed minimal decomposition and write their endpoints in a binary sphere word. This adds \(O(1+d\log(2+m))\) tetrahedra, still within the same overall allowance at \(L=\lceil\log^*m\rceil\). The reference and order words can be attached to the genuine forward-cut sphere by a single flagged join. They can also accompany the cut-and-capped longitudinal construction. Neither word identifies the members of a block before the within-block order is applied.

There is a physical solution when memberships recur in few separated intervals on the numerical shore. If there are \(c\) parts and \(R\) maximal runs, only \(R-c\) extra runs require registration. The resulting sphere with all partners recovered has total size
\[
 O\!\left(m+d\log(2+m)+m\log(1+L)
       +(R-c)\log(2+\min(c,R-c))\right).
\]
This is an upper bound for inputs meeting the run condition. A return of small support alone leaves the runs unrestricted. In particular, with \(c=m/L\) distinct prespecified anchors, one per block of size \(L\), the remaining sites allow \((m-c)!/((L-1)!)^c\) different partitions even when every anchor is retained. [Run forest, exact count and partial readout](registering-repeated-socket-runs-after-peripheral-cuts.md)

The [native verification](verify_short_cycle_knot_returns.py) checks 5,039 exact transposition distances by searching the entire Cayley graph through six sites, and checks the support minimum against every admissible residual permutation for 135 conjugacy-type and cutoff combinations. It writes the corrective permutation in the actual slot states, relabels the sheets before and after unwelding, and recovers the reference in 62 trials through 768 contacts. The geometric size and cut-and-cap claims use the relative constructions above.

A [full-cycle lift from one physical partition](lifting-one-bank-partitions-to-full-knot-matching-cycles.md) gives a complementary exact sphere construction with all contacts. It needs only the anonymous partition on one ordered shore and prices every choice of lift.
