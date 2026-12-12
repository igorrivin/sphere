# Repairing a partner order from a matrix with low-rank errors

List the \(m\) numerical target teeth of the capped comb in order of their original source partners. This hidden linear order is \(\rho\). Write \((S_\rho)_{ij}=\operatorname{sgn}(\operatorname{rank}_\rho(i)-\operatorname{rank}_\rho(j))\). Suppose a sphere supplies any matrix \(Z\) in the **known target indexing**, over a field of characteristic different from two. The condition \(\operatorname{rank}(Z-S_\rho)\le r\) permits errors in every row and quadratically many wrong entries.

* One reading of \(Z\) accounts for at most \(2^{m+1}(m+1)^{\min(2r,m)}\) such orders.
* Every one of those orders can be recovered exactly by adding one cut bit at each target and naming a permutation of at most \(\min(m,4r+1)\) pieces. The permutation archive costs \(O(1+r\log(2+r))\) tetrahedra. The bits fit on the original surviving contacts when one slot bit remains available. They can alternatively be stored in an extra sphere of size \(O(m)\).

For example suppose an \(e^{-Am}\) fraction of the factorial source has size-\(T\) sphere readings with such an error and at most \(e^{A'T+O(m)}\) readings per bare sphere. Counting directly gives
\[
             \log\sum_{n\le T} S_n
               \ \ge\ (m-2r)\log m-O(m+T)
               \qquad(2r\le m).
\]
At \(T=O(m)\) this retains an iterated-log gain even for \(r\le m/2-cm\log^*m/\log m\). This is a sufficient upper bound on the rank of the *error of a red-side prediction*. A distinct existing criterion gives a saving from the rank of the *green residual* alone, leaving the other blocks arbitrary. [Green residual theorem](the-rank-of-the-residual-comparison-matrix-controls-permutation-ambiguity.md)

## Exact distance between two orders

Adjoin the sentinel \(0\) and write \(c_\rho=(0,\rho_1,\ldots,\rho_m)\) for the successor permutation on the extended set. If \(c(\gamma)\) denotes its number of cycles including fixed points, then
\[
    \operatorname{rank}(S_\rho-S_\tau)
       = m+1-c(c_\tau^{-1}c_\rho).
\]
Indeed for a column \(x\) the entry of \(S_\rho x\) at \(i\) is twice the sum of the earlier entries of \(x\), plus \(x_i-\sum_k x_k\). Thus a kernel vector has equal earlier sums at each label of the two orders. Give each label \(i\) the potential \(p_i\) equal to the sum **through** it in order \(\rho\), with \(p_0=0\). Vectors \(x\) and these potentials are in bijection. In the kernel the sums through each label also agree in the two orders. Hence \(p_{c_\rho^{-1}(i)}=p_{c_\tau^{-1}(i)}\) for every label, including the sentinel since both final sums equal the total. Conversely these equalities give the same increments \(x_i\) in both lists, by induction starting at the sentinel. Potentials are constant on the cycles of \(c_\tau^{-1}c_\rho\), with the sentinel cycle fixed at zero. Rank–nullity proves the identity. The associated cycle statistic also occurs in genome rearrangement enumeration. [Doignon and Labarre, *On Hultman Numbers*](https://cs.uwaterloo.ca/journals/JIS/VOL10/Doignon/doignon77.html)

Given \(Z,r\), select the first order \(\tau\) within that rank radius, or discard the reading if there is none. No efficient search is required. A true order \(\rho\) has rank distance at most \(2r\) from \(\tau\). Its successor cycle therefore differs by a permutation of cycle deficit at most \(2r\). On \(m+1\) labels there are at most \(2^{m+1}(m+1)^k\) permutations of deficit at most \(k\le m\). In increasing label order insert each new label as a singleton cycle or immediately after an earlier label. Exactly the latter insertions count towards the deficit. Specifying their positions and predecessors proves the bound, and the relative successor permutation determines \(\rho\) uniquely.

## Putting the corrections on the surviving contacts

A permutation of cycle deficit \(k\) moves at most \(2k\) points, by summing \(l\le2(l-1)\) over its nontrivial cycles. Mark each target whose successor in \(c_\tau\) differs from its successor in \(c_\rho\). Include the ends of the linear \(\tau\) list as fixed cuts. Cutting after the marked targets leaves at most \(4r+1\) nonempty intervals. All interior successors remain unchanged, so each interval appears intact and in the same direction in the true order, even when one list's last label becomes the other's first. An ordering of the intervals reconstructs every partner. If the sphere reading already gives an actual order within rank \(r\), the counts improve to \(2r+1\) intervals.

There is one cut bit in the original *target* numbering. The representative order \(\tau\) comes from the reading and need not be inscribed separately. On the native comb the input can set a free bit of the contact slot before the cuts, provided this leaves the supplied reading valid. A separate exact fallback writes the binary word in target order on a fixed flagged sphere word. For \(k\) intervals, lexicographically rank their order among \(k!\) possibilities. Write the rank in a fixed binary sphere-word alphabet with a known length determined by \(k\). Bounded-size flagged letters and constant cost per letter give the asserted \(O(1+\log k!)\) extra size. Join the comb, the reading sphere if separate, and the auxiliary words by the recoverable folded fan. For a fixed number of inputs the joining cost is constant. One output flag recovers the constituent flags. If the original reading also uses a finite palette, retain its existing reading multiplicity in the count. [Native contact marks](keeping-every-matched-edge-in-the-fixed-knot-sphere-cover.md) · [Exact sphere-word assembly](two-tetrahedra-per-letter-in-a-folded-sphere-fan.md)

For the registered primitive comparisons, with the conventions of the [two-bank operator](two-ternary-marks-and-a-linear-operator-for-knot-partners.md), one can take \(Z=a\): the true sign table in target coordinates differs from \(a\) by \(f\Pi-(f\Pi)^\mathsf T+\Pi^\mathsf TH\Pi\). Its rank is at most \(2\operatorname{rank}f+\operatorname{rank}H\). If \(P=a+f\Pi\) is within rank \(k\) of a scalar multiple of the identity, one may instead take \(Z=-a\). Indeed \(S_\rho+a=P-P^\mathsf T+\Pi^\mathsf TH\Pi\), giving error rank at most \(2k+\operatorname{rank}H\). The latter implication provides a second readout when repeated eigenvalues weaken the two-seed estimate. These are conditional constructions. The ranks and geometric costs of an actual sphere family must satisfy their stated budgets.

The [finite-field verifier](verify_ternary_partner_orders_and_rank_repairs.py) checks the successor-cycle distance and the cut-and-reorder inverse over fields of three and five elements.
