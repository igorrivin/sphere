# Linking of a registered socket edge with the two return rails

After a socket write, the loop formed by its two working $OW$ edges links a
four-edge cycle of the permanent readout exactly once. Consequently every
spanning disk for that loop meets the readout cycle, including disks that
leave both pole stars. More generally, after a noncrossing batch, the
surviving readout cycles detect a return between *any two distinct populated
rails*. [Socket construction](a-transverse-edge-between-two-numbered-socket-banks.md)
· [Native facet and incidence check](verify_transverse_receipt_linking.py)

## The four-edge cycle

Write $U$ for the private source shoulder, $K$ for its numerical foot and
$G$ for the registered target vertex. In addition to the true print $UG$ and
the source spoke $UK$, take the $xG$ and $xK$ sides of the two prescribed
numerical triangles on the fixed rail $g=Ox$. The cycle is
$J=K-U-G-x-K$. Its four vertices are distinct and avoid $O,W$. These choices
use the actual triangle occurrences at $g$, even when there are other edges
with the same endpoints.

In the two printer tetrahedra take the faces opposite $G$. These form the
bigon $D$ on $O,W,U$, with a common $OU$ and a common $WU$. Its two boundary
edges $e,f$ are the $OW$ sides of the pillow. The final $OxW$ gate repair
moves the short side onto the other return rail. If both source–target
intervals contain unused slots, the boundary edges are the two distinct
populated rails. Orient both from $O$ to $W$, and orient $D$ to have
boundary $e-f$.

Only $U$ can meet $D$ along $J$. In the link of $U$, the two pillow
tetrahedra give two triangles incident to the direction of the new edge
$UG$. They are glued to one another across both radial edges at that
direction. Their two remaining edges, between the $OU$ and $WU$ directions,
are precisely the link of $D$ at $U$. The two triangles are the entire star
of the $UG$ direction because the printed edge has degree two. The old
$UK$ direction is in the complementary disk. The last $OxW$ repair omits
$U$, so the same two local sides survive. Rounding $J$ at $U$ crosses the
disk once. It follows that the absolute value of the integer linking number
of $J$ with $e-f$ is one. This rules out moving the disk first past the print
and then past the spoke while also missing the two specified numerical
sides.

## A tree after several writes

Suppose $k$ disjoint noncrossing pairs have been written by the same
construction, each using fresh slots. Let $J_i,D_i$ denote the cycles and
the two original printer faces of job $i$ in the final chart. The subsequent
moves never use a face through its private $U_i$. They preserve the two
printer tetrahedra, the local link calculation at $U_i$, and both true
edges $U_iG_i,U_iK_i$. The numerical triangles remain on $g$.
The private shoulders are distinct and have no occurrence at that numerical
rail. In the unspent chart each shoulder is the new degree-four vertex of
its own gate flank; the only face on its star with the two numerical poles
as corners uses its private $Ox$ direction. Each other job's foot and target
are numerical, and its cycle also avoids $O,W$. Hence $J_i$ is disjoint
from the entire two-face chain $D_j$ for $j$ different from $i$.
After orienting each disk consistently with its own cycle, the intersection
matrix of these chains and the cycles is the identity.

Form a graph whose vertices are actual $OW$ edges and whose graph edge $i$
joins the two rim edges of $D_i$. The graph contains no cycle. Indeed a
cycle would sum some of the two-face chains to a closed two-chain over
the field with two elements. Its intersection with the readout cycle of
any summand would be one. This is impossible in the 3-sphere, where a
closed two-chain represents zero homology. This argument also excludes a
loop or a double graph edge. In particular an old disk never acquires
identified boundary edges during a later write.

To see that this forest covers the populated rails by one tree, keep track
of the common working $OW$ and the $m$ private short $OW$ edges of the
initial receiver sockets. Each initial attaching disk splits the working
$OW$ at its two socket faces and leaves the other slots on the long side.
These $m+1$ edges contain all the $OW$ incidences on which the writes
operate. A gate reflection splits one working $OW$ in two. The outer
$OuW$ reflection identifies two $OW$ edges. Neither middle nor inner
repair uses $O$. The print pillow splits one $OW$, and the final two-face
repair identifies two. Thus the size of this collection after a completed
write is still $m+1$, counting the intermediate edges to either copy of
$W$ until the outer repair reunites them. A private short edge of an
unspent receiver is untouched. It carries neither a working gate nor an
old printer face: only its own outer repair can use it. After $k$ jobs
there are at most $k+1$ remaining edges for all printer rims and live gates.
For $k>0$ a forest with $k$ edges needs at least $k+1$ vertices. Equality
forces one tree and exhausts all those remaining edges.

For two distinct populated $OW$ edges $a,b$, orient the tree path between
them and sum the corresponding signed disks. The boundary of this
two-chain is $a-b$ by telescoping. Its intersection with the cycle of
each job on that path has absolute value one; its intersection with every
other job's cycle is zero. Linking number is independent of the spanning
two-chain in the 3-sphere. Thus every disk spanning $a-b$ has to meet
each indicated cycle. An operation that cuts a numerical side and
reconstructs the slot by a different material path would require a new
readout argument.

For example the native width-six check with targets $0,2,4,6,8,10$ and
writes $(7,2),(3,6),(9,0)$ gives three unit diagonal intersections and
zero off diagonal. The tree has four vertices and contains all three
populated rails. [Verifier](verify_transverse_receipt_linking.py)

## What changes if the numerical registers are separate

There is an exact algebraic distinction between one shared register and several separate ones. Suppose a modified construction has disjoint connected register graphs $B_v$, each disjoint from all the oriented spanning disks $D_i$. Its $i$th recorded path $P_i$ joins two registers, possibly the same one. The interior of each path is disjoint from the registers and the other paths. Assume the algebraic intersection of $P_i$ with $D_j$ is $\delta_{ij}$ after orientation choices. The entire protected graph avoids every rim. These are hypotheses on an alternative geometric readout. The one-register calculation above is its single-vertex case, using the union of the numerical $xK_i,xG_i$ sides as the register and $K_iU_iG_i$ as the paths.

Contract each register to a vertex. Write $\Gamma$ for the resulting directed multigraph on the registers and $B$ for its integer vertex–edge incidence matrix (head minus tail). For an integer combination of rims $R=\sum_i t_i\partial D_i$, the following are equivalent:

1. $R$ has zero linking with **every** closed one-cycle of the protected register-and-path graph.
2. There are integers $h_v$ at the registers such that $t_i=h_{\mathrm{head}(i)}-h_{\mathrm{tail}(i)}$ for every recorded path.

Indeed a one-cycle traverses the recorded paths with a vector $z\in\ker B$. Conversely every integral circulation lifts to such a one-cycle because each register is connected. Chains internal to the registers have zero intersection with the disks. The linking number is therefore $\sum_i t_i z_i$. To prove the integral converse without a divisibility assumption, set $h=0$ at one root of each component and integrate $t$ along a spanning forest. For a nonforest edge the fundamental cycle now tests exactly the discrepancy between its prescribed value and the potential difference. Loops are included. Thus the independent linking tests number $|E|-|V|+c(\Gamma)$. Vanishing of these tests is a necessary condition for a disjoint geometric return.

For example, with two disconnected registers and every path oriented from the first to the second, the protected cycles detect differences $t_i-t_j$. Passing all elementary returns with the same signed coefficient escapes these linking tests. On one common register even a single nonzero coefficient is detected. This distinguishes a batch worth testing from a change of routing order on the original sphere.

The entropy of the extra graph edges can already have the required size. Take a star with a rooted cyclic order of $m$ leaves at its centre. Keeping that order, join $2j$ distinct leaves in arbitrary pairs. Deleting the extra edges restores the ordered star; the original edges can be marked with one colour. There are
\[
                  \binom{m}{2j}(2j-1)!! = \frac{m!}{(m-2j)!\,2^j j!}
\]
different rooted records and exactly $j$ independent graph cycles. For $j=\lfloor m\log^*m/\log m\rfloor$ their logarithmic count is $(1+o(1))m\log^*m$, by taking logarithms of the displayed formula. The potential test above says which proposed returns these $j$ cycles obstruct. Obtaining such a stock as simultaneous sphere readouts at linear cost, with separate registers satisfying the stated geometric incidence, remains the construction problem. Naming a fresh abstract register for each endpoint of the existing one-register chart does not change its physical linking.

There is also a geometric reduction when each protected register is a tree. Fix an unknotted return rim disjoint from the entire embedded readout graph. Pruning leaves from that graph does not change whether the rim bounds an embedded disk disjoint from it. For the nontrivial implication, start with a disk missing the pruned graph and add back one pendant edge. An ambient PL isotopy supported in a thin neighbourhood of that edge can shrink it into any small ball at its attached endpoint. It fixes the pruned graph and the rim: in a tube along the edge, shorten its core from its free end, fixing the attachment and the outer boundary of the tube. Choose the terminal ball disjoint from the disk, and pull the disk back by the inverse isotopy. An isolated vertex can first be missed by general position. Induction adds back every tree. In particular every unknotted rim admits a disjoint spanning disk during a forest stage, regardless of how the trees wind around the rim.

For a connected graph of cycle rank $j\ge2$, prune the trees and suppress vertices of degree two. The resulting embedded graph has at most $2j-2$ vertices and $3j-3$ edges, since the sum of the excess degrees over two is $2j-2$. Rank one leaves a single embedded circle. Thus for the sparse-star stock the **existence** of a disjoint spanning disk reduces to the embedding of a core of size $O(j)$, even when $m$ is much larger. This reduction charges neither the length nor the complexity of an embedded core edge; a branch path may run through many tetrahedra. It gives no linear mesh bound for a pulled-back disk and no guarantee that the rim is unknotted in the complement of a cyclic core.
