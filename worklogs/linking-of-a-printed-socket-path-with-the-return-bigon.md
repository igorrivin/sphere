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
