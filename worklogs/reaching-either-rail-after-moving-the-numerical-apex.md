# Independent access to either of two true rails

There is a mirrored four-face port in which each new data group gets
two separate four-face routes, one to each working rail. Only the
requested rail occurs in either route. This gives an individual group
a surviving port if the face opening its other port is removed.

Take adjacent quadrilateral vertices $D,U$ in $C_4*C_n$, and let $H$
be the other quadrilateral neighbour of $D$. Reserve a polygon vertex
$X$. The other polygon vertices are numerical stations; every $DUT$
is a face at the same initial true $DU$. Make the two seed pillows
from the [four common rim construction](four-common-rim-edges-for-every-station.md),
first on $XHD,XHB$ and then on one copy of $XHD$ and $XDU$.
Here $B$ can be a polygon neighbour of $X$, so $XHB$ exists with
the indicated true $XH$. Select opposite $XD$ daughters at the two
true $XH$ edges; both wings use the same $HD$. Denote the secondary
parameter corner mapping to $X$ by $Y$.

The oriented port now consists of
$$
                  YDH,\quad XHD,\quad XDU,\quad UDT .
$$
Its interior edges are $HD,XD,DU$. The closed arcs at the two
corners mapping to $X$ have distinct true endpoints: their two
$XH$ edges are different, their two $XD$ edges are different, and
the remaining $XU$ direction has a different material endpoint.
The six-edge rim is $X,H,Y,D,T,U$. The eight-tetrahedron
single-cone insertion therefore gives a sphere as before.

Group unspent sites by their true $DU$ direction. The two bank
copies of the first three faces give the two successor prefixes.
The triples of interior edges at different groups are disjoint
inductively, and both $XH$ rails stay on the rim. The original
four-face write thus remains possible at every arbitrary station.

Let $C$ be the centre of a group's most recent split. Unlike the two
parameter corners mapping to $X$, the parameter vertices $D,H,U$
each occur once. The three true $DC,HC,UC$ edges in the
replacement ball are consequently unique there. On each $DU$
daughter there is a face $DUC$. There is a $DCH$ face on each
$HD$ daughter, using the same $DC,HC$. Finally each of the two
original rails has an $HCX$ face, with the same $HC$. For a station
on either daughter, the four faces
$$
                  UDT,\quad DUC,\quad DCH,\quad HCX
$$
give an embedded disk on choosing **either** rail for its last
face. Its six material vertices are distinct. On future writes
at other groups these charts persist: the $DU$ and $HD$ edges
used belong to the original group, and the other directions at
$C$ have a fresh material endpoint. A warm-up at a reserved
station supplies such a centre to the initial unspent groups.

In particular, an admissible $2\to3$ removing the primary $HCX$
face leaves the second port available, provided the auxiliary flip
does not identify or delete one of its four faces. Across a
$2\to3$ the other faces of the old two-tetrahedron bipyramid and
their edges persist. This assertion concerns a single local
eviction. Repeated writes at the secondary port alone need not
restore the primary mouth.

There is also a local way to retrieve a removed face virtually.
In a cyclic sector of a true $XH$ edge retain an end gate $XHA$
and remove successive neighbouring gates $XHC$ by admissible
$2\to3$ moves. Each old cell $XHAC$ leaves its three outward faces
$XHA,XAC,HAC$. The next surviving gate is again adjacent to $A$.
Thus, for each removed occurrence, the three outward faces from
its own deletion give a triangular disk in place of its original
face when the named vertices are distinct and those true faces
and their sides were separate. All such disks use the one
retained angular gate. This describes their state immediately
after the sweep; an additional incidence check is needed after
subsequent cuts through $XA$ or $HA$.

The [Regina verifier](verify_ports_at_either_true_rail.py) follows the actual
four-face disks after each write and flips primary faces in separate copies.
At width 13 and seed 21 it checks 11 successive writes and 28 admissible
primary-face removals, recertifying the corresponding secondary disk after
each removal. With `--recognise` it also recognizes the final sphere.
