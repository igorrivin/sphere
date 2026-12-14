# Four permanent parents at the same station port

The [four-rim port](four-common-rim-edges-for-every-station.md) supports
four simultaneous named parents. Prepare them by four ordinary writes
at four reserved stations. Their fresh centres $B_1,\ldots,B_4$ are
distinct. Match the centres in this fixed order to the four different
true rim edges. Initially $B_a$ has a triangle on edge $a$.

Prescribe any order on a further $m$ numerical stations, and choose
independently for each station a symbol in $\{1,2,3,4\}$. Each choice
costs ten tetrahedra. The new centre is joined to the chosen old
parent and the chosen station. These are the only edges of the new
centre to the four parents and to those $m$ stations.
Consequently a single prepared stock supports every one of the $4^m$
assignments, with the four parent names supplied by the original four
reserved stations. With exactly four reserved stations and $m$ data stations, the
volume is $4(m+5)+4+32+10m=14m+56$.

For the indexed inverse, flag an ordered tetrahedron on the untouched
rail from $U$ to the opposite quadrilateral vertex and mark the two other
quadrilateral vertices. The edge rotation reads the entire rooted
numerical polygon. Outside the polygon and the four quadrilateral
vertices, each used station has exactly one neighbour, namely its own
write centre. This also identifies the four $B_a$ by their distinct
reserved stations. For each data centre the unique adjacent $B_a$ reads
its symbol. A possible seed-pillow edge between two polygon stations
does not affect this test. Forgetting the ordered tetrahedron and two
marked vertices loses only a polynomial factor in the volume.

If the data stations are processed in increasing order, all $4^m$ words give different **unmarked** triangulations of exactly $14m+56$ tetrahedra for $m\ge5$. In the simple edge graph the top three degrees select $X,H,U$. The next two select $D,V$ in that order, where $V$ is opposite $X$ on the square. Their degrees are $m+10$ and $m+7$. Every centre has at most $m$ neighbours among the other centres and five outside them, and every station has degree seven. The neighbours of $V$ outside those five fixed vertices give the numerical path. Every centre sees exactly its own station. Of the two orientations of the path, only the original one can place the four masters first. In the reversed orientation those four would be data leaves, whose four incident forest edges cannot reach the $m>4$ remaining centres. This recovers the four named masters and the entire word. The verifier also performs this inverse on a copy rebuilt from its isomorphism signature.

## The replicated parent face

Keep a port prefix for every unspent direction as in the four-rim
construction. The three interior edges of different registered
prefixes are distinct. Each registered rim edge of type $a$ must
now carry a true triangle to the same material $B_a$. For a fixed
$a$, the two edges of these triangles from $B_a$ to the ends of that
rim edge are the same two true edges for every group. The parent
is never a core vertex or an unspent station.

To serve a station with symbol $a$, append its indicated parent
triangle to the four-face port along that group's type-$a$ rim edge
$e$. The two identified $X$ corners still have disjoint link arcs,
since any arc extended toward $B_a$ has a direction different from
all the original core directions at the other corner. Insert the
cone on the doubled five-face disk. The two copies of each old
prefix face give the successor prefixes of the queried group, and
other groups retain their prefix faces. A group's type-$a$ rim
edge may move to a daughter of $e$ if it shared the old edge.
On **both** daughters sits a copy of the old parent triangle. Its
two sides at $B_a$ are on the rim of the five-face disk and remain
the original true edges. An old parent face for a different type
$b$ has third vertex $B_b$ and a different original rim-edge ancestor.
It is not among the cut faces, and its three edges survive. This
proves the simultaneous invariant for all words.

For one fixed parent $B$, the same proof gives an additional
geometric fact. For every future station append the cap to $B$.
All these augmented ports have two *common true rim edges* at
$B$, even when the old rim edge has many daughters. A subsequent
construction can use these exposed rails. Access through a chain
of such extensions costs the number of faces traversed in that
chain. The four-parent construction itself uses just one cap per
write.

## A binary tree of permanent caps

Fix one initial rim edge and orient it. Prepare a full binary tree
of height $h\ge0$, with one fresh master per node and $k=2^h$ leaf
symbols. Each node receives a distinct reserved numerical station.
An address of depth $d$ means successively attaching $d$ ancestor
caps to the four-face port. After attaching an oriented cap to $PQ$,
the two new boundary edges $PB$ and $BQ$ represent its left and right
children. Use the next address bit to select one. All master vertices
on one address are distinct. The extra triangles form a disk attached
to one initial rim edge, and extend at most one of the two original
corners mapping to $X$. Their new directions have new material
endpoints, so the separated-corner check continues to hold.

Install the masters breadth first. At the reserved station for node
$v$, write the port with its ancestor caps but **omit** any cap on
$v$'s own terminal edge. That edge is still a single true edge for
all registered ports. No previous address has continued beyond $v$,
and routes in other branches use different edges after diverging.
The new centre $B_v$ has a face on this edge. Its two sides at $B_v$
create the two child edge types.

For each installed node $v$ and each actual descendant $e$ of its
initial true edge, register **one** face $F_v(e)$ joining $e$ to
$B_v$. The two other sides of this face have the two child types.
Types from different tree edges are distinct: after the initial
root edge each new type has the newly created master as an
endpoint, and that master's two child sides have different other
parameter endpoints. These are also different material endpoints,
since the initial edge joins two distinct material vertices.

A true edge of type $v$ can split only where a route continues
across it into the cap $F_v(e)$. The registered face then appears
once on each daughter, which supplies its new registered cap.
Every cap on an unchanged incoming edge remains available, since
including that cap in the cutting strip would split its incoming
edge. Its child side might nevertheless split through a different
prefix. The untouched face then uses one actual daughter, and
that daughter already has its own registered continuation. The
cutting strip cannot visit one type twice. These observations
establish the invariant independently of how many prefixes share
one true edge. To reach any leaf from any remaining numerical
station, start on its ordinary data prefix and follow the
registered faces. At a frontier node never previously traversed,
its true incoming edge is therefore still the single original
edge of that type, as used in the installation step.

After installation, selecting a leaf appends its ancestors **and**
its own cap, at cost $8+2(h+1)$ tetrahedra. The new centre has
one neighbour among the leaf masters, namely the selected leaf.
Other incident masters are its ancestors. The reserved station of
each node identifies its master by the same indexed inverse. If
there are $m$ data stations, the complete number of tetrahedra is
$$
 4(m+2k)+4+\sum_{d=0}^{h}2^d(8+2d)+m(10+2h).
$$
This counts the $2k-1$ reserved stations and the original polygon
vertex $D$ in the initial join. Lookup here costs logarithmic depth
in the alphabet size.

The cost has different consequences for installation and repeated writes. For each fixed $k$, mark the original five vertices and orient the numerical path. This gives at most $2(4N)^5$ markings of any final triangulation. Every centre is identified by its one numerical neighbour. The predetermined reserved positions identify the leaf masters, and each data centre sees exactly its chosen leaf. Thus the complete binary construction produces at least $k^m/[2(4N)^5]$ unmarked spheres at its stated size. The asymptotic rate obtained by first letting $m$ increase is at least $(\log k)/(14+2\log_2 k)$ in natural logarithms per tetrahedron.

More generally, suppose a repeatable inventory for each $k$ realizes arbitrary words of every length $m$, has some finite installation cost $P_k$, and a total tetrahedron bound $P_k+c_k m$. Suppose the unmarked inverse has multiplicity $\exp(o(m))$ for each fixed $k$. One exact size carries at least $k^m\exp(-o(m))/(P_k+c_km+1)$ outputs. Taking $m\to\infty$ first gives $\limsup_N (\log S_N)/N\ge (\log k)/c_k$. In particular the installation can be arbitrarily expensive as a function of $k$. To establish superexponential growth by this route it suffices to keep the same alphabet repeatedly writable at $c_k=o(\log k)$ along unbounded $k$.

The [four-rim inventory check](verify_four_permanent_parents.py)
tests the four caps on a **single** data prefix for every remaining
station after every write. Its default 24-letter word has 392
tetrahedra and Regina recognizes the sphere with `--recognise`.

## Simultaneous subsets at exact size

At a data station choose any subset $A$ of the four parents, including
the empty set. Append all $|A|$ indicated cap triangles to the same
four-face port along their distinct rim edges. Each attached triangle
introduces its own parent vertex. Even for adjacent rim edges this is
a triangulated polygon. The extra directions added at the two
different corners mapping to $X$ have different material parents, so
the two closed arcs in the material vertex link remain disjoint.
The surgery costs $8+2|A|$. For each chosen rail its own cap has a copy
on both daughters. The other sides at its parent remain rim edges
because the other cap triangles use other parents. This preserves the
simultaneous inventory at every remaining station.

The new centre sees precisely $A$ among the parent vertices. With $m$
data stations and $2m$ caps in total the volume is $16m+56$, independent
of their distribution. For $m\ge9$ one therefore has the unmarked bound
$$
                    S_{16m+56}\ \ge\ \binom{4m}{2m}.
$$
Indeed choose any $2m$ of the $4m$ ordered station-parent incidences.
The same five largest-degree vertices recover the unoriented numerical
path and the individual centres. A data centre has at most four other
centre neighbours; a parent has at most $m$. The degrees of $D,V$
remain $m+10,m+7$. On the forward path the first four station centres
are a vertex cover of the bipartite graph of all $2m$ cap incidences.
On the reversed path the proposed first four are data centres. Their
combined degrees in that graph are at most $16<2m$, so they cannot
cover the graph. The forward order and all the chosen subsets are
therefore determined by the unmarked triangulation. The verifier's
`--subsets` mode reads these subsets on an isomorphism-signature copy.
