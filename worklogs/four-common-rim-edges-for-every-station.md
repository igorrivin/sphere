# Four common rim edges for every station

For any order of any subset of $m\ge2$ stations there is a prepared sphere
of $4(m+1)+4$ tetrahedra and a write costing eight tetrahedra per station.
The disk for **every** write uses the same four consecutive true rim edges,
with material path $U,D,X,H,X$. The two $XH$ edges in the path are
distinct. Every new apex has genuine triangles to all four of these
edges and a material edge to the chosen station. The opposite quadrilateral
rail still numbers the original stations.

The four simultaneous attachments survive every successive unclocked write.
They also allow the next write to include the preceding apex across any
one of the four shared edges at the cost of two additional tetrahedra.
That operation splits its chosen edge; the four stationary edges theorem
applies up to that split. This describes where a chronological write can
be attached. An all-order chronological recurrence does not follow.

## The seed

In the join $C_4*C_{m+1}$ take a quadrilateral vertex $X$ and its
two neighbours $H,U$. Reserve one polygonal station $D$. Open
the two faces $XHD,XHB$ along $XH$ by an ordinary two-tetrahedron
pillow, using any other polygon vertex $B$. The resulting two
true $XH$ daughters each have an $XHD$ face, with the same $XD,HD$.
Open a second ordinary pillow along $XD$, using one of these $XHD$
faces and the face $XDU$. The untouched $XH$ has a mouth at one
$XD$ daughter. The operated $XH$ has mouths to both $XD$ daughters,
and both daughters meet the original true $XU$ through an $XDU$
face. Use opposite $XD$ daughters for the two mouths. Both still
use the original $HD$. These pillows add four tetrahedra.

Write $Y$ for the secondary corner with material value $X$. Every
unspent $T$ now has an oriented port with four faces
$$
 YDH,\qquad XHD,\qquad XDU,\qquad XUT .
$$
Its boundary is $X,H,Y,D,U,T$. Its three interior edges are
$HD,XD,XU$. The only identified parameter vertices are $X,Y$.
At their common image in the material link the arc for $Y$ has
endpoints $YH,YD$ and the arc for $X$ passes through
$XH,XD,XU,XT$. These two closed arcs are disjoint. Initially the
two pairs with common material endpoints were made distinct by the
two pillows. The other directions have different material endpoints.

## Persistence on both banks

Slit along this port. For a parameter disk $P$ of $f$ triangles,
the double of $P$ along its boundary is a triangulated sphere with
$2f$ triangles. Cone that sphere to a single new apex and use
the two copies of $P$ as the opposite banks. The ball adds $2f$
tetrahedra. The [separated boundary-corner argument](realizing-every-matching-by-suspended-pole-routes.md#slightly-separating-the-corners-of-a-disk)
shows that inserting it preserves the PL three-sphere also with the
identified $X,Y$ corners above. The centre has **one** true edge to
each parameter vertex. In particular it has two distinct true edges
to the material $X$ and one each to $D,H,U,T$.

Group unspent stations by their true $XU$ direction at the original
$XUT$ corner. Register a copy of the three-face prefix
$YDH,XHD,XDU$ for each nonempty group. Distinct groups use disjoint
triples of interior edges $HD,XD,XU$. All groups use the same four
named true rim edges $XH,HY,YD,DU$.

When serving a group, each of its three interior edges splits into
two. On each bank the actual three prefix faces give a successor
prefix with that bank's three daughters. Every remaining original
$XUT'$ of the old group belongs to exactly one new $XU$ daughter.
Assign it that entire shore's prefix. The two daughter triples are
disjoint, so other registered prefixes retain every interior edge.
Both copies of the first three faces still use **the very same**
four rim edges. The corner-link arcs still have distinct directions:
different true edges cannot merge in the insertion, and the four named
rim edges survive. The groups still use the original **material $D$**
on every prefix. This proves the assertion after arbitrarily many
choices. The intersection of the centre's star with any true rim
edge contains a face joining its endpoints to the centre.

To include the preceding apex $Z$, attach its face along any one
of the four true rim edges to the new four-face disk. The apex $Z$
is fresh relative to all five old material vertices and the new
station. If the chosen edge has an $X$ or $Y$ endpoint, its corner
arc extends along a direction to $Z$, distinct from the directions
at the other corner mapping to $X$. The enlarged port therefore
obeys the same separated-corner lemma. Its ten inserted tetrahedra
give an edge from the fresh centre to $Z$ and to the new station.

The [two-rail verifier](verify_two_stationary_directions.py)
keeps native flags for the four original rim edges. For every
unspent station after every write it searches for a single true
four-face port simultaneously using these flags and $D$.
It checks all 120 orders at width five, ending with 68 tetrahedra,
and can run PL sphere recognition on a selected longer order.
The [single-cone insertion](verify_single_cone_slit.py) constructs
the two bank copies and their actual face pairings.
