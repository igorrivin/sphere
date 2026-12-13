# Arbitrary station writes from one stationary direction

For every order of any subset of $m\ge2$ stations, a sphere with
$4(m+1)$ tetrahedra admits a sequence of writes costing exactly 16
tetrahedra each. All writes use one fixed **true edge** $XH$. Each
produces a private material midpoint joined to $H$ and to the chosen
station. An ordered tetrahedron on a different edge continues to
number the stations around their original polygon. This is arbitrary
persistent access to individual stations. The displayed paths record
the set of selected stations. Reading their order would require another
register.

## The port and its successors

Use the simplicial join $C_4*C_{m+1}$. Take a vertex $X$ of the
quadrilateral, its neighbours $H,U$, and one polygon vertex $D_0$.
The other polygon vertices are the stations. In the link of $X$,
maintain a partition of the unspent stations into groups. Each group
has a distinct material marker $D$ and a particular true direction
$XU$. Every member $T$ has its original face $XUT$ on that direction.
There are faces $XHD,XDU$ giving a path from the fixed $XH$ through
one true $XD$ to that group's true $XU$. Initially the single group
uses $D_0$.

Select any unspent $T$. The three faces $XHD,XDU,XUT$ bound a
triangulated pentagon with rim $X,H,D,U,T$. Their interiors meet
exactly along $XD,XU$. All five material vertices are distinct. In a
separate sphere cone the rim of a copy of this disk to $W$, then
suspend the resulting two-sphere from $M_+,M_-$. Its eight base
triangles give 16 tetrahedra. Slit both spheres along their pentagons
and pair opposite banks by the vertex names. This is connected sum
with a three-sphere since the cuts are embedded disks.

In the link of $X$ the cut follows the true directions
$XH,XD,XU,XT$. The endpoints survive, and the two internal
directions split. On each bank $X M_\pm$ is adjacent both to the
unchanged $XH$ and to its own new $XU$ daughter. Each remaining
$XUT'$ in the old group lies on exactly one such daughter. Assign its
members to the new groups with markers $M_+,M_-$, omitting empty
groups. The other group paths survive. Indeed the different groups
have different $XU$ directions inductively, their $XD$ directions
have distinct material endpoints, and $XH$ lies on the rim. This
proves the invariant for every order and every width.

Both $M_\pm$ have edges to $H$ and $T$ opposite the cutting disk.
These material incidences persist. Every old material vertex of a
later cut is on its rim, and all its interior edges have endpoint $X$.
To number the stations, use the edge from $U$ to the quadrilateral
vertex opposite $X$. Its tetrahedral star is untouched, so one of its
ordered incident tetrahedra reads the full oriented starting circle
at every stage.

The [corner-flag verifier](verify_stationary_suspended_port.py)
checks that every old group has a three-face port for every remaining
member at every prefix. It verifies the unique true $XH$, the
unchanged numerical axis, and all material records. At width five it
checks all 120 orders, each ending with 104 tetrahedra.
