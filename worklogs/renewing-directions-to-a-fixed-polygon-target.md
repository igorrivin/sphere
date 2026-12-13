# Renewing directions to a fixed polygon target

In the join of the boundaries of a triangle and an $n$-gon, an ordinary two-face pillow followed by two Pachner moves and an eight-face annular fold increases the number of true edges between the pole $x$ and a *single material target vertex* $G$ from one to three. The cost is forty tetrahedra, independently of the angular distance from the source to the target. The operation can be repeated on suitable true incidences. Each repetition adds two further directions while merging a fresh foot with $G$.

## The local chart

Write the triangle poles as $O,W,x$. The source slot $U$ has a private successor $K$ along the long polygon, and the target slot $G$ is distinct from both. Assume the tetrahedra $OWUK$ and $OxUK$ at the source are intact. Insert the ordinary pillow across $OWU$ and $OWG$. Its two tetrahedra have vertices $O,W,U,G$, its new edge joins $U$ to $G$, and it divides the true $OW$ into two rails. Flip across the $OWU$ face facing $K$. This $2\to3$ move makes a true $KG$ edge and a tetrahedron $OUKG$. Flip across its $OUK$ face facing $x$. The second $2\to3$ move creates a fresh $xG$ edge $b$, together with $xUKG$, $xOUG$ and $xOKG$. The true $xG$ edges that were present before these moves still exist. In evolved stocks require the indicated proper material faces and legal moves.

Let $a$ be an older true $xG$ edge. Use the following eight triangle occurrences, where $H$ is a material vertex distinct from the six named vertices.

| Triangle occurrences | Required true edges |
|---|---|
| $xKU, xGU, OxG$ | The first two use the same $xU$, and the last two use $b=xG$. |
| $OWG, WxG$ | They share the true $WG$. The $OG$ of the first agrees with that of $OxG$. The second uses $a=xG$. |
| $OWH, WxH, OxH$ | They form the three faces of a disk coned from $H$. Its outer $OW$ is the other rail. Its $Wx$ is that of $WxG$, and its $Ox$ is that of $OxG$. |

In addition the boundary $UK,UG,xK$ must be the source edge, printed edge and source-pole edge respectively. In a fresh join these incidences exist by choosing an unused $H$ on a complementary $OW$ sector and the $OWG$ occurrence on the opposite daughter. Both copies of $OWG$ are available. The remaining radial edges to $O,W,x$ in the untouched stock are unique. For later jobs, the table specifies actual edge identities and supplies a sufficient local test. The bare vertex names no longer determine these identities.

Gluing the eight triangles along the indicated true edges makes an embedded annulus. The two boundary cycles are the two-edge $OW$ rail loop $R$ and the four-edge $K-U-G-x-K$ loop $J$ using $a$. Each boundary vertex has an interval link. The sole interior vertex $H$ has a triangular link. All nonboundary edges have exactly the two specified faces. The six distinct rim vertices and distinct $H$ rule out any extra vertex identifications. In particular the fresh $xG$ lies in the interior of the annulus.

The first rim is unknotted. Before the two flips, the pair of pillow wing faces $OWU$ form its spanning disk $D$. The second rim, using the old $xG$, already exists at that stage. Its only meeting with $D$ is at $U$. In the link of $U$, the two $OWU$ arcs bound a disk consisting of the two pillow triangles incident to the printed $UG$ direction. The old $UK$ direction is outside that disk, hence a local perturbation gives a single transverse intersection. The two relative-ball flips preserve both old rim curves and their linking number. Thus the annular longitude has framing $+1$ or $-1$. Applying the [annular fold](folding-two-rail-pairs-on-a-framed-annulus.md) gives a sphere. It identifies the two working $OW$ edges, $K$ with $G$, and the boundary $xK$ with $a$.

Slitting the surface makes two copies of the interior $b$, on opposite banks, with the same boundary endpoints $x,G$. The transition cells attach to the old banks without identifying these copies. The two standard charts only pair edges on the requested rims and introduce no additional $xG$ edge. With a fresh $K$ having a unique true $xK$, the net increase at $G$ is two directions. Each eight-face fold adds 36 tetrahedra. The pillow and flips add four.

This crosses an explicit hypothesis of the [common-pole enumeration](regenerated-socket-aliases-and-the-common-pole-link.md). To deduce an asymptotic sphere lower bound one still needs to control how many target gates have the matching $Ox,Wx$ and radial incidences in the table after an unbounded sequence of writes.

The [native verifier](verify_dividing_the_alphabet_direction.py) matches all physical edges in the table, constructs the closed manifold, measures both edge multiplicities and optionally runs sphere recognition.

Four successive writes in $C_3*C_{26}$ produce the symbol word $2,1,2,1$ with source slots $9,13,17,21$, original letter slots $7,4$, and target gate slots $7,4,10,4$. Gate $10$ was the foot of the first write. The third job uses this newly created access to the same material target at $7$. Both letters end with five distinct $xG$ directions. The checker verifies all earlier identifications after each write and Regina recognizes each prefix as a sphere.
