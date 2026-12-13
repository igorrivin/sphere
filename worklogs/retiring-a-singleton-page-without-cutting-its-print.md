# Returning the working rail while a singleton target keeps its printed path

After a cross-sheet socket write the source shoulder $U$ is joined to its target $G$ by a true edge. On a retired singleton target sheet one can merge the two working $OW$ edges while preserving that connection as a two-edge path and keeping a physical triangle of the target sheet intact. The local return takes 2,139 additional tetrahedra in the checked chart. Both target orders through two jobs, and all six assignments through three jobs, give identical complete face tables rooted at the ordered main-rail tetrahedron. Thus this operation recovers the source and a surviving target page but loses the original ordering of the indistinguishable singleton targets. [Separate socket registers](verify_separate_socket_registers.py) · [Retirement and rooted-table verifier](verify_retired_register_return.py)

## The actual disk and the preserved path

Use the two faces opposite $U$ in the printer pillow. Their union $D$ is a bigon with vertices $O,W,G$, with two distinct $OW$ edges on its rim. Let $P$ be the selected numerical triangle of the singleton target. Its three physical vertices and three edges are distinct, and $D$ meets $P$ just at $G$. The edge $UG$ approaches $G$ from outside $P$. These incidences can be checked directly on the two printer tetrahedra and the chosen target facet.

Subdivide the extra faces and parallel edges between vertices of $P$ so that the subcomplex on those three vertices is precisely $P$. Only tetrahedra incident to its vertices are affected. Give its three vertices value 1 and all remaining vertices value 0, and bisect every mixed edge in the same order on shared facets. No small tetrahedron can contain an old 0 and an old 1 after their connecting edge has been split. The midpoint triangles therefore form the material boundary of the half-level neighborhood of $P$. This is the boundary of a ball: the full embedded triangle is a disk, and the join coordinates in its incident simplices give its regular neighborhood. The verifier also cuts this level into two disks and checks that their only shared vertices and edges belong to their common rim.

The intersection of $D$ with this ball is a disk about $G$, with an equator on that boundary sphere. The printed edge $UG$ crosses the sphere at its midpoint $M$, away from the equator. Use the component disk on the side omitting $M$, together with the portion of $D$ outside the ball. The result is an embedded disk with the same two-edge rim. It misses the three vertices and both edges of $U-M-G$. The whole triangle $P$ lies on the interior side of the level sphere. The local checker constructs this cap from the actual face identifications and checks the substituted disk and its physical rim. Folding the bigon along this disk identifies its two $OW$ edges by an $S^3$-preserving ball replacement. The main numerical foot still has its old spoke to $U$, and the other end $G$ belongs to the old physical triangle $P$. [Relative bigon fold](merging-the-two-pole-edges-across-an-embedded-bigon.md)

## Tetrahedra and target order

| Operation in one checked job | Cost or size |
|---|---:|
| Ordinary resolved socket write | 26 added tetrahedra |
| Cells incident to the three page vertices immediately after the write | 291 old tetrahedra |
| Local subdivision of those cells | 1,295 added tetrahedra |
| Selected cap | 416 triangles |
| Entire replacement bigon disk | 420 triangles |
| Fold of that disk | $2(420+2)=844$ added tetrahedra |
| Write and return together | **2,165 added tetrahedra** |

The verifier runs both permutations with two sources and all six with three, taking the sources in main-rail order. The target sheets have one socket each. It follows both old edges of every printed path, reads the original source feet in order on the main rail, and recovers the terminal corner on each old target page using its construction flag. At width two the initial 4,118 tetrahedra become 8,448. At width three 6,027 become 12,522.

For each output, root the original main-rail tetrahedron with its original parameter corner order. Traverse adjacent chambers in the induced face order. A first visit gives the next chamber number and its transported corner order. For every facet write its neighbour number and all four corner images in the neighbour's assigned order. Equality of the full byte strings gives an isomorphism preserving that ordered root. At each width all permutations have the same string. A construction flag can track which physical singleton was used, and the main-rooted table has respectively two and six possible input orders. These comparisons concern those two widths and this choice of root. Run `python worklogs/verify_retired_register_return.py --through 3` with Regina available.
