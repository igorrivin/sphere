# Which matchings survive inside the polygon disk

With a private cycle inside the polygon, the two-pole resolution preserves all Catalan many noncrossing matchings at \(64g\) tetrahedra. An ordered triple of final vertices reads the archive up to dihedral symmetry. More generally every refinement stored in a single planar polygon disk, of linear size and with the same two-panel pivot charts, gives at most exponentially many final tables. The restriction is on the location of the archive. [Two-pole resolution](a-linear-two-pole-resolution-of-every-polygon-schema.md)

## Extend a prescribed matching to a one-vertex schema

Arrange \(2g\) real side occurrences \(r_1,\ldots,r_{2g}\) cyclically, and choose any noncrossing perfect matching. Its chords match odd positions to even ones, since the two sides cut off by a chord each have an even number of remaining endpoints. Replace every odd occurrence \(r_{2i-1}\) in the word by \(a_i,r_{2i-1},\bar a_i\). Match \(a_i\) to \(\bar a_i\), and use the given pairs at the real occurrences. All side identifications reverse boundary directions.

To verify the single vertex, attach oriented bands to a disk in the facial order of the \(4g\) side occurrences. Its boundary components count the vertices of the side-paired surface. Its mod-two intersection matrix, in the order of dummy bands and then their paired real partners, has zero diagonal blocks and identity off-diagonal blocks. Indeed, each short dummy chord crosses just the real chord whose odd end it encloses, and the real chords are noncrossing. The intersection form therefore has full rank \(2g\). As the band surface is connected with first Betti number \(2g\), it has one boundary component and genus \(g\).

## Linear disk and persistent inverse

Subdivide every side \(s\) at a private midpoint before pairing it with its mate. Put two private concentric cycles \(X=(x_s)\), \(Y=(y_s)\) inside the polygon, each with one vertex per augmented side. Join \(x_s\) to both ends and the midpoint of side \(s\). Fill the remaining triangular gap at the corner between sides \(s,s+1\). Triangulate the annulus between \(X,Y\) with two triangles per site, joining \(y_s\) to \(x_s,x_{s-1}\).

Inside \(Y\), draw the prescribed real chords between corresponding sites. Subdivide each chord at its own vertex \(u\) and cone each complementary polygonal region from a private vertex. There are \(12g\) triangles in the outer collar, \(8g\) between the two cycles and \(8g\) in the interior regions. The last count is the outer \(4g\) segments plus four boundary incidences per subdivided chord. Suspending gives \(56g\) tetrahedra. The two-pole resolution adds \(8g\). Its disks use the original boundary loops, their midpoints and the new cap vertices. The interiors of both private rings and the chord disk remain intact.

Mark the poles \(Q,H\) and the old polygon vertex \(W\). Let \(I\) be the common material neighbours of the two poles, omitting \(W\). Count different adjacent vertices throughout. The new cap tips stay adjacent only to their own pole among the two. Among \(I\), the vertices touching \(W\) with at least two neighbours in \(I\) are precisely \(X\). Each boundary midpoint daughter from one original side occurrence has just its one \(x_s\) in \(I\). Among \(I\setminus X\), exactly the \(Y\) vertices have two \(X\)-neighbours. The induced graph on \(Y\) is the intact cycle. Among the remaining vertices in \(I\), precisely the chord midpoints have two \(Y\)-neighbours. Every region cone sees at least three. Each region touches an arc of the \(Y\) boundary between two different real sites, and the real sites alternate with unused sites. The two true edges at each midpoint record its pair of sites.

With \(N=64g\), there are at most \((4N)^3\) ways to choose the ordered vertex triple and \(8g\) ways to root and orient \(Y\). Thus at least
\[
    \frac{\mathrm{Cat}(g)}{8g(4N)^3}
\]
unmarked spheres occur. The [native verifier](verify_polygon_chord_archive.py) constructs the disk, performs the paired cap and fold steps, and runs the inverse using only the triple. It tests all 64 matchings across genera one through five and recognizes their final spheres.

## A bound for every planar archive in this construction

Allow an arbitrary triangulated disk with \(t\) triangles, arbitrary interior vertices, and the two specified half-edges along each original polygon side. Take its double cone after the side pairings as above. The two-pole reductions remove all gluings across the matched side occurrences. For each individual occurrence the two new cap tetrahedra and their attachments lie within its own two half-faces, with boundedly many choices of polar side and bank order. All other gluings descend from the unpaired triangulated disk. In particular the final table can be specified by that single disk and \(O(g)\) bits, regardless of which real or dummy side corresponded to an occurrence on the other side of the input matching. Interior vertices can have arbitrary degree.

For completeness one can encode a rooted triangulated planar disk with \(t\) triangles in \(O(t)\) bits. Choose an embedded spanning tree and store it by its plane contour. Cut the sphere open along that tree after marking one face as the exterior. Store the numbers of nontree half-edges in the successive corners, in unary. The nontree edges pair these half-edges without crossings in the cut disk, so a parenthesis word stores the pairs. The distinguished boundary, root and augmented side positions take at most \(O(t)\) further bits. Thus for \(t=O(g)\) this entire class has only \(\exp(O(g))\) outputs. An archive incorporating extra three-dimensional attachments is outside this count.
