# A product between the two singular vertex links of the unfolded station assembly

Keep the four-face disk in the connected comparison station and omit its pole fold. Glue copies along the two prescribed orders, including the two original root tetrahedra. Let \(R=(1\ 2)(3\ 4)\cdots(2r-1\ 2r)\) pair the sites and let \(T\) be the cyclic prescribed \(Y\) order. Put
\[
 c=\#\operatorname{cycles}(RT^{-1}),\qquad g=(r+1-c)/2.
\]
There is one closed pole link of genus \(g\) and one boundary pole link of genus \(g\) with a disk removed. For \(g=0\) these are the ordinary interior and boundary links. The station disks supply the same marked ribbon graph on the two links, with a product of its regular neighbourhoods between them. This statement applies before and after the individual tunnel refills. [Connected station and folded interface tables](the-two-relative-components-of-the-local-ordered-tunnel.md)

### The two surfaces

In the boundary of one relative station the two numerical interface triangles share both radial edges at their copy of the pole \(P\). Its link there is a two-sided polygon. The other copy of \(P\) meets the four prescribed interface triangles. Its link is a quadrilateral with sides, up to reversal and cyclic order,
\[
 O^-,O^+,E^-,E^+.
\]
Here \(O\) and \(E\) denote the odd and even sites at that station. The negative and positive faces of a single site meet at its \(PF\) direction. The other two corners of the quadrilateral are the two different \(PB\) directions. At \(B\) the four interface sides follow the reverse cyclic order. The intervening boundary arcs occur between the two faces of each single site.

Glue the positive side of site \(z\) to the negative side of site \(Tz\). In the resulting pole link the \(PF\) corners form a single orbit. The \(PB\) corners are indexed by the cycles of \(RT^{-1}\): starting with the negative occurrence of \(z\), cross its matched seam backwards to the positive occurrence of \(T^{-1}z\), then follow the same pole-to-black corner to the negative occurrence of \(RT^{-1}z\). The resulting quadrangulation has \(r\) faces, \(2r\) edges and \(1+c\) vertices. Its Euler characteristic is \(1-r+c=2-2g\). The numerical bigons glued in order run from one face of the root to the other. In the pole link they insert a disk strip across the distinguished seam of the prescribed polygon. Suppressing the consecutive two-sided polygons gives the quadrangulation just described. At the black vertex the intervening boundary arcs truncate the single \(PF\)-corner orbit in this reversed diagram. The link therefore has the same genus, with one boundary circle. The other global directions join polygon fans across their incoming and outgoing *single-site* corners, or lie in the interiors of the station packets. They have the ordinary manifold links.

In particular, if the odd and even positions form two separate packets, \(g=0\) exactly when the even order reverses the odd order of pairs. To see this, draw the paired chords on the \(2r\)-gon. Its orientable ribbon neighbourhood has genus \(g\) by the same orbit count. Genus zero is equivalent to a noncrossing chord pairing in the given order. Two chords connecting points on opposite packets cross whenever their paired endpoints occur in the same linear order on both packets. This calculation distinguishes the actual singularities from the handlebody rank of a smooth completion.

### The material graph between them

Use one edge of a graph \(\Gamma\) for each retained four-face disk. Its ends are the two true \(PB\) directions on that disk. Thus its darts are the sites, its involution is \(R\), and the rotation of darts at graph vertices is \(RT^{-1}\) up to a simultaneous orientation reversal. The graph is connected since \(R\) and its rotation generate a group containing the full cycle \(T\). It has \(c\) vertices, \(r\) edges and one face: the face permutation is conjugate to \(T^{-1}\). Its regular neighbourhood is the compact genus-\(g\) surface with one boundary component. Explicitly, in each pole quadrilateral take the arc joining the two \(PB\)-corner directions. The union of these arcs is \(\Gamma\). Cutting the pole link along the graph leaves a single complementary disk around the \(PF\) orbit.

The union of the original four-face disks is the suspension of \(\Gamma\), with tips at \(P\) and \(B\). The interior of each disk is private to its station. Within the relative packet its intersection with the packet boundary is precisely its two \(PB\) sides, including their endpoints. The port identifications match the pole and black endpoint of each full side. Thus even a loop edge of \(\Gamma\) just identifies the two lateral sides of the corresponding suspension cell. Removing small neighbourhoods of \(P\) and \(B\) leaves rectangles attached to the intervals of \(PB\) edges. Around each such interval the cyclic order of the incident rectangular sectors stays constant; it is the link of the interior of that edge. Take small disk neighbourhoods of these vertex intervals and strip neighbourhoods of the rectangles. They glue as \(N(\Gamma)\times[0,1]\). This gives an actual product between the two marked punctured surfaces, with matching graph darts. Subdividing the fixed disk and edge sectors by a bounded amount per incident cell gives size \(O(r)\).

Refilling the tunnel inside a single station gives a 376-tetrahedron ball. The four prescribed interface triangles form a disk with two opposite boundary vertices identified at \(B\). The complementary boundary regions have 22 and 28 triangles. The numerical bigon lies in the 22-triangle region. The product preserves the association between the two links during a proposed joint repair. A sphere count would also require a suitably small completion of these registered ends and control of its inverse.

The [native assembly](verify_unfolded_station_links.py) provides the connected station with or without its tunnel refill, every translated disk and annulus face, and both of its pole-edge occurrences. It checks the actual link Euler characteristics, boundary counts and \(PB\)-direction orbits after the prescribed gluings. To reproduce the rank-four checks, run `python3 worklogs/verify_unfolded_station_links.py --rank 4 --refill` with Regina on the Python path.

### How much can be spent on the two registrations

With the odd order fixed, let \(A(r,g)\) count the even orders giving genus \(g\). Write the odd order as \(1,\ldots,r\) by renumbering the pairs, and write the even order as \(\pi_1,\ldots,\pi_r\). Insert a new paired label \(0\) and temporarily close the two packets separately as cycles \(\alpha=(0,1,\ldots,r)\) and \(\beta=(0,\pi_1,\ldots,\pi_r)\). In the alternating return permutation, the two new darts merely subdivide two old arrows: odd \(1\) formerly returned to odd \(\pi_r\) and now passes through even \(0\); even \(\pi_1\) formerly returned to even \(r\) and now passes through odd \(0\). Thus the cycle count is unchanged. First return to the odd darts now gives \(\beta^{-1}\alpha^{-1}\), so \(c=\#\operatorname{cycles}(\alpha\beta)\). Every long \(\beta\) occurs once. The long-cycle product formula gives
\[
 A(r,g)=\frac{2}{(r+1)(r+2)}
              \left[{r+2\atop r+1-2g}\right],
\]
where the bracket is an unsigned Stirling number of the first kind. The independent choice of odd order contributes the factor \(r!\). [Long-cycle product sectors](exact-sectors-of-the-doubled-two-strip-roots.md)

For \(1\le 2g+1\le r/2\), the bracket is the elementary symmetric polynomial of degree \(k=2g+1\) in \(1,\ldots,r+1\). Using only the terms from the largest half of these entries gives the lower bound \((r^2/(4k))^k\). The upper bound \((C r^2/k)^k\) follows by expanding \((\sum_{j=1}^{r+1}j)^k/k!\). Consequently
\[
 \log A(r,g)=4g\log r-2g\log(2g+1)+O(g+\log(g+1)).
\]
At \(g=\lfloor r\log^*r/\log r\rfloor\), the inventory beyond \(r!\) has logarithm \((2+o(1))g\log r\). Even after a hypothetical repair forgets one freely paired bank per genus, at logarithmic cost \(g\log r+O(r)\) beyond the existing \(r!\) pairing allowance, the surplus would be \((1+o(1))r\log^*r\). This last accounting assumes a linear-size sphere completion retaining the registered data with the stated loss.
