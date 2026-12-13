# Transferring a bridge past a previously registered cap centre

Cap centres can carry a literal pairing graph in the final three-sphere even when the next insertion needs an exterior direction that the paired cap split off. The following construction transports a bridge twice. Its short lower support and its two marked germs admit separate checks on the actual identifications. The latter check matters when passing from the chronological sphere to a small sphere.

Use the [private bridge](returning-through-private-bridge-directions-on-the-connector-cusp.md) at the source of each cap. A sensor with bottom centre $s$ encloses two adjacent virgin source pairs. Their caps have packet bridge centres $k,c$, respectively, and new filling centres $H,Z$. Use a distinct, numerically registered reference target for the first source and a distinct, numerically registered data target for the second. Each source is on the inside and each target is on the outside of the sensor. The parameter $v$ below denotes one material vertex. Its different physical $Gv$ edges are the vertices of the routing graph, and must be distinguished throughout.

For the first cap, start the return from the source along $Gv,Gs,Gv$ and then use an exterior route of old structural directions to the reference target. Transport its fresh $Gk$ bridge along both banks of these two steps. The four $0$–$2$ moves add eight tetrahedra. On either bank of the first cap, the consecutive tetrahedra on offsets three and four of its polygon give adjacent faces for a route $X,GH,O$. Here $X$ and $O$ are physical $Gv$ edges on that bank. The bridge transport gives a $Gk$ face at $X$, and another at the second source $U$ in the same island. In the second cap take the route

$$
 U,Gk,X,GH,O,
$$

followed by an exterior structural route to the data target. Its new equatorial disk now contains an actual $HZ$ edge. Its head, including the $qvZ$ germ at its data target, remains in place.

Perform the second bridge transport along both banks of these four steps using $Gc$ as bridge. The eight $0$–$2$ moves add sixteen tetrahedra. Each individual move makes a particularly useful distinction. Cutting on $Gxc$ and $Gxy$ splits the physical axis $Gx$ into two daughters. Both daughters see a face of each of these two types, and the pillow also supplies one output face $Gyc$ without splitting $Gy$. Thus even the daughter of $O$ isolated from the old structural edge directions acquires a genuine $Gvc$ face. The two terminal faces use the same $Gc$ direction. Omitting the second transport can disconnect a target from the next return. Detecting this requires testing the actual virgin $Gv$ directions, including directions with degree zero in the remaining structural routing graph.

The lower support for one pair consists of the following twenty triangles.

* Take the two-triangle private disks for $s,k,c$.
* Include one lower triangle from each of the four and eight pillows in the two transports.
* Include the original two equatorial triangles $Hvs$ and $Hsv$ from the first cap's return across the sensor. They involve different physical $Hv$ edges.

The last two triangles connect the $v,H,v$ portion of the second transport to the earlier sensor disk. A test of the lower carrier must retain the actual face and edge indices, because the endpoints with parameter name $v$ coincide. For the two-pair history $(1,0)$ on the stock with source groups of width seven followed by the two target registers, each prefix of this face set is connected with $b_1=b_2=0$ over $\mathbb F_2$. Thus each prefix has a ball as regular neighbourhood. In fact the neighbourhood is an orientable submanifold of the ambient $S^3$, its boundary has genus zero by half-lives half-dies, and the equality $b_2=0$ implies it has only one boundary component by the pair sequence. PL Schoenflies then applies. All possible true bottom edges of the structural routing faces at that prefix belong to the carrier. The graph on the four registered filling centres consists of the two matching edges, with no parallel edge.

The mark through $q,H,Z$ still has a relative position inside this ball. Cutting the actual $H$-link on its incidences with the twenty triangles separates the $qH$ and $HZ$ directions. At a first-cap polygon of length five the components have ten, eight and four triangles. The $qH$ direction belongs to the ten-triangle part and $HZ$ to the eight-triangle part. At length nine the first component has eighteen triangles, with the other two sizes unchanged. A path in a small $H$-link avoiding the lower carrier consequently cannot retain the match. A shortening argument that replaces the carrier ball has to control how the two marked positions are reconnected relative to the exterior strips.

The [Regina verifier](verify_two_transfers_at_a_paired_source.py) constructs both transports and checks the unique centre edges, lower homology, underlying sphere, and link sectors. Run it with the positional arguments `1 0` for the example above. It gives first-pair polygon lengths $5,7$, second-pair lengths $9,11$, forty lower triangles in total, and an ambient three-sphere with 652 tetrahedra. These are chronological volumes, before any proposed shortening.
