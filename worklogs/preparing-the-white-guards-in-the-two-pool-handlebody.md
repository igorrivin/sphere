# Preparing the white guards in the two-pool handlebody

Let the white vertex order in the [two-pool dessin](factorial-dessins-with-many-identity-crossings-at-their-vertices.md) be

$$
    0,y_1,x_1,\ldots,y_g,x_g.
$$

Write $x_0=0$. Cut along the first disk system, cap the resulting sphere's holes by the disk spots, cone the sphere to $P$, and identify the two spots of each pair. The $g+1$ hub edges $WF_{x_j}$ survive the cuts. Each has its own conical triangle $PWF_{x_j}$, and all these triangles have the same physical $PW$ and $PF$ edges. Their order in the link of $PW$ is the restriction of the white vertex order to the hub edges, up to reversal. Cutting the normal arcs changes the other corners between successive hub edges and leaves this order intact. The tetrahedron occurrence data, the paired spots and the five original faces for each later primitive compression are given by the [coned-handlebody construction](verify_two_pool_coned_cut_handlebody.py).

**Preparation.** With exactly $4g+2$ additional tetrahedra one obtains distinct boundary vertices $V_0,\ldots,V_g$, interior edges $V_{i-1}V_i$ for $1\le i\le g$, and $g$ pairs of conical faces with these properties.

* Pair $i$ uses a flank of the hub $x_{i-1}$ and a flank of $x_i$. The two faces have exactly the same true $PW_i$ and $PF$ edges and distinct boundary $WF$ edges.
* The $PW_i$ are pairwise distinct. The two unspent wrap flanks also have a private $PW$. All $2(g+1)$ flanks use one physical $PF$ edge, with a different boundary $WF$ edge on each flank.
* All five original face pairings for each primitive compression have their original tetrahedron occurrences and gluing maps.

For each $j$, thicken the original hub edge on the cut sphere into a disk with two boundary arcs from $W$ to $F$. Put $V_j$ inside and join it to $W,F$. The disk is now two triangles $WFV_j$ attached along both $WV_j$ and $FV_j$. Coning gives two tetrahedra per hub. Equivalently, open the old $PWF_{x_j}$ face, attach a tetrahedron $PWFV_j$ to each bank, and pair their $PWV_j$ and $PFV_j$ faces. This is precisely the cone on that disk expansion prior to reidentifying the disk spots. The two old conical $PW,PF$ edges are still single edges. The two boundary $WF$ flanks and the separator triangle $PWV_j$ are now actual simplices.

Keep the sector from $V_g$ to $V_0$ as the wrap sector. For $i=1,\ldots,g$, perform a 0-to-2 move on the $PW$ edge containing this sector, at the faces $PWV_{i-1}$ and $PWV_i$. In its cyclic edge link the two chosen cuts separate the arc of sector $i$ from the wrap. After the first move the separator at $V_{i-1}$ can have several copies. Choose the copy at the edge containing the wrap. The open arc between it and $V_i$ contains the two facing flank corners. Closing that arc by one new sector gives $PW_i$. Closing the complementary arc leaves the wrap and all later cuts on a single $PW$ edge. This gives the induction, including the final cut where the complementary arc consists of the remaining wrap sector with previously added sectors. The opposite vertices $V_{i-1}$ and $V_i$ of the two faces are distinct, and the move inserts the degree-two edge between them. Each move adds two tetrahedra. Each separator contains $W$, whereas the five primitive-compression faces $PBF_y,PFm,PBm,Pmc^+,Pmc^-$ all avoid $W$. The initial expansions open only $PWF_{x_j}$. The topology of the handlebody is preserved throughout.

The [native Regina verifier](verify_two_pool_native_guards.py) records the two face banks of each hub by tetrahedron and local corners before subsequent moves. It independently checks the cyclic order and reads the private $PW_i$, the common $PF$, both boundary $WF$ edges, and each chronological edge from the final incidence table. It also checks all $5g$ primitive face gluings against their original maps. The option `--through 5` checks all 153 input orders of genera 1 through 5. The resulting handlebodies have $24g+4$ tetrahedra.
