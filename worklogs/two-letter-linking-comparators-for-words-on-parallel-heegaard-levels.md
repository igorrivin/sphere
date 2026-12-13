# Reading a word from linking between parallel Heegaard levels

Write a word \(w_1\cdots w_b\) on a cyclically ordered alphabet of \(h\ge 2\) letters, and let \(d(i,j)\) be the shorter cyclic distance. There is a triangulated \(S^3\) of size

\[
 O\!\left(h+b+\sum_{t=1}^{b-1}\log(1+d(w_t,w_{t+1}))\right)
 \tag{1}
\]

containing an embedded link with four component roles. The absolute linking numbers recover the word up to one simultaneous renaming of its alphabet. Naming the initial alphabet once recovers the exact word. Neither the order of its event components nor the order of its comparison components is supplied. The construction works for an arbitrary concatenation of different permutations. There is one pair of alphabet probes per letter across the entire concatenation.

## The curves

Use the standard genus-\(h\) Heegaard splitting obtained by connected sum of the genus-one splittings of \(S^3\). Give its surface a collar ordered from the inside handlebody outwards. In each punctured torus of the connected sum choose a longitude \(a_i\) of the inside handle and its meridian \(b_i\), with preferred zero framings. For an early copy of \(a_i\) and a later curve of class \(v\), the absolute linking number is the absolute coefficient of \(b_i\) in \(v\). For an early curve of any class and a later copy of \(a_i\), the linking number is zero. Indeed in a single summand an inner longitude and outer meridian link once, an inner meridian bounds a disk towards the inside, and an outer longitude bounds a disk towards the outside. Distinct summands are separated. Linking factors through the two surface homologies since a bounding surface chain on either level misses the other level.

Install near probes \(A_i=a_i\) at the beginning and far probes \(B_i=b_i\) at the end. The event curve \(E_t\) is a copy of \(a_{w_t}\). Between consecutive events \(E_t,E_{t+1}\) put one comparison curve \(D_t\). For different adjacent letters \(i=w_t\) and \(j=w_{t+1}\), take a band sum of \(b_i\) and the primitive slope \(a_j+2b_j\), through the central part of the connected sum. This is one simple curve with coefficients of absolute values one and two on the respective meridians. For \(i=j\) take \(D_t=b_i\). The four roles distinguish the two kinds of probes, the events and the comparisons. Orientations can be forgotten.

## Reconstructing time from the link

The probes pair intrinsically since \(|\operatorname{lk}(A_i,B_j)|=\mathbf 1_{i=j}\). Each event links exactly the far probe of its letter. The nonzero linkings of a comparison with the near probes reveal its source and target letters, with weight one for the source and weight two for a distinct target. A comparison meeting a single near probe has the same source and target.

For any event of letter \(i\), record the set of comparisons it links. This is exactly the set of later comparisons supported on \(i\). For successive occurrences of the same letter these sets decrease strictly. In fact the comparison immediately after the earlier occurrence touches that letter and precedes the later occurrence. Thus inclusion orders all events of each letter without their time stamps.

Consider any comparison from \(i\) to \(j\). Its predecessor is the last linked event of letter \(i\) in that order. Its successor is the first unlinked event of letter \(j\). Both exist by construction, and these rules also hold when \(i=j\). The decoded directed edges are exactly the edges between consecutive positions of the input word. For a one-letter word the unique event suffices. Cutting the resulting path into blocks of a prescribed length reads an ordered list of permutations. One common alphabet renaming accounts for all ambiguity even if the number of blocks is arbitrarily large.

## A sparse mesh for the comparisons

Draw the surface as a sphere with \(h\) holes capped by once-punctured tori. A central disk has \(h\) slots in alphabet order. Give the strip between its rim and the holes a constant-size patch per hole. A disk built of rings of successively halved lengths has bounded valence, size \(O(h)\), and an embedded path joining slots \(i,j\) through \(O(1+\log(1+d(i,j)))\) triangles. Move inwards until the shorter interval of slots occupies a bounded number of sectors, pass across them, and move back out. The unused side of the strip closes with a second linear-size disk. The fixed punctured tori have constant-size meshes for the three local slopes needed above. A narrow doubled track along the indicated path supplies the two sides of the band connecting the selected slopes. Only this one curve uses that level. The two complementary handlebodies admit linear caps with these surface charts. For example take the standard side-by-side connected sum of constant torus splittings and separate off the tori along their boundary circles by disjoint compressed neck disks. Each cap has one punctured solid torus per handle and a complementary central ball. Each disk and punctured torus costs a constant and each central ball can be coned on its given boundary. [Logarithmic slot paths and sparse prism meshes](ribbon-expander-hopf-pages.md)

Place the four roles of curves on the specified levels of the collar. Simultaneous probes on different handles have disjoint supports. In each triangle prism, insert horizontal slices only at levels with passages through that triangle, plus its end levels. Triangulate each side wall with the union of its two constraint lists, also placing all levels required by the bounded star of each corner on the corresponding vertical edge. Inside the slices keep the curve segments, and cone the boundary of each resulting slab. All charges are linear in the base mesh size and total passages. This gives (1), including the actual embedded link. Fixed subdivisions and finitely many simplex roles suffice to distinguish the four families in an unlabelled triangulation.

## Different permutations at subfactorial cost

Let \(d\) divide \(h\), with \(2\le d\le h\). Group consecutive alphabet letters into blocks of size \(d\). In each print round list all blocks in order and choose an independent permutation inside every block. This gives

\[
 M=(d!)^{h/d}
\]

possible full permutations per round. Cyclic jumps, including between rounds, have size at most \(2d\). For \(B\) rounds (1) costs \(O(h+Bh\log(2+d))\). There are \(M^B/h!\) or more distinct four-role link readings with anonymous probes. Requiring all rounds to print different permutations gives \((M)_B/h!\) when \(B\le M\), where \((M)_B\) is the falling factorial. The preliminary alphabet cost is paid once. For growing \(d=h^{o(1)}\) the size per permutation is \(o(h\log h)\), and its available logarithmic inventory is \(\Theta(h\log d)\) per round before the one alphabet quotient.

For this particular distance charge the sum of logarithmic jumps plus \(O(b+\log h)\) also bounds the bit length of a direct word description. Encode the first letter, then the direction of each jump and its magnitude with a self-delimiting integer code. Thus reducing the mesh charge on long jumps, or using some different feature of the spheres beyond these linking vectors, is necessary to obtain unbounded information per tetrahedron from this construction. [Shared catalogue of surface charts](a-shared-sphere-for-the-full-surface-chart-catalogue.md)

## A lower inventory for unmarked spheres

The four-role link can be converted to unmarked spheres of size still bounded by a constant multiple of (1), with a unique decoding. We can also remove the alphabet quotient in this version. In the near probe level, take the ordered slot path around the rim of the central disk, cutting the rim between the first and last slots. From each slot a private spoke crosses its adjacent strip and reaches the corresponding near probe at a single vertex inside that punctured torus. The slopes and these spokes have fixed local meshes. Use separate edge roles for the path, its spokes and the first spoke. The alphabet order is now intrinsic to this marked graph and the extra mesh costs \(O(h)\).

Take a genuine simplicial triangulation \(K\) carrying these edge roles. The prism construction allows this with a fixed refinement. Starting instead with an embedded edge graph in a generalized triangulated sphere, two derived subdivisions suffice to reach a genuine simplicial \(K\), preserving the roles on its subdivided graph. In the first subdivision all vertices of any parameter simplex have distinct old dimensions, so no two faces of that simplex are identified with each other and its closure embeds. The second subdivision is the order complex of these embedded cells. Both subdivisions multiply the input size by an absolute constant. In \(\operatorname{sd} K\) every vertex has at least eight distinct neighbours. A triangular face has six proper nonempty faces and two tetrahedral cofaces. An edge has two endpoints and at least three cofaces of each higher dimension. A tetrahedron has fourteen proper nonempty faces, and the original vertex links are simplicial two-spheres. Each tetrahedron of \(\operatorname{sd} K\) is a complete flag consisting of one simplex in each original dimension.

For each coloured original edge choose one flag tetrahedron containing its barycentre as the dimension-one vertex. Different edges choose different flag tetrahedra. Give all flags two additional header bits. Choose adjacent original tetrahedra \(\sigma=vabc\) and \(\tau=vabd\) across \(vab\). Set the first bit on the flags \((v,vc,vca,\sigma)\) and \((v,vd,vdb,\tau)\). They meet just at the barycentre of \(v\). Set the second bit on \((v,va,vac,\sigma)\) and \((a,va,vab,\tau)\). They meet just at the barycentre of the edge \(va\).

At each flag encode the triple of its edge role (including zero) and both header bits by one bounded tower height. Use height zero for the all-zero triple and different positive heights for all other triples. This also records an ordinary edge mark occupying a header flag. In a flag of positive height insert a stellar centre, then repeat inside the child tetrahedron incident to one fixed original boundary face, until the tower reaches its specified height. Each insertion adds three tetrahedra. Old vertices keep all their neighbours. In each nonempty tower only its newest centre has four neighbours. Every earlier centre gains its successor as a fifth neighbour. Delete all four-valent centres by the inverse stellar move, repeat until there are none, and record the insertion chains while undoing the moves. The towers have disjoint interiors, so these peels commute between towers. On reaching \(\operatorname{sd}K\) each tower has identified its original flag and its triple.

The rank colouring of a barycentric triangulation is unique up to global permutation, since an assignment on one tetrahedron propagates across each adjacent facet and the dual graph is connected. The singleton intersections of the header pairs fix the two colours for dimensions zero and one. The other two are also distinguished by their respective three and four original vertices. At every flag that had an edge role, recover the original edge from its dimension-one barycentre and its two dimension-zero endpoints. This recovers the embedded coloured graph, including all linking data. Consequently for some absolute \(C\), with \(S_n\) counting unlabelled sphere triangulations on \(n\) tetrahedra,

\[
 \sum_{n\le C(h+Bh\log(2+d))} S_n \ \ge\ (M)_B \qquad (1\le B\le M).
\]

Allowing repetitions gives \(M^B\) with the same cutoff. The conversion pays a constant volume factor for the intrinsic roles and preserves every reading. The logarithmic inventory per tetrahedron certified by this estimate stays bounded even when \(d\) grows.

## How much genus can be retained across the same levels?

On ordered parallel copies \(F_1,\ldots,F_s\) of a genus-\(h\) Heegaard surface in \(S^3\), keep embedded graphs \(G_i\). Let \(g_i\) be the total genus of their surface regular neighbourhoods. Write \(r_i\) for the rational rank of the matrix of ordinary linking numbers from **all** cycles in the earlier graphs to cycles in \(G_i\), and set \(r_1=0\). Then

\[
                           \sum_i g_i\ \le\ h+\sum_i r_i .
\]

In particular, if the graphs can be put in disjoint balls, their total retained ribbon genus is at most \(h\). The same bound holds when all interlevel linking numbers vanish, regardless of geometric splitting.

To prove the inequality, identify the parallel surface homologies and split \(H_1(F;\mathbb Q)=A\oplus B\) into the two meridian spaces, ordering these so \(A\) bounds on the outside. Both are Lagrangians and they are complementary by Mayer–Vietoris for \(S^3\). Up to an overall sign the bilinear linking form from early to late is \(L(x,y)=\langle P_Ax,P_By\rangle\), where brackets denote surface intersection and \(P_A,P_B\) are the projections. Indeed inside meridians on the earlier level and outside meridians on the later level pair to zero, and \(L(x,y)-L(y,x)\) is, up to sign, surface intersection by sliding one representative across the other in a collar.

Put \(V_i=\operatorname{im}(H_1(G_i)\to H_1(F))\) and \(U_i=\sum_{j\le i}P_A V_j\). Evaluation against \(P_B V_i\) has rank \(r_i\) on \(U_{i-1}\) by definition. Its rank on \(U_i\) is therefore at most \(r_i+\dim U_i-\dim U_{i-1}\), which also bounds \(\operatorname{rank}(L|_{V_i\times V_i})\). Antisymmetrization can at most double rank. The antisymmetric form on \(V_i\) has rank \(2g_i\) since its pullback to \(H_1(G_i)\) is the intersection form of the ribbon neighbourhoods. Summing the rank inequalities proves the claim.

Equality can hold at any length. Take a spine of one punctured torus on each of the parallel copies of a standard genus-one Heegaard surface. Each retained genus is one and every \(r_i\) after the first is one. Reusing genus in a common collar can be measured by actual linkings even when separate balls for the individual readouts are unavailable.
