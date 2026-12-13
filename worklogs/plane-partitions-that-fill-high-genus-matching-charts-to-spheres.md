# Two noncrossing partitions give sphere fillings on an exponential family of high-genus dessins

Let \(H=2k+1\), \(Tz=z+1\) on \(\mathbb Z/H\), and take a full cycle \(P\) for which \(TP\) is full as well. Put \(Q=T^{-1}P^{-1}\). The bipartite dessin with rotations \(P,Q\) has two vertices, \(H\) edges, one face, and genus \(k\). For \(H=4m+1\) we give at least \(4^m\) distinct rooted such dessins that have a linear-size triangulated \(S^3\) filling via the **same two chord-placement rules**. At least \(4^{m-1}\) of them have a cycle of length at least three in both attaching permutations. For these inputs the high-genus surface and the entire rooted dessin survive in the sphere.

## A tree criterion for arbitrary paired charts

In the face polygon the signed side occurrences follow the cyclic sequence
\[
        \ldots,u^-,(Pu)^+,(T^{-1}u)^-,(PT^{-1}u)^+,\ldots .
\]
Say that the minus and plus occurrences shown together both have position \(u\). Cross each edge from its positive side to its negative side. The crossing at plus position \(u\) ends at minus position \(Pu\); denote its based dual edge by \(p_u\). Choose any bijection \(F\) from minus positions to plus positions whose resulting matching is noncrossing in this polygon. Its arcs together with all crossings form disjoint closed curves indexed by the cycles of \(R=FP\). The traversal word is the forward product of the corresponding \(p_u\)'s, all with positive sign, since the connecting arcs lie in the face disk. On the opposite side choose a second noncrossing chart \(F'\), giving \(R'=F'P\). [Face and dual-edge conventions](longitudinal-surgery-on-short-elevations-in-the-two-window-covers.md#an-explicit-horizontal-surgery-with-a-known-homeomorphism-type)

Suppose \(c(R)=c(R')=k+1\), counting singletons. In the dual one-vertex presentation there are \(H\) edges and two surface-face relations whose abelianizations are \(\sum_u p_u\) and its negative. The classes of all \(k+1\) curves in one chart sum to zero, and this is their only integral dependency: their supports partition the edges and the only original homology relation identifies their sum with zero. Any \(k\) of the curves are homologically independent. Cutting along them is connected, since a disconnected cut gives a signed relation by taking the oriented boundary of a union of complementary components. Euler characteristic then makes the cut surface planar. Attach the corresponding handlebody. The omitted curve also bounds a disk in it: it lies on the boundary sphere of the cut-open handlebody and bounds a disk pushed into the ball. Apply this independently on the other side.

Form a bipartite multigraph \(J\) with the \(R\)-cycles as its left vertices and the \(R'\)-cycles as its right vertices. There is one edge, labelled \(u\), between the cycles containing \(u\). For the closed Heegaard filling \(N\),
\[
                   H_1(N;\mathbb Z)\cong\mathbb Z^{\,c(J)-1},
                  \qquad N\cong S^3\ \Longleftrightarrow\ J\text{ is a tree}.
\]
Indeed the two collections of cycle relators, including the redundant omitted curves, abelianize to the incidence matrix of \(J\) after reversing all right row signs. The old two surface-face relations are redundant in homology. A spanning forest gives Smith factors one on its incidence rank \(H+1-c(J)\). Since \(J\) has \(H+1\) vertices and \(H\) edges, connectedness makes it a tree. In its nonabelian presentation a leaf relator kills its one generator. Delete that edge in the neighbour's relator and proceed up the tree. This kills every \(p_u\); Poincaré gives \(S^3\). Conversely, a disconnected \(J\) gives positive first Betti number.

## Two fixed reflections and four repeatable choices

Take \(F=S:z\mapsto-z\) and \(F'=TS:z\mapsto1-z\). On the alternating rim both are reflections across a line between the slots, with endpoints joined by disjoint parallel chords. Now \(R'=TR\) and \(P=SR\). Write \(p_j=j,\ n_j=-j\) for \(1\le j\le k\), with \(n_0=0\); these lower-case site names are confined to this construction. The transpositions of \(S\) pair \(p_j,n_j\). Those of \(TS\) pair \(n_{j-1},p_j\). Together they form the alternating path
\[
                         n_0,p_1,n_1,p_2,n_2,\ldots,p_k,n_k .
\]

Choose a partition of all sites noncrossing in the cyclic order of \(T\). Give each block the reverse cyclic order to define \(R\). The noncrossing permutation identity gives \(c(R)+c(TR)=H+1\): its cycles are the blocks of a noncrossing partition relative to \(T^{-1}\); the complementary cycles can be counted by drawing each block inside the disk. In particular, if the partition has \(k+1\) blocks then the two chart cycle counts are both \(k+1\), and \(J\) is connected since \(R'R^{-1}=T\) is transitive.

To guarantee the two required full cycles for the original dessin, contract each block to one vertex. In each of two graphs separately insert the transpositions of \(S\) and \(TS\). If each graph is a tree, then \(SR\) and \((TS)R\) are full cycles. To see this, apply the disjoint transpositions successively to the block permutation \(R\). An edge of a tree always joins two distinct cycles at the moment it is added, by induction on the forest already added. All block cycles eventually merge into one. This test does not depend on how the vertices within each block are cyclically ordered.

Partition the alternating path into \(m\) strips of two pairs each, keeping \(n_{a-1}\) and \(n_b\) as the first and last sites of a strip of pairs \(a,\ldots,b=a+1\). Two successive strips have just the common site \(n_b\). In the cyclic order of a single strip use the following five local labels:
\[
            (0,1,2,3,4)=(n_{a-1},p_a,p_b,n_b,n_a).
\]
The local \(S\)-pairs are \(14,23\) and the local \(TS\)-pairs are \(01,24\). In the table, letters \(A,B,C\) name the blocks in their displayed order. Each pair of edges is a tree on the three blocks.

| Partition | \(S\) edges | \(TS\) edges |
|---|---|---|
| \(04\mid13\mid2\) | \(BA,CB\) | \(AB,CA\) |
| \(043\mid1\mid2\) | \(BA,CA\) | \(AB,CA\) |
| \(03\mid12\mid4\) | \(BC,BA\) | \(AB,BC\) |
| \(02\mid1\mid34\) | \(BC,AC\) | \(AB,AC\) |

Choose any of the four partitions in each strip and generate the global equivalence relation. At every shared site only the two blocks containing that site are identified. The strips occur in a chain, so restriction of the global partition to each strip gives its original local partition. Geometrically place the sites on a circle and separate successive strips by segments from \(n_b\) to the gap \(p_b\mid p_{b+1}\). These segments have disjoint interiors. Draw trees for the local blocks within the separated strips; neighbouring drawings meet only at their common labelled vertex. Thus different blocks remain disjoint and the result is a noncrossing partition. Its block count is \(3m-(m-1)=2m+1=k+1\). In each colour the contracted transposition graph is the union of the local trees with exactly one vertex identified at each join, again a tree. This proves both full-cycle conditions and the sphere criterion for every choice.

For a non-involutive subfamily fix the second partition in the first strip. Its three-element block remains inside one global block, so \(R^2\ne1\). The adjacent positive sites \(p_1,p_2\) remain singleton blocks, whence \(TR\) sends \(p_1\) to \(p_2\) and then to the next distinct site. Thus \((TR)^2\ne1\) as well. The other \(m-1\) strips remain independent.

## Size, rooting and the capacity of the criterion

The surface with its middle-level dessin has \(O(H)\) cells. Each side's face chart uses \(H\) noncrossing chords with disjoint interiors and a bounded triangulated collar at each endpoint. Triangulate the two sides separately and attach their handlebodies along the specified disjoint disk systems. The per-side mesh size is linear in the number of crossings of old edges, here \(H\). The two drawings need not overlay in one disk. [Relative mesh construction](separate-disk-fillings-of-one-face-maps.md)

Mark the oriented surface, the two distinct vertex types of its dessin, the edge incidences and the origin \(n_0\) of its cyclic face with a fixed finite palette. These data recover \(T\), \(P\) and hence \(R=SP\) in the numbered convention. An isomorphism carrying that marked origin fixes every site in the long face cycle; restrictions to the strips give the original word of \(m\) choices. If the origin is forgotten but the other data remain marked, at most \(H\) readings of the origin are possible. A uniform recoverable finite-palette subdivision therefore gives at least \(4^m\) distinct unmarked sphere triangulations of at most \(CH\) tetrahedra for a universal \(C\). [Recoverable stellar marking](recovering-a-rooted-dessin-from-one-fibre-filling.md#retaining-a-finite-marking-at-linear-cost)

More generally this two-chart test has at most exponential capacity. If \(J\) is a tree, its ribbon thickening has one boundary cycle, with the rotations \(R^{-1}\) and \(R'\) on the two colours. Consequently \(\nu=R'R^{-1}=F'F^{-1}\) is a full cycle. For fixed \(F,F'\), equality \(c(R)+c(\nu R)=H+1\) makes \(R\) a noncrossing permutation relative to \(\nu^{-1}\), allowing at most \(\mathrm{Cat}_H\) values of \(P\). There are at most \(\mathrm{Cat}_H\) noncrossing matchings in each chart on the \(2H\) sites of the disk. Therefore at most \(\mathrm{Cat}_H^3\) rooted permutations pass the criterion, including when both charts vary. [Block and incidence verifier](verify_plane_partition_sphere_blocks.py)
