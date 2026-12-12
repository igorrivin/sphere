# Separate the bank comparisons from the numerical anchors

In the [four-turn sphere construction](adjacent-bank-square-fillings-with-freely-ordered-knot-blocks.md) there are \(r+1\) banks, \(g\) real blocks, and an exterior block \(*\). The graph of punctured three-spheres is \(K_{r+1,g+1}\). The following choices give exactly \(rg\) square fillings and separate the cost of comparing the bank data from the cost of retaining their original numbering.

* Choose a tree \(R\) on the banks after seeing their permutations. For every bank edge \(ab\in R\), choose a tree \(T_{ab}\) on the \(g\) real blocks. Use the square \(a,u,b,v,a\) for each \(uv\in T_{ab}\).
* Choose another tree \(A\) on the banks. For each \(ab\in A\), choose any real block \(u_{ab}\) and use \(a,*,b,u_{ab},a\).

For any disjoint material tracks with these interface crossings and with the protected markings disjoint, the longitude fillings give \(S^3\). First prune leaves of \(A\) at the dummy interfaces. Only the second set of squares appears there, so the punctured leaf spheres kill all their meridians. Now prune leaf banks of \(R\), and at each such bank prune its remaining \(T_{ab}\) from the leaves. The other punctures from the second set already represent trivial meridians. All the drilled meridians therefore vanish. For the longitude calculation use the bank-0 star and the dummy-column star as a spanning tree of the graph. Write \(x_{a,u}\) for the free socket letters, with \(x_{0,u}=x_{a,*}=1\). Along \(ab\in R\), if all \(x_{a,u}=y_a\) on the real blocks, the first set of squares gives
\[
                       y_a x_{b,u}^{-1}x_{b,v} y_a^{-1}=1 .
\]
Hence all \(x_{b,u}\) have one value \(y_b\). Rooting at 0 gives one value in every bank. The second set of squares equates \(y_a=y_b\) for every \(ab\in A\), irrespective of the chosen \(u_{ab}\). Since \(y_0=1\), the full group is trivial. This uses the longitudes as words in a free group before filling.

## Geometric price of the numerical path

Take \(A\) to be the numerical path, and choose a circular order \(O\) of the banks in which \(R\) has no crossing chords. A preorder of a rooted plane \(R\) is one such order. Use \(O\) for the freely chosen socket cycle at every real block. Suppose each \(T_{ab}\) is noncrossing separately in the two corresponding bank orders of the real blocks. As in the adjacent-bank construction, let \(p_{ab,u}\) match its incident branches in these two orders, and let \(t(p)\) count a material relative port with ordered ends. Put
\[
                        W=\sum_{ab\in R}\sum_{u}t(p_{ab,u}).
\]
The comparison tracks use \(O(rg+W)\) cells. At a bank, put the noncrossing tree diagrams for its incident \(R\)-edges into parallel disk layers in the order induced by the common drawing of \(R\). At a real block, put the comparison boxes along that drawing, with their indicated branch port inside each box. All genuine comparisons stay at real blocks.

Partition the edges of the numerical path \(A\) into \(H\) classes, each having no crossing chords in \(O\); shared endpoints are allowed. If \(H\le g\), assign each class to a separate real block as its anchor. A second disk at that block, along the same ordered socket circuit but off the comparison boxes, carries its subgraph of the numerical path in \(O(r)\) cells. The union of the two disk systems can be placed on separate faces of a product strip with a private patch for each system at every socket. At a bank the at most two incident anchor edges reach the dummy in separate small disk layers, total \(O(g)\) per bank. The dummy only sees consecutive numerical bank pairs, with one strand per pair. Its own chart has \(O(r)\) cells. This produces an actual sphere at cost \(O(rg+W)\) even if \(r\log r\) exceeds \(rg\).

For arbitrary \(H\), give each block at most \(\lceil H/g\rceil\) classes. At block \(u\) extract its \(s_u\) anchor ends, with a separate diameter foot for each occurrence in \(O\). There are at most two per bank socket and \(\sum s_u=2r\). A stable partition by class costs \(O(s_u(1+\log\lceil H/g\rceil))\) in addition to the bank aperture. On the new end, each class is consecutive, in the old relative order, so its edges are noncrossing and can be closed by chords without allocating an entire \(r\)-site disk per class. At a shared socket split the two feet in their chord order. The total bound is
\[
                 O\!\left(rg+W+r\log(2+H/g)\right).
\]
Actual chord crossings can alternatively be lifted in disjoint crossing boxes at constant cost per crossing in a generic diagram. Inside each block one may choose the cheaper of a class partition and its own diagram. A bank order chosen after inspecting the array only enters the construction. The protected numerical rail in the dummy remains available for decoding.

For bounded-degree comparison trees, each block may use a different circular order. Exceptional anchor edges can be routed in one extra port with a charge depending only on their number. This gives an explicit linear-size family even when the number of banks approaches \(\lfloor g/2\rfloor!\). [Chronological markings on factorially many banks](long-bank-identifiers-and-sparse-anchor-pages.md)

A separate combinatorial certificate subsumes both tree formulas. In the complete bipartite incidence graph, begin with any spanning tree. Repeatedly add a missing edge by taking a square whose other three edges are already present. If the permitted material squares reach the complete graph, use the square for each added edge once. In reverse order the belt of that added edge has just one puncture from a square with surviving meridian. In forward order its longitude kills its one new generator. These squares thus also give \(S^3\) with exactly \(rg\) curves. With every square allowed the graph process reaches every missing edge from every spanning tree: a length-three subpath with its shortcut absent can be shortened, and a connected bipartite graph with every such shortcut is complete bipartite. Only a supply of simultaneously meshed tracks with the required crossings gives this certificate a tetrahedron bound. [Explicit checks of the square words and incidences](verify_independent_bank_anchor_squares.py)

## Retain the numerical positions of any selected banks

Fix a set of \(k\ge1\) banks containing bank zero. At every other bank cut its interface sphere with the dummy and cone off both copies. The real subgraph stays connected and the dummy retains an edge. The resulting graph of punctured three-spheres has cycle rank
\[
                         r(g-1)+k-1 .
\]
All real comparison squares above are still available. Use anchor squares only on a tree of the \(k\) retained banks. This gives exactly the displayed number of fillings. The same two rounds of leaf-sphere relations kill all meridians. For the longitude proof, contract the edges from bank zero to every block, the dummy edge of every other retained bank, and one real edge of each other bank. These edges form a spanning tree. The real square relations again make every real letter in bank \(a\) equal to \(y_a\). Each bank whose dummy socket was capped already has \(y_a=1\) by its contracted real edge. The anchor tree propagates \(y_0=1\) through the remaining banks. This proves the result is a single sphere, including when \(k=1\) and there are no anchor squares.

Use the original numerical order on the retained banks for their anchor tree. One real block can handle their \(2(k-1)\) anchor ends in a separate matching port. The generic estimate is now \(O(rg+W+k\log(2+k))\). Each cap is meshed at the cost of its removed interface. In the dummy-side caps place short bypasses for the exterior numerical rail, keeping a tick at every removed bank, and mark the start of the rail. Thus the retained sockets still give their **absolute** original positions even if the selected set depended on the input. Each bank, including a detached one, has its own marked directed internal path through all \(g\) socket spurs. These paths and the marked trees in the real blocks survive the surgeries. The unique mark at the start of bank zero names the blocks by their order there. The two kinds of paths have distinct roles. All these markings and bypasses use \(O(rg)\) cells in total.

Consequently the record identifies the retained ordered permutations and the multiset of the \(h=r+1-k\) others. Given a fixed retained set, a multiset with multiplicities \(m_\pi\) has precisely
\[
                      K=\frac{h!}{\prod_\pi m_\pi!}
\]
assignments to the other original positions. This is the exact ambiguity of this specified reading on unrestricted inputs; the actual triangulation could distinguish more. For the full inventory, writing \(M=g!\) and holding the reference row fixed, this gives \(M^{k-1}\binom{M+h-1}{h}\) different records. On a restricted input stock the fibre is at most \(K\). The reference bank removes the simultaneous permutation of the real block names.

There are two direct ways to restore more names. A fixed binary palette on the ordered \(g\) bank positions records up to \(g\) bits of a bank identifier at linear total cost. For longer identifiers one may instead attach a single flagged sphere word at the rail root, carrying the rank of the required assignment among the \(K\) possible multiset orderings. The decoder knows \(K\) already. For example two prepared, distinguishable, equal-size flagged sphere letters encode this rank in \(\lceil\log_2 K\rceil\) letters; when \(K=1\) no word is needed. The whole cost is \(O(rg+W+k\log(2+k)+\log K)\). The same construction distinguishes any prescribed first \(K'\le K\) assignments using \(\lceil\log_2 K'\rceil\) letters. This spends tetrahedra only on information still missing after the geometric reading. [Recoverable flagged sphere words](two-pillows-for-flagged-sphere-words.md)

For this partial registration the finite checker compared 12,675 distinct numerical records with their exact fibre sizes. It also checked the meridian and longitude eliminations for 750 choices of comparisons and retained banks and the full completion from 549 spanning-tree seeds.
