# Branch-edge resets and the tree of sheets

In the prepared cyclic host on \(d\) sheets and \(582d\) tetrahedra, any sequence of disjoint-port directed path joins can be recorded without adding a tetrahedron. A pair \(A_a,B_b\) is available exactly when it joins different existing receipt paths. Every labelled Hamilton path is therefore attainable. The complete unlabelled construction, including the branch gluings that survive intermediate joins, is counted up to polynomial factors by edge-rooted bipartite plane trees whose white vertices have a specified first edge. [Native construction and readout](verify_cyclic_branch_edge_resets.py) · [Cyclic sphere host](cyclic-fresh-spares-and-the-sheet-permutation-isomorphism.md)

## A reset on the branch edge

In each base sheet keep the two prepared station faces \(A,B\) and the ramification face \(P\). All have vertices \(O,x,W\) and common \(OW,xW\). The three \(Ox\) directions are different. Write \(\tau(s)\) for the sheet glued to the positive \(P\) side in sheet \(s\); the initial permutation is a \(d\)-cycle. Label a receipt by the directed edge \(a\to b\) when \(A_a\) is paired to \(B_b\). Each sheet has one port of each kind. Two station faces are re-paired at every receipt, with the fixed corner map on each normal shore. Both face pairings remain present throughout this construction.

First apply the two-face gate reflection at two unused stations. It makes a degree-ten \(Ox\) ear and splits \(W\) and both wing edges. For the reset choose two \(P\) faces on the **same true branch edge** \(k\) that now see different \(W\) vertices. They form an embedded two-face quadrilateral whose diagonal is \(k\). Pairing the two triangles on each shore fixes \(O,x\) and matches the two copies of \(W\). This restores both common wings, splits \(k\), and changes no station pairing. The reflection of the doubled quadrilateral fixes a circle and fills the opened disk with a ball, so the result remains a three-sphere. No midpoint or additional tetrahedron is required. If the two positive branch slots were \(s,t\), their successors in \(\tau\) are exchanged. The old cycle containing them is split in two.

## Which joins are possible

After \(r\) joins, the \(\tau\)-cycles correspond to \(r+1\) true branch edges. Indeed, a circuit of the edge link in a base sheet crosses the marked face \(P\) once and otherwise stays in that sheet. Make a graph with these cycles as vertices and the \(r\) receipts as edges, using the sheets in which their ports lie. The graph is connected: cutting the three mutable base faces leaves one connected sheet chart, and the inter-sheet facets are exactly the branch and receipt pairings. Connectedness and the edge count make this graph a tree. In particular the receipts themselves form disjoint directed paths on the original sheets.

The following exact test includes the position of every allowable reset. Choose unused ports \(A_a,B_b\) and two outgoing branch slots \(s,t\) on one cycle \(C\). Remove the two links \(s\to\tau(s),t\to\tau(t)\) from the undirected graph on sheets containing all branch and receipt edges. The proposed reset is legal if and only if \(a,b\) are in different components afterwards.

To see this, work in the sphere link of \(O\), in which each base sheet, slit at its three mutable faces, supplies one disk. The \(|C|\) branch faces give parallel edges joining the \(OW\) direction to the direction of \(k_C\). For \(|C|\ge2\) a chosen pair of these edges is a simple closed curve. The sheet disks on one side are exactly one component after the corresponding two dual links have been removed. A path in either side in general position crosses only the other edges, and conversely those dual crossings stay on that side. The two station leaves therefore lie on opposite sides precisely in the stated case. Equivalently their positions alternate with the two chosen branch faces around the common \(OW\) direction. The gate reflection puts exactly these branch faces on opposite \(W\) shores, as required.

A permissible pair of branch cuts exists exactly when the new receipt joins two different receipt paths. A join inside a path would create a cycle even before contracting the branch cycles. Conversely follow the unique route in the contracted tree between the cycles of \(a,b\), including the end cycles. At each visited cycle compare the sheets at the entry and exit ports, starting with \(a\) and ending with \(b\). If these two sheets agreed everywhere, the route would already be a path of receipts on actual sheets. Otherwise some cycle has distinct entry and exit sheets. Choose one outgoing branch slot on each of the two arcs between them. Their removal separates \(a,b\) by the test above. This includes two different sheets in the same cycle.

Consequently every labelled forest of directed paths is attainable by adding its arcs in any order. At \(r\) receipts there are \(\binom{d-1}{d-r-1}d!/(d-r)!\) such labelled forests: order all the sheets, mark the breaks between the \(d-r\) nonempty paths, then forget the order of the paths.

## A guarded factorial schedule at adjacent original slots

Take \(d=2m\) with \(m\ge2\), number sheets cyclically from zero, and reserve all odd sheets. For **every** order \(v_1,\ldots,v_m\) of the even sheets, write the path \(v_1\to v_2\to\cdots\to v_m\). At each join \(a\to b\), reset at the outgoing positive slots \(P_{b-1},P_b\), with subscripts modulo \(d\). On the original branch circle these slots enclose exactly the two tetrahedral sectors of sheet \(b\).

Indeed this pair of slots is disjoint from the pairs used at every other even target. Its original links \(b-1\to b\to b+1\) are therefore intact. The unused target \(b\) lies in the long branch cycle and has no receipt yet. Removing its two links isolates it even in the graph containing all earlier receipts. The two-slot test proves legality. Exchanging successors fixes \(b\) and leaves the other sheets of the long cycle in order. Induction gives \(m!\) different paths with the original sheet names, or \((m-1)!\) with a prescribed start, all at \(582d\) tetrahedra.

The local effect on a transverse clock can be read exactly. Place a small circle \(L\) around an interior point of the original branch edge, as the boundary of a transverse disk. It follows the edge link, crossing each \(P\) face once. In a reset, the two selected faces are the two halves of its oriented quadrilateral along the branch edge, so the clock crosses the quadrilateral with opposite signs. In a transverse disk the faces appear as two radial segments. Cutting there opens the clock into two arcs. The shorewise reflection joins the two ends of each arc to each other. Each resulting circle bounds a small transverse disk about its own daughter branch edge. The short circle has exactly the two original sectors of \(b\); the long one retains the other sectors in their old cyclic order. The gate at the station ears misses this entire calculation at interior points of the branch edges.

After \(r\) guarded resets this gives an \((r+1)\)-component unlink. Its meridian disks can be taken in disjoint balls about interior points of the \(r+1\) true branch edges. For each such edge choose the boundary \(K_j\) of one of its \(OxW\) branch faces. Its triangle has three distinct vertices and exactly one branch side. The disk of \(L_i\) meets \(K_j\) once transversely when \(i=j\) and misses it otherwise. Thus, with suitable orientations, \(\operatorname{lk}(L_i,K_j)=\delta_{ij}\). The \(K_j\) can share wing edges with one another; the formula concerns the indicated individual pairs. The connected double cover branched over the clock unlink is \(\#^{r}(S^1\times S^2)\). To see this, split off one trivial component in a ball. Its double branched cover is \(S^2\times I\), obtained by deleting two balls from the double cover of the unknot in \(S^3\). Gluing this piece to the punctured double cover of the previous unlink adds one \(S^1\times S^2\) summand. The starting single unknot has sphere cover.

There is an exact loss of labels at the terminal state. With \(v_1\) fixed, its long cycle contains \(v_1\) and all the odd guards in their original cyclic order. Every other even sheet is a singleton of the branch permutation. Between two schedules, send the \(j\)-th even sheet of the first path to the \(j\)-th of the second and fix every odd sheet. This preserves the branch and receipt pairings with their actual corner maps, so all \((m-1)!\) schedules give isomorphic outputs even with the guards individually named. The verifier's optional guarded check traces the physical meridian sectors through the order \(0,6,2,4\) on eight sheets.

## Intrinsic tree and counted outputs

Take one black vertex for every \(\tau\)-cycle, one white vertex for every directed receipt path (including singletons), and one edge per sheet, indicating its cycle and path. This graph is connected and has \(d\) edges and \(d+1\) vertices. It is a tree with a cyclic order at black vertices from \(\tau\) and a linear order at white vertices from the directed paths.

Every such decorated tree occurs up to a simultaneous renaming of the sheets. Assign one sheet name to each of its edges and form the corresponding \(\tau\) and paths. Undo one path arc \(a\to b\). Its two sheets belong to different branch cycles, and deleting the receipt separates their components. Exchange one outgoing slot from each of these cycles to merge them and reconnect the components. The reverse reset passes the two-slot separation test, since cutting these slots separates \(a,b\) again. Continue until there is one cycle and no receipts. A simultaneous sheet renaming identifies that cycle with the initial cover. In the forward direction the ordered tree specifies every mutable pairing up to the same renaming: the two normal maps at a station join and the chart map across \(P\) are fixed. Thus a given decorated tree yields one triangulation class.

For the inverse, mark the ordered vertices \(O,x,W\) and choose an orientation. The mutable faces are exactly the \(OxW\) faces whose \(Ox\) edge has degree other than 41. The base has two fixed long rails of degree 41, each incident to a single such face. A branch edge at a cycle of length \(h\) has degree \(2h\) and \(h\) such faces. The unused and joined ears have degrees five and ten and have one and two such faces, respectively. These degrees and incidences follow by splicing the degree-two branch links and degree-five private ear links. Slitting all the mutable faces recovers the \(d\) connected sheet charts.

In the link of \(O\) the oriented boundary of each slit sheet is a single six-side circuit: the three leaf faces originally formed a tree with centre the common \(OW\) direction. The branch tip in the slit chart is the unique degree-two numerical tip; the other two numerical tips have degree five. Start at its outgoing side and follow the chosen boundary orientation. The two further leaf tips occur in a fixed order, distinguishing the \(A\) and \(B\) roles. The starting side distinguishes the positive and negative \(P\) sides by the same base convention in every sheet. Reading the cross-chart pairings now recovers \(\tau\) and the directed path forest. Marking one further sheet roots the recovered tree at an edge. The verifier cuts the actual face pairings and reads these oriented boundary circuits from their true link-edge identifications, in addition to checking the two-slot test at each stage of degree-three and degree-five constructions.

The extra markings cost at most \(2(4\cdot582d)^3d\) choices per unmarked triangulation. Thus its raw count at this volume differs from the edge-rooted decorated-tree count by polynomial factors. At \(r=d-1\) all branch cycles are singletons. The factorial choices of a labelled Hamilton path give a single unrooted configuration.

## The exact count at each number of joins

Let \(R_{d,r}\) count the ordered trees rooted at a sheet, after exactly \(r\) joins. For \(0\le r<d\),
\[
 R_{d,r}=\frac{d}{(r+1)(d-r)}
             {d-1\choose r}{2d-r-1\choose r}.
\]
For example at five sheets the five successive counts are \(1,20,70,50,5\). Rooting at a sheet accounts for the five terminal readings. The formula counts intermediate states up to simultaneous sheet relabelling and includes every legal schedule through its resulting state.

Write \(b=r+1\), \(w=d-r\). Give the black and white vertices temporary distinct names within each colour. For positive degree lists \(k_i,\ell_j\), each summing to \(d\), the number of bipartite trees on these names is
\[
 \frac{(w-1)!(b-1)!}
 {\prod_i(k_i-1)!\prod_j(\ell_j-1)!}.
\]
For a direct verification, give edge \(ij\) of the complete bipartite graph weight \(x_i y_j\). Its weighted spanning-tree enumerator is
\(\prod_i x_i\prod_j y_j(\sum_i x_i)^{w-1}(\sum_j y_j)^{b-1}\).
Indeed delete the last white row and column from the weighted Laplacian and take the Schur complement of the black diagonal block. With \(X=\sum_i x_i, Y=\sum_j y_j\), the remaining block is \(X(\operatorname{diag}(y')-y'(y')^t/Y)\), where \(y'\) omits the last entry. The determinant lemma and the matrix-tree theorem give the stated polynomial, including the one-vertex colour classes. Taking coefficients gives the degree-list formula.

Cyclically ordering every black star gives \(\prod_i(k_i-1)!\) choices. Linearly ordering every white star gives \(\prod_j\ell_j!\). Choose a root edge in \(d\) ways. The root and local orders force every edge image recursively, so removing the temporary names divides by exactly \(b!w!\). There are \({d-1\choose b-1}\) black degree lists. Summing \(\prod_j\ell_j\) over white degree lists gives \([t^{d-w}](1-t)^{-2w}={d+w-1\choose d-w}\), proving the formula.

If \(U_d\) counts the unmarked spheres in this construction, the recovery and reachability proofs give
\[
 \frac{\sum_r R_{d,r}}{2(4\cdot582d)^3d}\ \le\ U_d\ \le\ \sum_r R_{d,r}.
\]
Thus its exact exponential rate **per sheet** is
\[
 \lim_{d\to\infty}U_d^{1/d}
      =\frac{2-a}{a^2}=5.2191362487415865\ldots,
 \qquad 4(1-a)^3=a^2(2-a),\quad 0<a<1.
\]
Indeed for \(r/d\to a\) the logarithm of the binomial product, divided by \(d\), tends to \(H(a)+(2-a)H(a/(2-a))\), with \(H\) the binary entropy in natural logarithms. Its derivative is \(\log[4(1-a)^3/(a^2(2-a))]\). The ratio decreases from infinity to zero. Evaluating the exponential at its maximum gives the displayed rate. This normalization uses \(582d\) tetrahedra.

The sparse regime is particularly relevant to the proposed iterated logarithm. For \(1\le r=o(d)\) the formula gives
\[
       \log R_{d,r}=2r\log(d/r)+O(r+\log d).
\]
This follows by expanding each binomial factor with \(r\) entries from a set of size of order \(d\). In particular at \(r\asymp d\log^*d/\log d\) the number of intrinsically distinguishable states after these joins is only \(\exp(o(d))\). The labels on the two ends of a receipt are therefore quantitatively decisive even when only this sparse set of choices is used.
