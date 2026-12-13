# Reading an independently prescribed address from a cap in a sphere

A data write can leave a three-edge path from a prescribed vertex of a material line to its independently prescribed target station, even when the direct return through that vertex is unavailable. The detour runs in the actual link of the pole \(G\). Its length is charged in tetrahedra. The construction below gives a conditional counting bound and finite sphere certificates with both address orders intact.

## The two ordered lists

Use the [two-job source islands and their retirement](reading-paired-targets-after-retiring-a-source-island.md). Take \(k\ge1\) and \(n=2k+2\) writes. In a book of width \(12n+7\), island \(j\) uses positions \((14j,14j+1,14j+12)\). Its two donor slots start at \(14j+2,14j+6\). The first island uses receiver slots \(13,7n+1\), on opposite sides of the other donors. Subdivide the material edge between its two short cap centres at \(n-2\) new vertices. The resulting path has ordered vertices \(z_0,\ldots,z_{n-1}\).

Use numerical receiver positions \(7n+4+5r\) for ranks \(r=1,\ldots,2k\). For a permutation \(p\) of \(0,\ldots,k-1\), the successive data pairs write ranks \((1+j,1+k+p(j))\). Index writes by \(i=0,\ldots,n-1\), with \(i=0,1\) reserved for initialization. Prescribe address \(z_{n-i}\) to data write \(i\), independently of its receiver rank.

## The admissible return

Start with the standard three-edge head in \(\mathrm{lk}(G)\). To return, take the two-edge prefix of the current private source island, from its inner \(Gv\) through its \(Gs\) to an outer \(Gv\). Complete a simple path to the head's target \(Gv\) through a physical \(Gz_{n-i}\) direction. The remaining graph can use \(Gu\), other \(Gq\) directions, spent internal vertices and odd auxiliary book stations. Exclude the physical \(Gq\) used in the head, the reserved even book stations, the new packet colour and all active source sensors. The implementation also excludes spent sensors. For a given prefix and numerical \(Gz\), a minimum-cost integral flow finds internally vertex-disjoint arms from that direction to the two endpoints. Unit vertex capacities and unit cost per edge count the length of the resulting simple path. Failure to find the path is an explicit failure of this routing rule on that input.

The physical directions of the resulting polygon are distinct. The verifier checks its one crossing of the private disk's source sector using physical face indices. It also checks the single crossing of the reference meridian there. Cap this polygon and refan its first five edges with short centre \(W_i\). The long centre \(H_i\) has the prescribed \(H_i z_{n-i}\) edge, and the prefix has \(W_iH_i\). Printing on the numerical \(qv\) gives \(W_ib_i\). After both jobs of a data island, do its usual partial retirement, then fold the \(GtW_{\rm first}\) bigon to identify its \(Gt\) edges, and fold the \(Gvt\) bigon to identify the two remaining \(Gv\) edges. These last folds can split the first short centre. We use the second job of each pair for the readout.

The final verifier checks the disjoint three-edge paths \(z_{n-i},H_i,W_i,b_i\) for the \(k\) second jobs, every edge of the original address path, and the numerical order of their \(k\) receivers around a single \(qu\). It also asks Regina to recognize the final closed triangulation as \(S^3\).

## Exact cost and the counting implication

Let \(L_i\) denote the number of edges in the complete return of data write \(i\), including the two-edge source prefix. The sphere has exactly

\[
 N=246n+36+2\sum_{i=2}^{n-1}L_i.
\]

The paired-island stock costs \(236n+56\) when every return has two edges. Subdividing the initial degree-two edge adds \(2(n-2)\). Each data write adds \(2(L_i-2)\) for the two banks of its longer cap and four for the prefix refan. The two terminal bigon folds cost sixteen per data island. Summation gives the displayed formula.

A fixed finite marking alphabet suffices to read a successful output. Mark the oriented address path, the ordered receiver rim and its starting flag, and the union of the disjoint three-edge reader paths. These markings determine the permutation, even if an unmarked cap has other incidental contacts with the address path. On a triangulation with at most \(T\) tetrahedra the number of such markings is at most \(\exp(O(T))\), since the number of local flags is \(O(T)\). Thus \(P\) different permutations with successful certified outputs of size at most \(T\) imply

\[
 \max_{N\le T} \log S_N \;\ge\; \log P-O(T)-\log T.
\]

In particular, establishing \(\sum_i L_i=o(k\log k)\) on \(\exp(\Omega(k\log k))\) distinct successfully routed permutations suffices for unbounded exponential bases. The sharper sufficient budget \(O(k\log k/\log^* k)\) yields \(\log S_N=\Omega(N\log^*N)\) along a sequence of sizes, since \(N\le T=O(k\log k)\). These route-length assertions are unproved.

## Reproduction

Run [the native verifier](verify_independent_sentinel_reads.py) with Python, Regina and NetworkX. For example, `python3 worklogs/verify_independent_sentinel_reads.py 2 0 1` yields lengths \((6,6,8,7,8,10)\), total \(45\), and \(2{,}094\) tetrahedra. The one-entry input yields lengths \((6,6)\) and \(1{,}044\) tetrahedra. In the eight-entry example \((3,7,1,6,0,4,2,5)\), the sixteen returns have total length \(146\), giving \(4{,}756\) tetrahedra. These are measured lengths on these orders.

The exact uncoloured edge-degree census on all 24 four-entry permutations distinguishes all 24 spheres. Volumes range from 2,610 to 2,640 and total return lengths from 57 to 72. To reproduce this census, run `python3 worklogs/verify_independent_sentinel_reads.py --census 4`. Each profile is the sorted tuple of edge degrees and their multiplicities.
