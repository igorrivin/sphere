# Fixed ramification profiles over one solid-torus boundary

Fix an ordered system of \(q\) meridians for the stationary branch circles in \(D^2\times S^1\), with zero time monodromy. On \(d\ge2\) sheets require the \(i\)-th meridian to be a product of precisely \(r_i\) disjoint transpositions, with \(\sum_i r_i=d-1\). Connected covers with a chosen sheet above the page basepoint number exactly
\[
 R_d(\mathbf r)=\frac1d\prod_{i=1}^q
       \frac{d}{d-r_i}\binom{d-r_i}{r_i}.                         \tag{1}
\]
A binomial is zero if \(2r_i>d\). All these maps extend to branched covers from \(S^3\) to \(S^3\) with the **same boundary covering** up to isomorphism over the base. The formula counts maps over the fixed base and basing. The ordered branch values do not supply labels on an unmarked triangulated source. At \(q=d-1\), \(r_i=1\), this recovers the [Cayley count](../sparse-transport-passport-refinements.md#why-the-klog-k-term-is-needed-even-for-sphere-sources). The unrestricted meridian cycle-type inventory is the [unlink disk sector](composition-and-fibre-products-in-the-unlink-disk-sector.md).

## The exact count with and without a chosen sheet

Use a vertex for each sheet and an edge of colour \(i\) for each transposition in the \(i\)-th meridian. Transitivity says that the resulting multigraph is connected. Its \(d-1\) edges consequently form a tree, and edges of any one colour are a matching. Conversely a tree properly edge-coloured in these named colours determines the complete tuple, up to renaming vertices. A colour-preserving automorphism fixing a vertex fixes each incident edge and then every vertex. Thus a tree rooted at a vertex is precisely a sheet-rooted cover up to isomorphism.

Use a variable \(x_i\) per edge colour. Write \(U_i\) for an edge of colour \(i\) together with the rooted subtree on its far side. Each other colour offers one optional child and colour \(i\) offers none. The series \(R\) for a vertex-rooted tree and the edge series satisfy
\[
 U_i=x_i\prod_{j\ne i}(1+U_j),\qquad R=\prod_i(1+U_i).
\]
Consequently \(U_i(1+U_i)=x_iR\). Let \(f=1+u\), where \(u(1+u)=z\) and \(u(0)=0\). Substituting \(t x_i\) in \(R\) gives \(Z=tR(t\mathbf x)=t\prod_i f(x_i Z)\). Ordinary one-variable Lagrange inversion and \(\sum_i r_i=d-1\) give
\[
 [t^d\mathbf x^{\mathbf r}]Z
    =\frac1d\prod_i[z^{r_i}]f(z)^d .
\]
For \(1\le r\le d-1\) the last coefficient is
\[
 \frac dr [u^{r-1}](1+u)^{d-1-r}
          =\frac{d}{d-r}\binom{d-r}{r}.
\]
At \(r=0\) it equals one. This proves (1).

Forgetting the chosen sheet has a small exact correction. A nonidentity colour-preserving tree automorphism must reverse its central edge, since a tree has an invariant centre and a fixed vertex forces the identity. Its group then has order two. For odd \(d\) there are no such trees. For even \(d\) there can be one only when exactly one \(r_j\) is odd. In that case let \(s_i=(r_i-\mathbf1_{i=j})/2\). Cutting the central edge leaves two isomorphic rooted coloured trees, with no colour-\(j\) edge incident to their roots. Conversely any such half determines a unique reversing tree. Their number is therefore
\[
 B=[\mathbf x^{\mathbf s}]\prod_{i\ne j}(1+U_i);
\]
set \(B=0\) in the other cases. A reversing tree has \(d/2\) sheet-rootings and every other one has \(d\). The exact number of unbased covers is \(R_d(\mathbf r)/d+B/2\). For \(d\ge3\) and all \(r_i=1\), this gives \(d^{d-3}\).

For \(2\le q\le d-1\) and the balanced profile \(r_i\in\{\lfloor(d-1)/q\rfloor,\lceil(d-1)/q\rceil\}\),
\[
 \log R_d(\mathbf r)=(d-1)\log q+O(d).
\]
For \(q\ge4\), \(r_i\le d/2\), \(r_i\le 2d/q\) and \(\binom{d-r_i}{r_i}\ge((d-r_i)/r_i)^{r_i}\ge(q/4)^{r_i}\). For \(q\le3\) existence follows by colouring a path cyclically in the required balanced order. For the upper bound use \(\binom{n}{r}\le(en/r)^r\), concavity of entropy, and \(\sum_i-\log(1-r_i/d)\le2\). Forgetting the chosen sheet changes the logarithm by at most \(\log d\).

The branch names may be forgotten if the partition of active edges into common branch fibres survives. An unlabelled partition has at most \(q!\) named versions, even when some class sizes agree. Thus for \(q\le d/2\) and \(q\to\infty\), the logarithmic count of anonymous partitions is \(\Omega(d\log q)\). For instance \(q=\lfloor\sqrt d\rfloor\) loses at most \(O(\sqrt d\log d)\) by this erasure.

One proposed material partition uses the ramification components followed along time. Delete the colour-\(i\) edges of the tree and contract the surviving components. The result \(T_i\) is a tree with one edge for each deleted pair. A word in the other meridians preserves every contracted component setwise. If such a word commutes with the \(i\)-th meridian, it permutes its transpositions. Each transposition is the unique edge joining its two components in \(T_i\), so both endpoints of every transposition are fixed. More generally, a meridian word containing \(s\) occurrences of colour \(i\) or its inverse can move a sheet through at most \(s\) edges of \(T_i\). This tests prospective longitude words of the specified form.

## The actual torus and its filling

The page cover is an oriented, connected compact surface with boundary and Euler characteristic \(d-\sum_i r_i=1\), hence a disk. Its boundary is one circle mapping with degree \(d\). Its product with the time circle is the covering solid torus. Write \(\mu\) for the page boundary and \(\lambda\) for the time circle downstairs. The boundary subgroup is
\[
                   \langle d\mu,\lambda\rangle.
\]
Every profile, tree and ordering above gives this same subgroup. Complete the downstairs Heegaard splitting using the solid torus with meridian \(\lambda\). Its connected, ordinary degree-\(d\) cover has the very same boundary subgroup, with upstairs meridian the primitive vector \(\lambda\). The two upstairs meridians \(d\mu,\lambda\) form a basis of the upstairs lattice. The union is \(S^3\). This uses the specified zero framing and time transport.

There is a more general linear size statement for variable solid-torus caps. Let a triangulated **solid torus** with \(L\) tetrahedra carry a proper branched map to a fixed solid torus, inducing an ordinary connected degree-\(d\) cover on the boundary. Require the literal boundary chart to be the lift of a fixed base torus chart, or supply a linear-cost collar to that lift. In \((\mu,\lambda)\) coordinates its lattice has a basis
\[
                    (k,0),\ (a,b),\qquad kb=d,\quad 0\le a<k .
\]
The upstairs meridian maps to zero in the downstairs solid torus, so it is the primitive lattice vector \(\pm(k,0)\). The second basis vector is a dual slope. In a fixed flat chart a generic straight representative crosses \(O(a+b+1)=O(d)\) lifted cells. It is embedded since the vector is primitive in the upstairs lattice. A fixed comparison with a flat polygon chart can be lifted for \(O(d)\) cells. Triangulate the slope and its annular neighbourhood, attach a 2-handle along it and cone the resulting boundary sphere. Use a boundary collar for the refinement to keep the donor intact. This costs \(O(L+d)\) in total and the two meridians have intersection one. A fixed role marking the donor cells recovers the original triangulated donor. Thus a library of superexponentially many geometrically distinguished solid-torus letters of linear size over such bounded-complexity boundary lifts would already give the sphere bound one letter at a time.

## How much the ramification order costs

One base solid torus with the \(q\) stationary circles and a fixed outer chart has an \(O(q+1)\) triangulation, by using a disk page with the \(q\) interior sites and taking its product with a circle. The full lift gives \(O(d(q+1))\) tetrahedra and retains the projection. The active ramification tree admits a smaller material record. Take disjoint arcs in the base page from a common basepoint to the ordered branch values. For each transposition keep the two active half-lifts ending at its ramification point. Their union is the coloured tree in the actual covering disk, with a subdivision at each ramification point. Suppress all inactive tails. Fix a rooted binary prefix code for the colours with \(r_i>0\). Mark its bits along each active edge, read away from the chosen root. In a fixed profile choose code lengths at most \(1+\log_2((d-1)/r_i)\) by the Kraft inequality. Subdivision, a regular neighbourhood of the tree, and an exterior collar complete this marked diagram to a triangulated disk in linear size. The cyclic orders are those of the actual embedded tree. Take its product solid torus and the standard complementary fill above. The resulting actual sphere contains a finite-palette record of the entire rooted tuple at cost
\[
          O\!\left(d+\sum_{r_i>0} r_i\log\frac{d-1}{r_i}\right).
\]
This mesh retains the active tree and the ordered branch colours. The full branched projection on its tetrahedra is supplied by the larger lift. Reading the marked edges inside the cheaper sphere reconstructs the tuple up to sheet conjugacy without recording the original numbering.

In the balanced case the marked mesh costs \(O(d[1+\log q])\). At a budget \(V\), forgetting any fixed finite palette and pigeonholing the size loses at most \(O(V)+\log(V+1)\) in the logarithmic count. To obtain an unbounded logarithmic count per tetrahedron from these same profiles, it suffices to retain their order on a stock of logarithmic cardinality \(\Omega(d\log q)\) at \(V=o(d\log q)\) for some \(q\to\infty\). The explicit prefix marking has the same order as that numerator.

[Independent Prüfer-tree and central-symmetry check](verify_fixed_ramification_profiles.py)
