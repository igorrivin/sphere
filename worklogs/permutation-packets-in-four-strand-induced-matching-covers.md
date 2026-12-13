# The unmarked sphere rate in the two-unlink matrices of the four-strand clock

Use the fixed braid \(\beta_4\) and its multi-block covers of degree \(3np\) over the closure of \(\beta_4^n\), where \(n\) is odd and \(S\subset\mathbb Z/n\) has no nonconstant three-term progression. Write \(Q_{n,S}(p,T)\) for the number of distinct anonymous matrices of the [two-unlink probe](reading-four-strand-sphere-covers-from-two-unlinks.md) in this family that can be realized by two unlinks that together form an embedded edge subcomplex of a sphere with at most \(T\) tetrahedra. The two-unlink realization need only reproduce the matrix. The covering family supplies one actual realization of each matrix. [Four-strand clock and multi-block family](induced-matchings-in-a-five-strand-sphere-cover-clock.md)

For one absolute \(C\), the unrestricted unlabelled generalized sphere count \(S_v\) satisfies
\[
 \limsup_{v\to\infty} S_v^{1/v}=\infty
 \quad\Longleftrightarrow\quad
 \sup_{n,S}\ \liminf_{p\to\infty}
 Q_{n,S}(p,Cnp)^{1/(3np)}=\infty .
\]
The forward implication uses only progression-free sets with \(|S|\ge n\exp(-O(\sqrt{\log n}))\). Both \(n\) and \(S\) stay fixed while \(p\) grows. In particular all four branch meridian profiles at each degree are fixed and the actual four-component target stays fixed across that limit. The constructed \(n\)'s are composite. The same equivalence holds when the probe matrices are restricted to covers with full symmetric monodromy. [Block systems and the full symmetric restriction](full-symmetric-monodromy-in-four-strand-sphere-covers.md)

## Tiling two ordered banks with complete bipartite packets

Fix an odd \(k\ge5\) coprime to six. The common period can be chosen to satisfy
\[
              k^2\le n\le k^2\exp(O(\sqrt{\log k})),\qquad
              3k\mid n,\quad n\text{ odd}.
\]
The lower bound is necessary for any complete \(k\)-by-\(k\) packet under the progression-free difference rule. Indeed, after projection modulo \(n\) the \(k\) sites of each shore remain distinct: at a common opposite site, incident edges of a graph cover project injectively. Two equal differences \(d\) at different sites would have to be at opposite corners of a rectangle. The other two differences would be \(d-a,d+a\) for nonzero \(a\), all in the progression-free set together with \(d\). Thus the \(k^2\) differences must be distinct.

To construct the packet, first partition \([0,k)\) into \(\exp(O(\sqrt{\log k}))\) classes containing no nonconstant **integer** three-term progression. Put \(b=2^{\lceil\sqrt{\log_2 k}\rceil}\) and write each residue \(r\) on \(d=\lceil\log_{2b}k\rceil\) base-\(2b\) digits, including leading zeroes. Colour it by the vector of digit high halves (zero or one) and the sum of squares of its low halves in \([0,b)\). Within a class the high halves cancel in a progression equation. Neither adding the two low digit vectors nor doubling the middle one causes a carry. Hence the middle vector is the arithmetic mean of the other two. Their common squared norm forces equality by strict convexity. The number of colours is at most \(2^d(1+d(b-1)^2)\), as claimed.

Index the used colours by consecutive nonnegative integers. Turn the binary expansion of each index into a ternary integer using the same digits zero and one, and add one to make the resulting tag positive. These tags are progression-free: before the common translation a progression is coordinatewise in base three, and three binary digits in progression must coincide. If there are \(R\) colours, the largest tag is \(O(R^{\log_2 3})\). For \(0\le r<k\) let
\[
                     u_r=3k\,\mathrm{tag}(r)+r.
\]
Then \(u_r\equiv r\pmod k\), \(\max_r u_r\le k\exp(O(\sqrt{\log k}))\), and the entire transversal is integer-progression-free. A progression forces equality in the tag equation since the low-coordinate error has magnitude less than \(2k\). The three tags must be equal, leaving an integer progression in a single colour.

Let \(A_i=6u_{[6^{-1}i]_k}\), where brackets take the representative in \([0,k)\). Choose \(H=6(ak+1)>2\max A_i\) with the least nonnegative integer \(a\) meeting the inequality. This is coprime to \(k\) and \(H=O(\max A_i+k)\). Put
\[
                  B_j=1+H u_{[H^{-1}(j-1)]_k}.
\]
Both \(A_i\) and \(B_i\) are congruent to \(i\pmod k\); their residues modulo six are zero and one, respectively. Every \(d_{ij}=B_j-A_i\) is therefore positive and odd. The differences form an integer-progression-free set \(S_0\) of size \(k^2\). Indeed in a progression equation for these differences the expression in the \(A\) coordinates has absolute value less than \(H\), while the other side is a multiple of \(H\). Both vanish. Progression-freeness of the two transversals forces the same row three times and the same column three times. Equality of two differences likewise forces both coordinates to agree.

Take the least odd multiple of \(3k\) greater than \(3\max B_j\). Its size gives the claimed upper bound for \(n\), and \(S_0\subset(0,n/3)\) stays progression-free modulo \(n\). To obtain the stated density as well, choose an integer interval in \([0,n/9)\) of length \(\Theta(n)\). The largest class of the digit colouring above applied to this interval has size \(n\exp(-O(\sqrt{\log n}))\). It gives a progression-free set \(T\) modulo \(n/3\) since its interval prevents wraparound in a progression equation. Adjoin \(3T\) to \(S_0\). The former lies in residue class zero modulo three and the latter in class one. A progression among those two residue classes has all its terms in the same class. This proves that \(S=S_0\cup3T\) retains the progression-free property and the required density.

For every \(p\ge1\) put \(M=np\) and \(q=M/k\). Identify the even and odd central vertices with two banks \(L_x,R_y\) indexed by \(\mathbb Z/M\). For each \(t\in\mathbb Z/q\) the packet consists of
\[
 \{L_{A_i+kt}:0\le i<k\},\qquad \{R_{B_j+kt}:0\le j<k\}.
\]
The packets partition each bank because of their complete residues modulo \(k\). Every packet induces a complete bipartite subgraph of the *allowed* difference graph. This holds on the actual cyclic lift of length \(2np\). To see it, take a positive odd \(d=d_{ij}<n\). The original tested strip for this difference starts at \(L_u\) with \(u=(n-d)/2\), and ends at \(R_{n-u}\) in the very same \(2n\)-slot block. Its integer displacement is exactly \(d\). As the block and the phase \(s=0,\ldots,n-1\) vary, translation in bank coordinates by \(s\) realizes \(L_xR_{x+d}\) for every global \(x\in\mathbb Z/M\). Choosing all these differences odd prevents changing to a different lift of the same residue. Therefore we can choose an independent arbitrary permutation \(\pi_t\) on the \(k\) positions of each packet. These choices give a perfect matching of the four-strand clock graph, hence a cover with source \(S^3\).

The \((k!)^{M/k}\) independent packet matchings therefore give at least \((k!)^{M/k}/(2M)\) anonymous matrices before imposing a tetrahedron budget, by the monodromy recovery below. Stirling's estimate and the period bound give
\[
 \log\frac{(k!)^{M/k}}{2M}
 \ge M\left(\tfrac12\log n-O(\sqrt{\log n})\right)-\log(2M).
\]
Thus independent width-\(k\) tangles already supply \((\tfrac12-o(1))M\log n\) in the logarithm of the count as \(k\) grows. The size estimate below charges the tetrahedra in each supplied tangle.

## Linear registration of the interleaved packets

Suppose a ball tangle of size \(T_t\) is supplied between two ordered banks for each \(\pi_t\). There is a ball tangle of size
\[
                         O\left(M+\sum_t T_t\right)
\]
realizing the global matching between the ordinary increasing \(L\) and \(R\) banks. The constant is independent of the integer representatives, \(n,k,p\), and the offsets. Write a global index as \(i+kb\) in a \(q\)-by-\(k\) rectangle with row \(b\) and column \(i\). The input selected by packet \(t\) has row \(t+(A_i-i)/k\). Apply a cyclic shift by \(-(A_i-i)/k\bmod q\) in column \(i\). Now all \(k\) inputs of packet \(t\) are precisely ordinary row \(t\), in the required increasing \(i\) order. Use its supplied permutation tangle there. On the output apply the cyclic shift by \((B_j-j)/k\bmod q\) in each column \(j\).

For the column operation use the [rectangular transpose port](expanding-theta-port-reduction.md#one-port-for-repeated-transports-in-an-arbitrary-row-order) to pass from ordinary row order to increasing order within consecutive columns. Transposing back costs the same \(O(M)\). Each column is now one independent \(q\)-slot room. A cyclic shift of any magnitude has a relative disk braid of size \(O(q)\): rotate the inner oval to transport the sites, retain its helical chart in the product, and fill the surrounding torus using one meridian making less than a full turn across that chart. The end order and the fixed outer boundary are included in this price. The construction applies to each room separately, including narrow rectangles and shifts reduced modulo \(q\). Placing the \(k\) rooms side by side and joining their boundary banks has total cost \(O(kq)\). The independent row tangles in the middle are connected side by side with cost linear in their combined supplied meshes and number of terminals. Gluing the three resulting ball ports along their ordered banks adds collars on the actual charts. This gives the displayed total without copying or explicitly listing long numerical shifts in the triangulation. [Cyclic shift with protected end charts](grid-braid-page-expanders.md#a-cyclic-shift-of-each-row-with-the-whole-grid-chart-protected) · [Relative ports and rectangular assembly](rectangular-permutation-products-in-sphere-tangles.md)

## From the matching to every directed meridian in the probe

On the boundary of the combined ball add a single directed ring in order \(L_0,R_0,L_1,R_1,\ldots\). On the standard rectangular bank chart draw the rungs \(L_xR_x\) and successive diagonals \(R_x L_{x+1}\) for \(0\le x<M-1\), the last rung, and the final return edge outside the strip. These make a simple polygon of linear chart size. An old bank chart can first be standardized at linear cost by collars on its bank disks and the unmarked complement. The matching runs in the supplied ball. All the fixed \(A_0\)-chords are noncrossing in the ring order, block by block. In the complementary ball's boundary put them in one disk bounded by this ring. Compare the two boundary charts along the ring first, then collar the two disks separately by coning the boundaries of disk prisms. This avoids charging intersections between the new chords and the old tangle's unspecified boundary triangulation. The resulting sphere carries the ring and both matchings at the same linear total size. The \(Z\) edge to a private leaf is local to each even site.

Recover all four directed permutations in that mesh. The ring realizes \(C\), and \(H=A_0 C\). To draw the directed edge out of each central sheet for \(H\), first follow one ring edge, then the optional tested chord from its endpoint. Each physical ring edge is followed once and each chord at most twice for these routes. Draw the other generator arrows directly along their own edges and use a little loop for a fixed sheet. The leaves have fixed \(H\) and \(A_0\), and \(X\) fixes them too. Use separate parallel strands in the tubes and disjoint short connections in the vertex balls, preserving the specified sheet endpoints. This has bounded multiplicity per tube and boundedly many ends per site. After regular neighbourhood subdivision the total chart cost is linear. These operations give an embedded directed Schreier diagram of the four permutations with parallel edges and loops allowed.

To reproduce exactly the probe matrix, use one thin data disk along each directed arrow, terminating inside the two sheet balls at its ends, in disjoint slots even when they coincide. Place one small sheet disk per ball. All disks begin disjoint. In private two-strand balls at the data tips twist one interval of its boundary with one interval of the appropriate sheet circle by the prescribed positive linking weights \(3c+1\) and \(3c+2\) for the two ends of colour \(c\). These are bounded weights. On deleting either family its intervals are individually isotopic rel endpoints to the previous intervals in their disjoint replacement balls. The two families separately remain unlinks. This is the entire numerical matrix of the [native four-generator probe](reading-four-strand-sphere-covers-from-two-unlinks.md), including the sum of the two weights for a fixed point. It determines the tuple up to simultaneous conjugacy. A conjugacy acts on the centre by one of its \(2M\) cyclic translations, and its values on the leaves are forced. Thus dividing the original number of independent packet choices by \(2M\) suffices after forgetting the ring origin and all component labels.

## The uniform rate comparison

The [sphere injection](free-permutation-tangles-with-three-crossings-per-strand.md) gives one width-\((29v+1)\) ball tangle of size \(O(v)\) for each of the \(S_v\) distinct \(v\)-tetrahedron spheres, with different permutations. Pad at the end by trivial strands to a \(k\in[29v+1,29v+6]\) coprime to six. For the \(n,S\) chosen above, fix these same parameters for every \(p\) and choose a sphere independently for each of the \(q=np/k\) packets. The construction has size \(O(np+qv)=O(np)\) with an absolute constant. Consequently
\[
 Q_{n,S}(p,Cnp)\ge \frac{S_v^{np/k}}{2np},\qquad
 \liminf_{p\to\infty} Q_{n,S}(p,Cnp)^{1/(3np)}
 \ge S_v^{1/(3k)} .
\]
The first inequality is meant as a real lower bound on the integer count. This gives the forward implication. Conversely, every edge link in an \(N\)-tetrahedron sphere is specified by a subset of the at most \(6N\) edges. Its union determines its connected components and absolute linking matrix. Thus \(Q_{n,S}(p,T)\le\sum_{N\le T}2^{6N}S_N\), uniformly in all parameters, proving the reverse implication. [Arithmetic and lifted-packet checks](verify_four_strand_permutation_packets.py)
