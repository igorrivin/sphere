# Two boundary cycles at the full leading matching count

For infinitely many odd bank sizes \(M\), at least
\[
             \exp\bigl(M\log M-O(M\sqrt{\log M})\bigr)
\]
of the degree-\(3M\) four-strand sphere covers have exactly two page boundary components. A single transposition at the extra branch value therefore makes the full inverse image of the braid axis one fibred knot in every one of these covers. The five meridian profiles are identical at each degree. The logarithm of the count has the largest possible leading coefficient for a model with one permutation of \(M\) objects. There is also a version at arbitrarily large degrees over each fixed target. The covers are distinguished by the auxiliary linking matrices in their source spheres. Tetrahedron cost for the complete marked source remains \(O(M\log(2+hn))\) at period \(hn\). [Four-strand covers](induced-matchings-in-a-five-strand-sphere-cover-clock.md) · [One joining transposition and its local cost](one-fibred-lift-of-the-axis-for-all-four-strand-matchings.md)

## The allowed integer displacements

Fix a sufficiently large odd \(n\) divisible by 101 and coprime to 3. Take an integer-progression-free set \(S\subset(0,n/5)\) of positive even integers all congruent to 10 modulo 101, of size \(r\ge n\exp(-O(\sqrt{\log n}))\). For instance take \(10+202u\) from a Behrend set in a sufficiently short initial interval. All progressions in \(S\) modulo \(n\) are integer progressions by the interval bound. [Progression-free set construction](https://arxiv.org/abs/0801.4310)

For any \(p\) coprime to 6 put \(L=np\). Let \(\mathcal P\) be the permutations of \(\mathbb Z/L\) whose displacement at every point is one of the actual integers in \(S\), interpreted modulo \(L\). The associated bipartite graph is \(r\)-regular and simple. The permanent bound gives \(|\mathcal P|\ge L!(r/L)^L\ge(r/e)^L\).

Take \(h=4t+1\) with \(t\ge1\), and use period \(hn\) on \(p\) blocks of the four-strand clock. Its larger bank has \(M=hL\) sites. Identify a site with \(hx+i\), \(0\le i<h\) and \(x\in\mathbb Z/L\). The allowed difference set modulo \(hn\) consists of the residues of
\[
                  1+ha,\quad 1-ha\quad(a\in S),\qquad 1+2h .
\]
Subtracting one and dividing by \(h\) identifies progression equations with those in \(S\cup(-S)\cup\{2\}\) modulo \(n\). The three residues \(10,-10,2\) modulo 101 have no nonconstant three-term progression. Inside a single residue class the claim follows from the choice of \(S\), its negative, or the singleton. All these integer displacements are odd and strictly between \(-hn\) and \(hn\). They give the specified edges also on the actual \(p\)-block graph. Indeed the unshifted reflection on the \(2hn\) central slots of one block joins \(L_u\) to \(R_{hn-u}\) for \(u=(hn-d)/2\) and any displayed integer \(d\). Its displacement as an integer is \(d\). Translating by the phases and whole blocks gives \(L_xR_{x+d}\) at every global site.

## Equal permutation products

For a list of permutations, its product means their composition in traversal order, applying the first entry first. Write \(k=2t\). For a word \(P=(P_1,\ldots,P_k)\) in \(\mathcal P\), let \(E(P)\) and \(O(P)\) be the products of its even and odd entries in increasing index order, and let \(U(P)\) be its whole product. Retain pairs of words \(P,Q\) such that
\[
 E(P)=O(P)=E(Q)=O(Q),\qquad U(P)=U(Q).
\]
Every product of at most \(k\) letters has at most \(B=(2hn+1)^L\) possibilities. At each argument its total displacement is a sum of at most \(k\) allowed jumps, of absolute value at most \(hn\). This bound remains uniform per site as \(p\) grows.

Both parity lists have length \(t\). Counting the choices where their two products agree and applying Cauchy–Schwarz gives at least \(|\mathcal P|^{2t}/B\) eligible words \(P\). Divide these words by the pair of values \((E(P),U(P))\), at most \(B^2\) cells. A second application of Cauchy–Schwarz gives at least
\[
                \frac{|\mathcal P|^{\,h-1}}{(2hn+1)^{4L}}
\]
ordered pairs \(P,Q\) satisfying all the equalities.

Build a bank permutation \(\pi\) by sending \((i,x)\) to \((i+1\bmod h,g_i(x))\). At the wrap layer \(i_*=h-1\) set \(g_{i_*}=T^3\) where \(T(x)=x+1\bmod L\). Index the remaining layers by \(j=i-i_*\bmod h\). At \(j=1,\ldots,k\) use \(P_j\). At relative layer \(h-j\) use \(Q_j^{-1}\). Thus a forward passage around all the nonwrap layers encounters
\[
                 P_1,\ldots,P_k,Q_k^{-1},\ldots,Q_1^{-1}.
\]
At an ordinary layer the physical displacement is \(1+ha\) or \(1-ha\) for the relevant \(a\in S\). At the actual wrap the additional displacement in the fibre is three, so the physical displacement is \(1+2h\). The constructed permutation is a legal matching of the specified graph. Reading the individual layers recovers the ordered pair \(P,Q\) before shifting the bank origin.

The \(h\)-step return of \(\pi\) on the wrap layer is \(T^3\), since the nonwrap passage has product \(U(Q)^{-1}U(P)=1\). Now take \(\tau\pi\), where \(\tau\) adds one to the physical bank position after applying \(\pi\). This advances by two mod \(h\). In addition to the \(g_i\) it adds \(T\) precisely just after \(g_{h-2}\), since that layer's output lies at residue \(h-1\). Starting at the wrap layer, the other visited relative indices are first \(2,4,\ldots,h-1\), then \(1,3,\ldots,h-2\). The first list consists of the even \(P\)'s followed by the inverses of the odd \(Q\)'s in reverse order. Its product is \(O(Q)^{-1}E(P)=1\). The second list gives \(E(Q)^{-1}O(P)=1\). The extra carry occurs between these two lists, because absolute layer \(h-2\) is relative layer \(h-1\). Hence the whole \(h\)-step return of \(\tau\pi\) on the wrap layer is \(T^4\). Both translations are full \(L\)-cycles, since \(\gcd(L,12)=1\). Both actions on layers are transitive, so \(\pi\) and \(\tau\pi\), and therefore also \(\pi\tau\), are full \(M\)-cycles.

## Counting the covers and closing the binding

The old page has exactly two boundary components by the formula \(\#\operatorname{cyc}(\pi)+\#\operatorname{cyc}(\pi\tau)\). One has degree \(2M\) and the other degree \(M\). Every \(X\)-edge joins the two components. Choose just the edge out of bank index zero for the [one-transposition gate](one-fibred-lift-of-the-axis-for-all-four-strand-matchings.md). The result has one binding of degree \(3M\), fibre genus \((M+1)/2\), and full symmetric monodromy. Forgetting the covering labels costs at most \(p\) because conjugacies of the old four-meridian tuple are exactly translations by whole blocks. The new tuple determines the old one. In fact the canonical choice above removes this factor. An intertwiner must preserve the old central parity and send the unique even support point of \(Y\) to the corresponding point in the other input. That point is always \(L_0\). The translation is therefore zero, and all leaves are determined by the calibration. To retain the anchor in the numerical invariant, use the [directed permutation probe](reading-four-strand-sphere-covers-from-two-unlinks.md#a-probe-for-directed-permutations-of-any-cycle-type) for all five page generators, including \(Y\). The original four-generator probe alone gives the bound with division by \(p\). [Block conjugacies](full-symmetric-monodromy-in-four-strand-sphere-covers.md)

At this degree over this fixed target the resulting number \(F\) of inequivalent covers satisfies
\[
                  F\ \ge\ \frac{|\mathcal P|^{h-1}}{(2hn+1)^{4L}}\ \ge\ \frac{|\mathcal P|^{h-1}}{p(2hn+1)^{4L}} .
\]
Choose \(h=4t+1\) of order \(\sqrt{\log n}\). Uniformly in \(p\) coprime to 6 this gives
\[
 \log F\ \ge\ M\bigl(\log(hn)-O(\sqrt{\log(hn)})\bigr) .
\]
Indeed \((h-1)\log(r/e)/h\) loses \(O(\sqrt{\log n})\) compared to \(\log n\), and \(4\log(2hn+1)/h\) and \(\log h\) lie in the same error. At \(p=1\), the period \(hn\) equals \(M\). At each fixed \(h,n\), all the indicated \(p\) use the same downstairs branch link and gate. Its per-sheet lower rate differs from the elementary upper bound \((hn)^{1/3}\) for the original degree-\(3M\) matching stock by at most a factor \(\exp(O(\sqrt{\log(hn)}))\). The estimates distinguish covering actions and their numerical probes; classifying the binding knots alone would require additional information.

## A closed sphere carrying every probe entry at cost independent of the number of roles per site

For any of these \(M=hL\) site matchings the entire anonymous linking matrix has a representative in a closed triangulated \(S^3\) using
\[
                             O(M[1+\log n])
\]
tetrahedra, with an absolute constant also independent of \(h,p\). This includes the entries for the fifth meridian if all five are probed. The size of the actual marked sphere cover with its fibred binding above is \(O(M\log(2+hn))\). The construction here chooses the representative of the numerical linking matrix.

First consider one column of \(L=np\) increasing sites on a cyclic bank. Every displacement of \(P_i\) is forward by less than \(n\), and every displacement of \(Q_i^{-1}\) is backward by less than \(n\). The wrap translation \(T^3\) also satisfies the forward bound. There is a ball tangle of size \(O(L[1+\log n])\) carrying any one of these permutations between the ordered banks. For \(p=1\) use the general relative permutation ball of width \(n\). For \(p\ge2\) divide into \(p\) contiguous blocks of \(n\) sites. In the forward case a wire stays in its block or moves to the next block cyclically. If \(c_j\) wires leave block \(j\), the number arriving in block \(j\) is \(n-c_j+c_{j-1}\). Hence all \(c_j\) equal a common \(c\). In each block put its stationary and moving wires into two consecutive groups by an input permutation ball. Stably separate the moving groups of all the blocks onto one bank of \(pc\) sites, leaving the stationary groups on their own bank. Rotate the moving bank by \(c\) positions cyclically, so each moving group enters the next block in order. Restore the interleaving and use an independent output permutation in each block to reach the prescribed sites. Zero-width groups may be omitted. The backward case rotates in the other direction. The two sets of local width-\(n\) balls together cost \(O(pn[1+\log n])\). The stable separations, single rotation and bank collars cost \(O(L)\). These are spatial ball tangles with the end orders marked. [Relative permutation ball](euler-pattern-pruning-by-unmarked-ball-replacements.md#a-relative-pairing-ball) · [Stable partitions and chart conventions](adaptive-routing-of-sparse-catalogue-supports.md#relative-port-operations) · [Protected cyclic rotations](grid-braid-page-expanders.md#a-cyclic-shift-of-each-row-with-the-whole-grid-chart-protected)

Transpose the \(L\)-by-\(h\) input array from the increasing order \(hx+i\) to consecutive role columns, in increasing \(x\) in each column. Insert the \(h\) column tangles in disjoint rooms. Cyclically rotate the bank of \(hL\) sites by one entire \(L\)-site group to take role \(i\) to \(i+1\), then reverse the rectangular transpose. The two transposes, whole-group rotation and the attachment of the ordered charts all cost \(O(M)\). This constructs the actual two-bank tangle for \(\pi\) at the displayed bound. [Physical transpose and side-by-side assembly](expanding-theta-port-reduction.md#one-port-for-repeated-transports-in-an-arbitrary-row-order)

Add the alternating central ring on the boundary of this ball and the noncrossing \(A_0\) chords in the opposite ball. The leaf edges for \(Z\) are local. The routes for \(H=A_0C\), \(Z'=XZX\) and the individual \(Y\) edge use constant multiplicity of these tubes and boundedly many connections in each vertex ball. For \(Y\) take a parallel copy of the chosen \(X\) edge and a small loop at each fixed site. This gives the full directed permutation graph for the original or conjugated tuple with \(O(M)\) overhead and with its matchings embedded. The fixed ribbon disks and the bounded number of full twists at their tips then give the required matrix as the absolute pairwise linking of two unlinks in this same sphere. [Ring and upper meridian routes](permutation-packets-in-four-strand-induced-matching-covers.md#from-the-matching-to-every-directed-meridian-in-the-probe) · [Numerical probe construction](reading-four-strand-sphere-covers-from-two-unlinks.md#a-probe-for-directed-permutations-of-any-cycle-type)

This bound saves an unbounded factor compared with \(O(M\log(hn))\) if \(\log h/\log n\) tends to infinity. The number of independent allowed permutations in a column still contributes \(O(L\log n)\) to the logarithm of the count, so this geometric saving alone gives no superexponential estimate by tetrahedron count. The argument preserves the linking matrix. It does not establish a smaller mesh of the original fibred binding or its specified open book.

[Cycle-product, actual displacement and block checks](verify_full_cycle_equal_products.py)
