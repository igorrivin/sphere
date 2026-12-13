# When a four-strand sphere cover has full symmetric monodromy

For the four-strand construction of degree \(3M=3np\), the matching has full symmetric monodromy exactly when it has least block period \(p\). In particular **every** single-block matching has full symmetric monodromy, including at composite odd \(n\). Three allowed differences suffice for the proportion of labelled matchings with smaller monodromy to decay exponentially as \(p\) grows at fixed \(n,S\). With one or two differences the possible least periods are bounded independently of \(p\). The same statements hold after joining the first two branch strands to make the three-component link. The auxiliary linking matrix distinguishes the resulting conjugacy classes even after erasing the projection. [Cover and sphere construction](induced-matchings-in-a-five-strand-sphere-cover-clock.md) · [Decoding the matrix](reading-four-strand-sphere-covers-from-two-unlinks.md)

## Classifying the intermediate subgroups

Take odd \(n\ge3\) and a nonempty progression-free subset \(S\) of the cyclic group of order \(n\). On the \(2M\) central sheets \(C=A_0H\) is addition by one. It fixes \(M\) private leaves. The generator \(Z\) exchanges each even central sheet with its own leaf and fixes every odd site. Each \(2n\)-slot block has the same partial reflection \(A_0\). Its active even sites \(2x\) are characterized by \(-2x\bmod n\in S\). The last generator \(X\) is any perfect matching of the lifted bipartite graph \(G_p\), extended by the identity on the leaves. We call a translation by \(2n\) central slots, and the corresponding shift of the leaves, one block shift.

Consider a system of imprimitivity of this transitive group. If a block contains both a central site and a leaf, its \(C\)-translate meets it at the fixed leaf. Invariance under \(C\) then puts the whole centre in the block. Its image under \(Z\) meets it at an odd site, forcing in all leaves. Thus every proper block meeting the centre consists entirely of central sites. It cannot meet both parities, for \(Z\) would preserve it at an odd site and carry an even site out of it.

The action of \(C\) on the centre is regular cyclic. Its translates of any central block partition the centre into cosets of a single subgroup. Indeed the block containing zero coincides with the set of translations stabilizing it. Thus the central blocks are the congruence classes modulo \(2k\) for a divisor \(k\) of \(M\). The even block determines a leaf block by applying \(Z\), which accounts for all leaves. Since an active even site is carried to an odd site by \(A_0\) and an inactive even site is fixed, each congruence class of bank indices modulo \(k\) is either entirely active or entirely inactive. In particular translation by \(k\) preserves the set of active even bank indices. Its reduction modulo \(n\) gives a period of the active set in the original block. That set is a nonzero scalar multiple of \(S\) and has trivial translation stabilizer. A nonzero period in an odd cyclic group would supply three distinct elements in arithmetic progression by translating any member twice. Consequently \(k=nd\) with \(d\mid p\).

Reduction modulo \(2nd\) and the induced reduction of the leaves give exactly this candidate partition. The background generators \(C,A_0,H,Z\) respect it. The matching \(X\) respects it precisely if it descends to a perfect matching of \(G_d\). In detail, preservation of the blocks from both shores gives a permutation between quotient shores. At any original vertex, each quotient edge incident to its image lifts uniquely, since \(G_p\to G_d\) is a graph covering and \(G_d\) is simple. This also follows by reading the phase on each edge after reducing all the way to \(G_1\). Therefore a matching that descends is the full inverse image of that quotient matching. This is equivalent to invariance under the shift by \(d\) blocks. It classifies all intermediate systems.

A conjugacy between two tuples commutes with \(C\), so on the central cycle it is a translation. It must preserve the parity marked by \(Z\). Writing its displacement as \(2a\), preservation of the active even sites of \(A_0\) again forces \(n\mid a\). The action on the leaves is forced, and all \(p\) block translations preserve the background. Isomorphism of the sheet actions is therefore exactly cyclic translation of the matching. Its stabilizer is the deck group. In particular aperiodicity, a trivial deck group and primitivity are equivalent for this family.

Finally \(C\) is an odd permutation consisting of a single cycle of length \(2M\) and \(M\ge3\) fixed points. Jones's theorem on cycles in primitive groups shows that a primitive group containing it contains \(A_{3M}\). Oddness therefore gives the whole \(S_{3M}\). Conversely at a smaller period the congruence classes just exhibited give a proper block system. For each full-period matching the sheet stabilizer pulls back to a maximal subgroup of index \(3M\) in the branch complement group. [Jones, Primitive permutation groups containing a cycle](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/primitive-permutation-groups-containing-a-cycle/BBF3021D8434AD2C0BB0D3D6CE637008)

## Exact multiplicities and their growth

Let \(P_d\) be the permanent of the adjacency matrix of \(G_d\), with \(n,S\) fixed. Quotient and full inverse image identify the \(P_d\) matchings at \(d\) blocks with all matchings at \(p\) blocks whose period divides \(d\). Write \(\mu\) for the Möbius function and \(\varphi\) for Euler's totient. Möbius inversion and the orbit formula for the cyclic shift give respectively
\[
 F_p=\frac1p\sum_{d\mid p}\mu(p/d)P_d,\qquad
 A_p=\frac1p\sum_{d\mid p}\varphi(p/d)P_d .
\]
Here \(F_p\) counts the full symmetric conjugacy classes and \(A_p\) all conjugacy classes within this family. Both are also counts of the corresponding distinct anonymous linking matrices.

## The threshold at three differences

Each difference \(z\in S\) specifies one integer jump. Take the unique \(x\in[0,n)\) with \(-2x=z\bmod n\), and put \(a_z=([-x]_n)-x\), where brackets denote the representative in \([0,n)\). The corresponding original strip joins \(L_x\) to \(R_{x+a_z}\) in the same block. Varying the block and its phase gives exactly the edge \(L_uR_{u+a_z}\) at every \(u\bmod np\). The jumps are distinct modulo \(n\) and have absolute value less than \(n\). A labelled matching thus gives a periodic word of actual integer jumps on the left bank. Its periodic extension to the two integer banks is again a perfect matching.

Let \(r=|S|\) and \(p=kd\). Cut the periodic word of a \(d\)-block matching immediately before index zero and record the jumps at the \(n\) left sites on either side, giving at most \(B=r^{2n}\) boundary words. If a boundary word occurs in \(m\) matchings, any ordered list of \(k\) of these yields a matching of \(G_p\). Concatenate their length-\(nd\) words and repeat cyclically. For a right site in any piece, all its incoming candidate edges from within that piece have their old jumps. Every incoming candidate from outside starts within \(n\) of one of its two ends and also has its old jump, since the neighbouring piece has the same boundary word. Thus the right site still has exactly one partner. Reading the left-bank jumps in the original fixed intervals recovers the ordered list, including its boundary word.

Writing \(m_c\) for the multiplicities of the boundary words, the power-mean inequality gives
\[
 P_p\ \ge\ \sum_c m_c^k\ \ge\ B^{1-k}P_d^k .
\]
For a proper divisor \(d\) one has \(k\ge2\). If \(P_p\ge B\), this bounds \(P_d/P_p\) by \(\sqrt{B/P_p}\). Regularity and the permanent lower bound give \(P_p\ge (r/e)^{np}\). Hence for \(r\ge3\) the labelled fraction of smaller-period matchings is at most
\[
 \tau(p)\, r^n(e/r)^{np/2},
\]
where \(\tau(p)\) counts divisors. The estimate also holds when \(P_p<B\), since its right side then exceeds one. At fixed \(n,S\) it decays exponentially in \(p\), so \(F_p=(1-o(1))P_p/p\). The exceptional fraction among conjugacy classes is at most \(p\) times the labelled exceptional fraction, since every orbit has size at most \(p\).

For \(r=1\) the single matching has period one. For \(r=2\) let \(a,b\) be the jumps and \(\Delta=|a-b|>0\). Following an \(a\)-edge and then a \(b\)-edge backwards changes the left-bank index by \(a-b\). Thus \(G_p\) consists of \(g=\gcd(np,\Delta)\) even cycles. On each cycle one chooses all \(a\)-edges or all \(b\)-edges, giving exactly \(P_p=2^g\). Every choice is constant on the left-bank cosets modulo \(g\). The shift by \(\Delta/\gcd(n,\Delta)\) blocks preserves all these cosets, so all least block periods divide this fixed integer. In particular \(F_p=0\) for every larger \(p\).

There is a matching upper estimate \(P_p\le(r!)^{M/r}\). For completeness, reveal the partners of a uniformly random perfect matching in a uniformly random order of the left vertices. The conditional entropy at a row is at most the expected logarithm of its number of available neighbours. Conditional on the whole matching, the owners of its \(r\) neighbours are distinct. The rank of the row in the reveal order of those \(r\) owners is uniform. Hence its average log availability equals \(\log(r!)/r\), and summing over the rows proves the estimate. Together with Stirling's formula this pins down both the lower and upper limiting per-sheet rates for full symmetric classes whenever \(r\ge3\).
\[
 (r/e)^{1/3}\ \le\ \liminf_{p\to\infty} F_p^{1/(3np)}
 \ \le\ \limsup_{p\to\infty} F_p^{1/(3np)}
 \ \le\ (r!)^{1/(3r)}=(r/e)^{1/3}\exp(O(\log r/r)).
\]
The constants are absolute. Taking the dense progression-free sets gives unbounded rates across targets of braid index at most four with just three branch components. These rates use the covering degree as size. The whole source mesh supplied by the construction has \(O(np\log(2+n))\) tetrahedra.

## Restricting the tetrahedron criterion to full symmetric covers

Let \(Q^{\rm sym}_{n,S}(p,T)\) count the matrices coming from full symmetric covers in this family that can be represented by two unlinks together embedded as edge subcomplexes of a triangulated sphere of size at most \(T\). Only the matrix of the link representative is prescribed. One absolute \(C_0\) satisfies
\[
 \limsup_{v\to\infty}S_v^{1/v}=\infty
 \quad\Longleftrightarrow\quad
 \sup_{n,S}\liminf_{p\to\infty}
 Q^{\rm sym}_{n,S}(p,C_0np)^{1/(3np)}=\infty .
\]

Use the [four-strand packet construction](permutation-packets-in-four-strand-induced-matching-covers.md). For a fixed input size \(v\), it supplies \(k\le29v+6\) and \(k\mid n\). From \(S_v\) distinguishable width-\(k\) tangles it constructs independent choices in each of the \(np/k\) packets, all at size \(C_0np\). Translation by one block adds \(n/k\) to the packet index and preserves the internal position of every strand. Thus the resulting matching has the same least block period as the cyclic word of length \(p\) on the alphabet of \(U=S_v^{n/k}\) choices per block. For \(S_v\ge2\), at most \(pU^{p/2}\) of the \(U^p\) words are periodic with smaller period. The remaining words therefore supply at least \((U^p-pU^{p/2})/p\) full symmetric matrices, giving a degree-root liminf of at least \(S_v^{1/(3k)}\). In the reverse direction every edge union on an \(N\)-tetrahedron sphere specifies at most one anonymous absolute linking matrix. Summing \(2^{6N}S_N\) over \(N\le T\) gives the required bound for any fixed finite exponential sphere rate. This equivalence also applies to the three-component targets because the same four page permutations and the same probe survive their extra half twists.

For the iterated-log question one block already gives a concrete budget. Suppose there are infinitely many odd \(n\) for which at least \(\exp(cn\log n)\) distinct matrices from the single-block stock have representatives using at most
\[
 T_n=O\!\left(\frac{n\log n}{\log^* n}\right)
\]
tetrahedra, for a fixed \(c>0\). Then at some \(N\le T_n\) the edge-union count gives
\[
 \log S_N\ \ge\ cn\log n-6T_n\log 2-\log(T_n+1).
\]
These \(N\) are unbounded and \(\log^* N\le \log^* n+O(1)\). Thus \(\log S_N=\Omega(N\log^*N)\) along a subsequence. The same proof gives an infinite unrestricted exponential rate for any budget \(T_n=o(n\log n)\) on a stock of that multiplicity. The construction so far meets the multiplicity hypothesis. Its closed mesh uses \(O(n\log n)\).

## Finite checks

The verifier enumerates matchings and computes tuple conjugacy orbits from the action on individual sheets. For each indicated sample it also generates all invariant partitions by closing sheet pairs under the four permutations and taking joins. Permanent computations on the divisor graphs independently check the Möbius and orbit formulas. [Block and divisor verifier](verify_four_strand_block_systems.py)

| \(n\) | \(p\) | \(S\) | Labelled matchings | All classes | Full symmetric classes | Partition lattices checked |
| ---: | ---: | :--- | ---: | ---: | ---: | ---: |
| 9 | 1 | \(\{0,1,3\}\) | 45 | 45 | 45 | 45 |
| 9 | 2 | \(\{0,1,3\}\) | 1,133 | 589 | 544 | 12 |
| 9 | 4 | \(\{1,2\}\) | 16 | 6 | 3 | 16 |
| 7 | 6 | \(\{1,2\}\) | 64 | 14 | 9 | 64 |

The six-block example has matchings of least periods one, two, three and six.
