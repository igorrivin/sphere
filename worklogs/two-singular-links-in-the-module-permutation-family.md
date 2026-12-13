# A factorial family with two prescribed singular links

At size \(N=16m\) the 16-flag module construction has \(p=3m\) designated edges. For every \(1\le g\le(p-1)/2\), put \(q=2g+1\). Reassigning the partners of just \(q\) of the edges gives at least

\[
    \frac{1}{48N}\binom pq\frac{2(q-1)!}{q+1}
      = \frac{(p)_q}{24Nq(q+1)}
\]

distinct uncoloured tetrahedral tables whose only singularities are **two vertices, both with connected orientable link of genus \(g\)**. Here \((p)_q=p(p-1)\cdots(p-q+1)\). Both singularities are present for every input in this lower bound. At \(g\asymp p\log^*p/\log p\) their unlabelled count has logarithm \(\Omega(N\log^*N)\). [Designated edges and circle orders](sphere-permutations-on-the-common-mixed-circuits-of-a-module-chain.md)

## The links for every reassignment

Use the common black-to-black first-return order \(\alpha\) on the \(02\) and \(03\) circuits. For a permutation \(\sigma\) of the \(p\) selected black ends, reassign the white partner by precomposing the colour-0 matching with \(\sigma\). Write \(c(\tau)\) for the number of cycles including fixed points, and compose right to left. Among each of the two mixed circuit types, the old selected circuit is replaced by \(c(\alpha\sigma)\) circuits. The selected \(01\) circuits have identity first return and are replaced by \(c(\sigma)\) circuits in place of \(p\).

The residues on colours \(012\) and \(013\) both remain connected. Even deleting all the chosen edges preserves this connectivity. The old \(01\) circuit through a deleted edge supplies a detour between its ends containing no other deleted edge. The Euler characteristic of each of the two surfaces therefore changes from 2 by \(c(\sigma)-p+c(\alpha\sigma)-1\). Their common genus is

\[
                 g(\sigma)=\frac{p+1-c(\sigma)-c(\alpha\sigma)}2 .
\]

The \(123\) residue stays a sphere. In the original connected spherical \(023\) residue, each chosen edge has the same two incident faces, the indicated \(02\) and \(03\) circuits. Draw disjoint dual arcs between the face centres through the \(p\) edges. Their union is a planar dipole with \(p\) parallel edges and \(p\) complementary regions. Deleting the crossed primal edges leaves one primal component per region. Indeed the other faces avoid the dual arcs, and within either crossed face each sector between consecutive arcs retracts onto its intervening boundary path. The components each meet exactly two free ends, one black and one white, in their order along the old \(02\) circuit. Thus rewiring joins these components into exactly \(c(\alpha\sigma)\) components, read along the new \(02\) circuits meeting the selection. The total Euler characteristic of the \(023\) residue is \(2+2(c(\alpha\sigma)-1)=2c(\alpha\sigma)\). Every component is an oriented closed surface, so each is a sphere. This argument includes components whose two ends came from the same old cycle of another colour. In a properly four-coloured bipartite table the links of open edges are circles and open faces have two sides, so the vertex analysis exhausts the singularities.

## The same family at two tetrahedra per position

For any \(p\), take an alternating cycle of length \(2p\) with its two edge matchings \(A,B\). Use \(A,A,B,B\) as the four colour matchings. All \(p\) black positions have separate \(01\) circuits and coincide in the circular orders of the single \(02\) and \(03\) circuits. The three-colour links of the original table are connected spheres by the alternating cycle and Euler characteristic. More explicitly, after reassigning colour 0, subdivide each true \(23\) edge at its midpoint. Each parameter tetrahedron splits into two cones on its triangle with vertices 0, 1 and the midpoint. The colour-2 and colour-3 matchings agree. Hence within the two halves these equatorial triangles acquire identical edge gluings, including along the 01 edges, while the colour-0 and colour-1 face pairings preserve the two poles. The connected \(012\) and \(013\) residues give a single pole on each side. The subdivided table is the suspension of the resulting connected orientable surface. Its genus is the same \(g(\sigma)\) computed above. In particular the original identity table is a sphere, and the genus-zero permutations on this ring give precisely the Catalan family. All counts and the cost of forgetting labels therefore also hold with **\(N=2p\)**. Truncating the two poles leaves the surface times an interval, with the same equatorial chart at both ends. This removes any need to identify a hidden gluing between the ends of this smaller carrier.

## Concentrating the permutation on an arbitrary subset

Choose any \(q\) of the selected ends and let \(\alpha_Q\) be their induced cyclic order. Take \(\sigma\) to be one full cycle on that subset, fixing its complement, and require \(\alpha_Q\sigma|_Q\) to be a full cycle as well. Inserting the skipped fixed positions of \(\sigma\) back into the mixed order subdivides transitions without changing their cycle count. Thus \(c(\alpha\sigma)=1\), \(c(\sigma)=p-q+1\), and the displayed genus is precisely \(g\).

For a fixed cycle of odd length \(q\), the number of ordered factorizations into two full cycles is \(2(q-1)!/(q+1)\). Here the factors are \(\alpha_Q\sigma|_Q\) and \((\sigma|_Q)^{-1}\). Every resulting permutation specifies its own support, giving the stated binomial factor. A root and its initial colours name every position via the unchanged connected \(123\) residue. Erasing the root, the colours and the bipartition costs at most \(48N\), as for the sphere permutations. [Cangelmi's factorization theorem](https://www.sciencedirect.com/science/article/pii/S0195669803001070)

For \(q\le p/2\), the factorial ratio lies between \((p/2)^q\) and \(p^q\). Hence the logarithm of the explicit rooted family is \(q\log p+O(q+\log p)\), while forgetting its markings subtracts at most \(O(\log N)\). This count uses the physical tetrahedron total prior to any repairs.

To transfer it to spheres, truncate the two singular vertices in each table and retain the exterior cells with their old face identifications. A fixed subdivision per truncated tetrahedron suffices and has finitely many cell roles. If a subfamily of logarithmic size \(\Omega(g\log p)\) admits triangulated fillings giving \(S^3\) with total size \(K=o(g\log p)\), including the exterior, the uncoloured sphere rate is unbounded. For this implication the fillings must retain a copy of the exterior whose original cell roles are readable with \(O(K)\) bits. For example an unchanged standard truncation can be marked using a fixed alphabet on its flags. Cutting out the marked filling pieces reads the old cells, and coning each boundary restores the missing vertex. Thus forgetting these data and pigeonholing among at most \(K\) sizes costs \(O(K+\log K)\) in the logarithm. At the iterated-log choice above a uniform linear-size repair would suffice. The count by itself does not pay for the fillings.

The [verifier](verify_two_singular_links_in_the_module_family.py) computes every vertex-link component directly from the changed face tables for all six-position permutations of the two-module chain and the twelve-tetrahedron alternating cycle. It compares the two positive genera and the number and topology of all remaining links with the cycle formulas, and counts the single-cycle subfamilies for each possible positive genus.
