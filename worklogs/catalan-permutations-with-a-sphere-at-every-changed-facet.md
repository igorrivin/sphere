# Catalan permutations with an independent sphere at every changed facet

Let \(B(z)\) count unrestricted generalized \(S^3\) triangulations with a tetrahedron distinguished by a full ordering of its parameter corners. Let \(E(z)\) count those flags whose face opposite the last corner is an embedded triangle. Both series start in positive degree. Write \(C(x)=\sum_{p\ge0}\operatorname{Cat}(p)x^p=(1-\sqrt{1-4x})/(2x)\). Then
\[
 E(z)\succeq C\bigl(z^2(1+E(z))\bigr)-1.
\]
A carrier with \(2p\) tetrahedra has \(p\) interchangeable colour-0 facet pairs. It carries both one of \(\operatorname{Cat}(p)\) different sphere gluings and \(p\) independent optional fully flagged \(E\)-donors of any sizes, at their actual tetrahedron counts. The inverse uses one output flag. The density of one such port per two tetrahedra attains the maximum for any one colour matching.

## The carrier and its cyclic order

Take \(p\) black flags and \(p\) white flags, indexed modulo \(p\). Let \(a\) match black \(i\) to white \(i\), and \(b\) match black \(i\) to white \(i-1\). Put colours \(0,1\) on \(a\) and colours \(2,3\) on \(b\). Every flag represents a tetrahedron, and each matching pairs the indicated facets preserving all vertex colours. For \(p=1\) this is the double of a tetrahedron. For \(p>1\), any \(a\)-pair is a proper \(01\) dipole since its ends lie in different \(23\) digons. Cancelling it gives exactly the ring at \(p-1\), hence these tables all represent \(S^3\). The graph with any one colour omitted is connected, so the initial crystallization is contracted.

Select every black end. The \(01\) first return is the identity, and the \(02,03\) first returns are the same full cycle. Thus the common-circuit criterion gives precisely \(\operatorname{Cat}(p)\) partner permutations of colour 0 yielding a manifold, and each gives \(S^3\). Equivalently, each transposition in a shortest factorization must split the common mixed cycle and merge two \(01\) cycles. Splitting all the way to a chosen noncrossing partition determines the partner permutation uniquely, and every such partition is available. The \(123\) graph is unchanged, with basepoint the black tetrahedron at 0. Traversing colour 1 and then colour 2 takes black \(i\) to black \(i+1\), so this single root individually identifies every position. [Common-circuit criterion and proof](sphere-permutations-on-the-common-mixed-circuits-of-a-module-chain.md)

## Inserting arbitrary sizes and reading the data

At each black colour-0 facet choose the empty filling or a donor counted by \(E\). Slitting its selected embedded face gives a ball with two triangular boundary banks. Insert the ball in the carrier facet pairing, with the black side attached to the donor's distinguished tetrahedron at its selected face. Its first three ordered corners match carrier colours \(1,2,3\) in that order. The remaining bank restores the same colour correspondence to the white tetrahedron. The operation replaces a disk seam by a ball with the same two outside triangles and preserves the PL sphere. It may also be carried out by attaching the ball to the black parameter tetrahedron first, then restoring all of its old outside pairings. Consequently simultaneous insertions in separately paired facets work even if their physical rims share edges. Each slit donor has three distinct boundary vertices and makes no identification between different carrier vertices. In particular the colour-0 face of the chosen carrier root stays embedded.

Give that root the corner order \((1,2,3,0)\). Propagate corner colours only over faces of colours \(1,2,3\). This finds the entire connected \(123\) graph and enters no filling. If a colour-0 facet meets another reached tetrahedron directly, its slot is empty. Every component of the dual table outside the reached set is exactly one nonempty filling, since its face table is connected and it has precisely its two original exits. These exits identify the switched carrier's black-to-white matching, even when several carrier facets have the same three true vertices. Recap each filling by matching its actual boundary corners via the old carrier colour correspondence. The bank on the black side gives the original distinguished tetrahedron, the other three corner names fix its full flag, and the corner opposite the bank is last. Thus the inverse determines \(p\), the partner permutation, and every choice of empty slot or donor. An uncoloured flagged isomorphism respects this decoding because the root initializes all four colours.

For fixed \(p\) the resulting series is \(\operatorname{Cat}(p)\,z^{2p}(1+E(z))^p\). The recovered \(123\) graph has \(2p\) tetrahedra, so different values of \(p\) have disjoint flagged images. Summing proves the claimed coefficientwise inequality. Its unflagged outputs have at most \(24N\) distinct descriptions at final size \(N\).

## Combining with the cyclic inventories

The previously constructed two-pillow words all have an embedded face opposite the last corner of the output flag. For \(F(z)=6z^4B(z)\) they give \(E\succeq F/(1-F)\). In particular the full and embedded-face series have the same radius \(R\), also the radius of the unflagged unrestricted counts. This comparison uses unrestricted input donors, including one-vertex donors with all four old corners equal. Putting such a word in a single carrier slot permits an arbitrary ordered list there. [Pillow preparation and recovery](two-pillows-for-flagged-sphere-words.md)

The nine rooted two-cell folded words on an arbitrary nonempty list of unrestricted flagged spheres have series \(9z^2B/(1-z^2B)\). Their distinguished tetrahedron either has a facet paired to another of its own facets or is a cut vertex of the dual graph. Indeed a blank has a self-pair and removing a centre separates its donor from the rest of the shell, even for a one-letter word. The Catalan carrier root has neither property. Its neighbours across colours \(1,2,3\) lie in the original ring, which is connected after deleting any one tetrahedron, including for \(p=1\). Each pair of exits from a nonempty payload lies at different carrier tetrahedra. Thus each payload stays joined to the remaining carrier after removing the root. The carrier root has no self-paired facet since the carrier remains bipartite and any nonempty slot leads to a different tetrahedron. These two families therefore add as flagged outputs:
\[
 B(z)\succeq
 \frac{9z^2B(z)}{1-z^2B(z)}
 + C\!\left(\frac{z^2}{1-6z^4B(z)}\right)-1.
\]
The same disjointness allows the Catalan term \(C(z^2(1+E))-1\) to be added to the full centre-rooted trace bound \(3\sum_{k\ge2}\operatorname{tr}(M^k)\) for the mixed embedded and folded-face inventories. These are two separate choices of cyclic family. [Two-cell folded root inverse](two-tetrahedra-per-letter-in-a-folded-sphere-fan.md) · [Mixed-size trace and its two donor classes](three-way-folded-seams-and-variable-sphere-words.md)

If \(R>0\), the two-cell folded bound already gives \(R^2B(R)\le 1-3R\) by differentiating at \(0<z<R\) and taking limits. Critical finiteness for the unrestricted flagged series also follows from the earlier two-pillow bound. The new simultaneous inequality is
\[
 \frac{9R^2}{(1-R^2B(R))^2}
  +\frac{6R^6}{(1-F(R))^2}\,
    C'\!\left(\frac{R^2}{1-F(R)}\right)\ \le\ 1 .
\]
Indeed subtracting the constructed coefficientwise family from \(B\) leaves nonnegative coefficients. After differentiation the displayed left side, with \(z<R\) in place of \(R\), is the multiplier of \(B'(z)\) from differentiating through the input series. The remaining explicit derivatives in \(z\) are strictly positive. Thus this multiplier is strictly below 1 for \(z<R\), and monotone convergence gives the boundary inequality. Separately the embedded-family recurrence gives
\[
 R^2 C'\!\left(R^2(1+E(R))\right)\le 1,\qquad
 R^2(1+E(R))<\tfrac14 ,
\]
the strict inequality following from divergence of the Catalan derivative at \(1/4\). These estimates tighten the previous folded-word pressure by a strictly positive term. They are compatible with a finite exponential rate. Within this carrier all \(p\) free partner changes together have logarithmic stock \(p\log4-\tfrac32\log p+O(1)\); the independent size and identity choices of the payloads contribute exactly the factor \((1+E)^p\).

There is a direct consistency check on an attempted unbounded-rate bootstrap from these recursions. Fix any positive-degree polynomial \(P\) with nonnegative coefficients to dominate a prescribed finite set of stock floors. The formal system can be majorized by setting \(E=B=X\) and taking the least solution of
\[
 X=P+\frac{9z^2X}{1-z^2X}+\frac{6z^4X}{1-6z^4X}+C\bigl(z^2(1+X)\bigr)-1 .
\]
Its coefficients are nonnegative by iteration. The right side is analytic near \((z,X)=(0,0)\) and its partial derivative in \(X\) there is zero, so the implicit function theorem gives a positive radius. This abstract majorant satisfies the two-cell folded, pillow-word and Catalan lower inequalities simultaneously for any such finite floors. It locates the extra growth needed for an unbounded-rate argument in geometric information beyond these inequalities alone.
