# One working edge for every write of a two-bank matching

Let the four vertices of a quadrilateral be \(q,G,W,X\) in cyclic order. In its join with a circle of \(4r+2\) stations, reserve three consecutive stations \(u_i,a_i,v_i\) for each source, then a blank, the \(r\) targets \(b_j\), and a second blank. Every permutation can be written as actual edges \(a_i b_{\pi(i)}\), in any prescribed order, while keeping a **single physical \(qG\) edge** after every operation. The unaltered \(WX\) link keeps the numerical order. A return path for the second filling may use *unused* stations or old filling vertices. The price of this path is the only variable cost.

## The two slopes and their cost

Assume inductively that the source triple is still consecutive at the working edge and all four stations being used have their unique original gate face. First apply the ordinary lune on \(qG\) between the two guard faces \(qGu,qGv\). The small daughter edge has link the triangle \(u,a,v\). On the small daughter use the face \(qGa\), and on the other daughter use the target face \(qGb\). The two daughters together are an unknot. For example, the doubled guard triangle \(qGu\) has two distinct copies with common sides \(qu,Gu\), so they span a disk between the two daughter edges. The orientable crossed lune on these two gates therefore has exterior \(T^2\times I\) by the [two-edge exterior theorem](crossed-lunes-on-an-unknotted-two-edge-circle.md#the-local-exterior). It creates the edge \(ab\) and rejoins the daughters to one \(qG\).

At \(q\), use the three old rim edges on \(u,a,v\) as a closed slope. In the pre-crossing link sphere they bound the triangular star of the small daughter direction. Opening the gate slits cuts that star along its radius to \(a\). As an oriented chain its outer rim now differs by a boundary from the bigon made of the two copies of the first slit. The slit to \(b\) misses the whole triangular star. Its three distinct material corner names give an embedded rim in the new link. Thus it represents the first gate slope up to sign. The cap with one triangle per bank costs two tetrahedra.

At \(G\), before crossing, take a simple path from the \(Ga\) direction at the first gate to the \(Gb\) direction at the second gate, avoiding the two \(Gq\) directions. Such a path always exists. There is no edge between the two excluded vertices in the link since every tetrahedron has four distinct material names. The complement of two points in the link sphere is connected. In each simplex of the complement retract onto the face on the retained vertices by renormalizing their barycentric coordinates. This gives a retraction onto the induced subcomplex, hence its one-skeleton is connected. All edges of the path stay in the crossed link. Close it by the *new* link edge \(ab\) of the crossed pillow. This is a simple cycle, including when the return uses a single old, parallel link edge. At \(a\) the two radial edges of the first gate bigon separate the new sector containing the bridge from the old sector containing the return. The cycle meets the bigon just at \(a\), with alternating branches. Their algebraic intersection is therefore \(\pm1\). The doubled first gate gives an annulus transporting its slope between the two product ends. The two specified fillings give \(S^3\).

The first cap uses no \(G\), and the second uses no \(q\). They can be installed without shifting either other's slopes or splitting \(qG\). For a path of length \(h\), cap the \((h+1)\)-gon by a fan with a new centre on each bank and identify the corresponding bases. This costs \(2(h+1)\) tetrahedra and works for repeated material names at distinct nonconsecutive directions. For \(h=2\) use an unsubdivided triangle on each bank for a cost of two. Including the two lunes and the first cap, each write costs
\[
 c(h)=\begin{cases}
 8 & h=2,\\
 8+2h & h\ne 2.
 \end{cases}
\]
For the disjoint fresh banks here one has \(h\ge2\), because there was no earlier edge between this source and this target. The length-one convention applies more generally to a pre-existing pair.

## Induction and the unlabelled count

The two lunes only open faces on the four selected stations. The untouched tetrahedra \(qGu_i a_i\), \(qGa_i v_i\) still meet along \(qGa_i\) for each virgin source, and the virgin gate faces remain unique. The caps use no tetrahedra containing both working vertices. This proves the induction even when a previous long return passed through one of today's stations and split its \(G\)-direction. One must use the direction on its actual gate. Since \(GX\) does not exist initially and neither cap creates it, the entire \(WX\) star and also the \(qX\) star retain their original triangulations. A triangle cap has no new boundary diagonals. A long cap introduces only diagonals to its fresh centre. The guard lune introduces \(uv\). Thus the only true source–target adjacencies are exactly the recorded pairs.

Given a tetrahedron flag on \(WX\) choosing the first station and a reading direction for its link, one recovers the two numerical banks and hence the permutation. Forgetting that flag has multiplicity at most \(24N\) in a triangulation of size \(N\). Starting with \(16r+8\) tetrahedra gives
\[
 N=16r+8+8r+2\sum_{j:h_j\ne2}h_j.
\]
For a set of permutations realizable by *some* write order and path choices with size at most \(L\), pigeonholing the size and forgetting the flag loses at most \(24L^2\). In particular a family of \(\exp(\Omega(r\log r))\) distinct permutations with total return length \(o(r\log r)\) proves the desired superexponential lower bound. The use of one physical working edge and of unspent directions removes two earlier restrictions on these paths. The required total-distance estimate does not follow from connectivity.

[Verify the path, both intermediate manifolds, working edge, bank order, exact cost and recovered edges in Regina](verify_off_axis_pair_writes.py). The script includes repeated writes and a nonmonotone source schedule. Its tests are finite checks of the construction.
