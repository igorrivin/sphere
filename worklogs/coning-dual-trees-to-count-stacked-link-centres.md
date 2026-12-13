# Counting dual trees through one new sphere vertex

Let \(S_n\) count uncoloured generalized triangulations of \(S^3\), and write \(\lambda=\lim_n S_n^{1/n}\). Then
\[
                              \lambda>11.9454.
\]
The additional vertex patterns come in every size. A connected tree of \(k\) tetrahedra in the dual graph, with the individual face pairings specified, can be replaced by one marked vertex at a cost of \(k+2\) extra tetrahedra. Its link recovers the entire chosen tree. The lower estimate uses the abundance of trees in any connected graph. [Native inverse and rational certificate](verify_stacked_link_centres.py)

## Recovering the donor and all tree edges

Choose a tree of \(k\) distinct chambers in the tetrahedron dual, including the particular dual edges if there are parallel edges. Take their parameter tetrahedra and glue *only* the \(k-1\) indicated pairs of faces. The resulting abstract complex \(B\) is a simplicial stacked ball. To see this, grow the tree from one chamber. Each new tetrahedron attaches along one triangle still on the boundary and brings one new vertex. Every vertex is on the boundary, which has \(2k+2\) triangles. All omitted pairings, including pairs of other facets of these same tetrahedra, are kept as instructions on this boundary.

Replace \(B\) by the cone on its boundary from a fresh vertex \(v\), using its old chart on each boundary triangle. Both pieces are balls with exactly the same marked boundary, so restoring the omitted face pairings preserves the original manifold. The net changes are \(k+2\) tetrahedra and one true vertex. The link of \(v\) is the abstract simplicial boundary of \(B\): the \(2k+2\) new tetrahedra each meet \(v\) at one corner, and all their facets opposite \(v\) omit it. External folds of these facets leave the abstract link unaltered.

Every four-clique of the boundary graph of a stacked ball is the set of vertices of one of its tetrahedra. This holds for the first tetrahedron. Under each stacking, the new vertex has just the three old neighbours in its attaching face, so precisely one new four-clique is created. All old graph edges persist. The four-cliques, joined along their shared three-vertex faces, therefore give the original filling and the \(k-1\) distinguished dual edges. Replacing the marked cone by this filling with the recorded outer facet maps recovers the donor, including omitted pairings internal to the same chamber set. The construction and inverse commute with relabeling. The inverse can be applied even when an omitted pairing is a self-pair of a tetrahedron.

## The vertex-density series

Use \(U_n(y)=\sum_T y^{V(T)}/|\mathrm{Aut}(T)|\) and \(q(y)=\lim_n U_n(y)^{1/n}\), with \(y>0\). For finite rate the weighted consecutive-size ratio exists; \(q(y)\) bounds the one-vertex rate \(\lambda _1\) from below. At almost every \(y\), the limiting weighted vertex density is \(\theta(y)=y(\log q(y))'\). [Weighted ratio and density theorem](unrestricted-sphere-ratios-from-pillows-and-stellar-centres.md)

Write \(t_k(T)\) for the number of selected dual trees of size \(k\), and \(C_k\) for the number of marked centres actually obtainable by their replacements. In inverse-automorphism mass, the bijection gives
\[
 U_{m+k+2}(y)\,\mathbb E_{m+k+2,y} C_k
      =y U_m(y)\,\mathbb E_{m,y} t_k .
\]
Any connected graph on \(m\ge k\) vertices has at least \(m-k+1\) such trees. Fix one spanning tree. When a leaf is deleted all previously counted subtrees avoiding it persist, and one can grow a subtree of order \(k\) from that leaf. Induction starts at \(m=k\). In particular, for every fixed \(k\),
\[
 \liminf_{N\to\infty}\frac{\mathbb E_{N,y}C_k}{N}
                  \ \ge\ y q(y)^{-(k+2)} .
\]
The case \(k=1\) is the known stellar centre. For \(k\ge2\) the links have different numbers \(2k+2\ge6\) of triangles and are distinct from the two- and four-triangle links of the previously counted vertex classes. Sum over finitely many \(k\) first and then let the cutoff grow. Multiplication by \(2q(y)^2/y\) converts a density estimate to one for \((q(y)^2)'\). The new terms therefore contribute at least
\[
                 2\sum_{k\ge2}q(y)^{-k}=\frac{2}{q(y)(q(y)-1)}.
\]
The proof only requires \(q(y)>1\), which already follows from the one-vertex certificate.

## The numerical gain

Put \(\lambda=q(1)\) and \(l=11.6945\le\lambda _1\). The previous vertex counts give the derivative lower estimate
\[
 (q(y)^2)' \ \ge\ 4+
 \frac{2+12/(1-2/q(y))^2}{q(y)}
 +\frac{6+36/(1+\theta(y))}{q(y)^2}.
\]
The new stacked links add \(2/[q(y)(q(y)-1)]\) on the right. The previous work proves local absolute continuity and
\(\int_0^1(1+\theta(y))^{-1}\,dy\ge l/\lambda\).
Also \(q(y)^2\le\lambda^2-4(1-y)\) by integrating the constant term backwards from one. The tangent inequality for \((1-z)^{-1/2}\) now gives
\[
 \int_0^1 q(y)^{-1}\,dy \ \ge\ \lambda^{-1}+\lambda^{-3}.
\]
Using \(q(y)\le\lambda\) in the other decreasing factors and \(q(0+)\ge l\) yields
\[
 \lambda^2\ \ge\ l^2+4+
 \left(2+\frac{12}{(1-2/\lambda)^2}\right)
          \left(\lambda^{-1}+\lambda^{-3}\right)
 +\frac{6+36l/\lambda}{\lambda^2}
 +\frac{2}{\lambda(\lambda-1)}.
\]
The right side decreases for \(\lambda>2\). At \(11.9454\) it exceeds the square of that number by more than \(1/1000\), in exact arithmetic. The same strict lower bound holds in the infinite-rate alternative. The verifier also recovers all 565 selected dual trees of order at least two from the unrestricted two- and three-tetrahedron sphere census and the five-tetrahedron boundary of the four-simplex. [Previous four vertex classes](unrestricted-sphere-ratios-from-pillows-and-stellar-centres.md#combined-lower-bound) · [One-vertex certificate](verify_folded_ring_reassembly_rate.py)
