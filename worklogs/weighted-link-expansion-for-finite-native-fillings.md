# Weighted link expansion for finite native fillings

Let three partitions of a set of \(n\) sites have connected pairwise incidence graphs. Assume they admit synchronized planar rotations, so that their three-vertex triangle complex \(P\) thickens to a compact orientable 3-manifold \(W\). Its triangles are the sites, its three edge families are the blocks, and the links of its vertices are the three bipartite incidence multigraphs. A compatible choice of rotations builds a face pairing with \(2n\) tetrahedra. [Native construction and recovery](native-sphere-tables-from-three-set-partitions.md)

Give every site \(v\) a positive weight \(w_v\). On the two block sets opposite vertex \(k\), let \(M_k\) have entry \(\sum_v w_v\) over sites in the corresponding block intersection. Write \(r,c\) for its row and column sum vectors, and \(W_*=\sum_v w_v\). Let \(s_k\) be the operator norm
$$
s_k=\left\|
   D_r^{-1/2}(M_k-rc^\top/W_*)D_c^{-1/2}
   \right\|_2 .
$$
Here \(D_r,D_c\) are diagonal matrices with the indicated row and column sums. The norm is the largest correlation of centered functions on the block sets, with value zero if a side is a singleton.

**Theorem.** If there is a choice of site weights giving
$$
               s_0^2+s_1^2+s_2^2+2s_0s_1s_2<1,                 \tag{1}
$$
every compatible rotation yields a closed orientable manifold with finite fundamental group. Thus every orbit of successful rotation systems contributes to the finite-group count at cost two tetrahedra per site, with multiplicity at most \(48\) across all ordered triples up to renaming and their rotations up to automorphisms. The finite-group transfer then gives a sphere lower bound from a superexponential stock of these orbits. The cardinality of such a stock is a separate counting problem. [Finite-group transfer](sphere-growth-from-triangulations-with-finite-fundamental-group.md)

## The inequality on every finite cover

Take any connected finite cover of \(P\) and lift the site weights. Orient the three edge families cyclically, from colour \(0\) to \(1\), \(1\) to \(2\), and \(2\) to \(0\). Give an edge the sum of the weights of its incident triangles. Each real cohomology class has a cocycle representative \(f\) orthogonal to coboundaries in this edge inner product. Orthogonality to the coboundary of a vertex indicator says that the weighted sum of the incoming edge values there equals that of the outgoing edge values.

For a lifted vertex of colour \(k\), sample a triangle corner there with probability proportional to its weight. The values \(U,V\) of \(f\) on the incoming and outgoing sides have a common mean \(\mu\). The joint distribution is the normalized table \(M_k/W_*\), since the cover identifies this link with the base link. In particular
$$
 \mathbb E(UV)\ \ge\ \mu^2-s_k\sqrt{\mathrm{Var}(U)\mathrm{Var}(V)}
        \ \ge\ -s_k\sqrt{\mathbb E(U^2)\mathbb E(V^2)}.
$$
Write \(e_i(\Delta)\) for the edge opposite colour \(i\) in the triangle \(\Delta\), and set \(X_i^2=\sum_\Delta w_\Delta f(e_i(\Delta))^2\). Multiply the corner inequality by the local total weight and sum over colour \(k\) vertices. Cauchy–Schwarz gives
$$
\sum_\Delta w_\Delta f(e_i(\Delta)) f(e_j(\Delta))\ \ge\ -s_kX_iX_j
       \qquad(\{i,j,k\}=\{0,1,2\}).
$$
The sum of the three oriented edge values on each triangle vanishes. Expanding its weighted square yields
$$
0\ \ge\ X^\top
\begin{pmatrix}1&-s_2&-s_1\\-s_2&1&-s_0\\-s_1&-s_0&1\end{pmatrix}X.
$$
The matrix has positive leading principal minors by (1). Consequently \(X=0\), the cocycle vanishes, and every finite cover of \(P\) has zero first real Betti number.

This applies in particular to \(W\simeq P\). Half-lives, half-dies gives \(H_1(\partial W;\mathbb Q)=0\), so every boundary component is a sphere. Filling those boundary spheres gives a closed orientable manifold \(Y\) with the same group. Every closed orientable irreducible 3-manifold with infinite group has a finite cover with positive first Betti number. For a reducible manifold, retract its group to any infinite prime factor and pull back a finite-index subgroup with positive first Betti number. An \(S^2\times S^1\) factor already maps onto \(\mathbb Z\). If all prime factors have finite groups and at least two are nontrivial, the kernel of the projection of their free product to their direct product is free, finite-index and nontrivial. Thus an infinite group in every case contradicts the vanishing proved on finite covers of \(P\). [Virtual positive Betti theorem, Theorem 7.1 and references](https://arxiv.org/html/2602.09454v1#S7)

## Exact certificates and enrichment on existing blocks

Strictness in (1) permits rational positive weights and rational upper bounds \(t_k>s_k\) satisfying the same inequality. For rational data, the test \(s_k<t_k\) is equivalent to positive definiteness of
$$
\begin{pmatrix}
t_kD_r&M_k-rc^\top/W_*\\
M_k^\top-cr^\top/W_*&t_kD_c
\end{pmatrix}.
$$
Indeed, conjugating by the inverse square roots of the degree matrices reduces the test to the singular-value bound. The leading principal minors of the displayed rational matrix suffice for exact verification. With equal correlations (1) becomes \(s_k<1/2\). If two correlations vanish, any connected third marginal passes since its centered norm is strictly smaller than one.

A certified complex may be enriched with arbitrarily many extra sites on its existing blocks. Whenever the enriched triple admits synchronized planar rotations, it has the same finite-group guarantee. Give the new sites sufficiently small positive weights and use continuity of the normalized matrices and of (1). More generally, this enrichment statement holds for any finite-group seed using all blocks, by the surjection on fundamental groups obtained by attaching the extra triangles to its existing 1-skeleton. Distinguishing and counting the enriched rotations still requires verifying synchronization and dividing out site renamings.
