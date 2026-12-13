# Finite sphere growth forces exponential rarity of symmetry

Let \(s_N\) count unlabelled, unoriented generalized triangulations of \(S^3\), either over all vertex counts or with one vertex throughout. If the exponential rate \(q=\lim s_N^{1/N}\) of the chosen class is finite, there exists \(c>0\) such that
\[
  \frac{\#\{T:|T|=N,\ |\operatorname{Aut}T|>1\}}{s_N}\le e^{-cN}
\]
for all sufficiently large \(N\). In particular its fully flagged count equals \(24Ns_N(1+O(e^{-cN}))\). Consequently \(s_{N+1}/s_N\to q\) whenever \(q\) is finite, by the successive-ratio theorem for the [all-vertex](unrestricted-sphere-ratios-from-pillows-and-stellar-centres.md) or the [one-vertex](sphere-growth-from-the-density-of-one-two-tetrahedron-ball.md) flagged census. The proof uses a five-tetrahedron ball which can be inserted in any physical face without changing the vertices. The [earlier rigidification](asymmetric-sphere-rigidification-at-logarithmic-cost.md) constructs an asymmetric output from an arbitrary input with logarithmic overhead. Here the conclusion concerns the proportion at the original size.

## A rigid triangular ball

Use the ball \(B\) of Regina isomorphism signature \(\texttt{fLLIcbdedeabaft}\). It has five tetrahedra and three vertices. Its two boundary triangles are embedded with the same three vertices. Its automorphism group is trivial. Its tetrahedron dual, with one additional edge joining the chambers at its two exits, is four-edge-connected. These properties are [checked directly from the face table](verify_rigid_sphere_ball_frame.py).

For an occurrence take a five-chamber subset whose induced table has two exterior facets and is isomorphic to \(B\). A copy is a whole equivalence class of the dual relation that two chambers cannot be separated by deleting at most two edges. Indeed the complement is connected and supplies a path between the two exits: any component must have at least two incident exits, because the full dual is connected and even. A cut separating two chambers of \(B\) therefore costs at least four, using that exterior path in place of the extra edge in the capped dual. The two actual exits separate \(B\) from the rest. This proves disjointness for arbitrary vertex counts.

A copy can be flattened by replacing it with a triangular seam, matching the three boundary names. Conversely, one can open any physical facet pairing and insert \(B\) there. This relative insertion preserves the manifold even if some exterior corners or edges are identified. Before restoring the quotient, attach the ball to the selected abstract tetrahedron along one parameter face. This union is a ball. Its boundary is the old tetrahedron boundary with the selected triangle replaced by the opposite boundary triangle of the inserted ball, carrying the same three rim names. The indicated PL boundary identification extends over the two parameter balls. Restoring every old gluing therefore preserves the quotient, including when the second bank is another facet of the same tetrahedron. The three distinct boundary vertices and absence of any interior vertex preserve the number of true vertices. [Parameter-face insertion proof](joining-any-number-of-spheres-at-a-tree-of-triangles.md)

## A positive fraction of these balls at finite exponential rate

Write \(a_N\) for the fully flagged count in the chosen class. Root flags propagate, hence \(s_N\le a_N\le24Ns_N\). Write \(b_N(\epsilon)\) for the flagged count having fewer than \(\epsilon N\) copies of \(B\). Choose any \(\ell\) different physical faces of such a rooted input to receive the ball, using one deterministic choice of boundary coordinates from the rooted table. The original root is retained. All \(2N\) physical faces are available.

The resulting sphere has at most \(\epsilon N+\ell\) copies at sizes \(N>5\). Any copy meeting a newly inserted ball coincides with it by disjointness. Any other copy consists of old chambers. If inserting the balls changed an internal pairing on those chambers, both exposed sides of that one pairing would be the two exits of the copy. Restoring the old pairings would make that five-chamber set a closed component of the connected input, contrary to \(N>5\). If no internal pairing was changed its old induced face table already gave a copy. In the inverse, selecting the planted copies and flattening them recovers the rooted input and its selected face set. In particular
\[
 b_N(\epsilon)\binom{2N}{\ell}
 \le a_{N+5\ell}\binom{\lfloor\epsilon N\rfloor+\ell}{\ell}.
\]

Take \(\ell=\lfloor\delta N\rfloor\). Put \(H(x)=-x\log x-(1-x)\log(1-x)\). For finite \(q\), the limsup of \(N^{-1}\log b_N(\epsilon)\) is at most
\[
 (1+5\delta)\log q+
 (\epsilon+\delta)H\!\left(\frac{\delta}{\epsilon+\delta}\right)
 -2H(\delta/2).
\]
Choose \(\delta>0\) small enough that \(2H(\delta/2)>5\delta\log q\), possible since \(H(x)/x\to\infty\). Then take \(\epsilon>0\) small enough that the displayed expression is strictly less than \(\log q\). The all-size growth limit gives exponentially small probability of fewer than \(\epsilon N\) copies, under either measure. [All-size growth of the unrestricted class](../sphere-growth-alternatives.md#amplifying-sparse-lower-bound-families-to-every-large-size) · [One-vertex growth](supermultiplicativity-and-a-renewal-inequality-for-all-child-sizes.md#the-same-rate-holds-at-all-sufficiently-large-sizes)

## Independent boundary frames break all automorphisms

In a triangulation with \(s\ge\epsilon N\) copies, replace all these disjoint balls by identical cones over their two-face boundary spheres and distinguish their interiors. Each such cone has two tetrahedra, one interior vertex and a boundary admitting all twelve permutations of the three names and two faces. Every boundary automorphism extends canonically by coning. Here each boundary and its twelve frames are taken on the cut-out parameter ball, before any identifications by surrounding chambers. The two faces induce the same permutation of the common three rim vertices, with an additional independent choice of whether to exchange the faces. Keep each neutral site distinguished as a two-chamber subset including its internal pairings and boundary facet occurrences, with the set of sites unordered. The neutralized triangulation is connected and has at most \(N\) tetrahedra, so its group of marked automorphisms \(\Gamma\) has order at most \(24N\).

Fix such a neutralized object arising from some input. At each of its \(s\) sites there are exactly twelve ways to reinstall \(B\) relative to the boundary, since \(B\) has trivial automorphism group. All \(12^s\) assignments yield objects of the original class, independently. The planted copies are recognizable. A further copy would be disjoint from them and its table on the outside chambers would have been present already before neutralization. Thus neutralizing gives back exactly the same marked object, and the isomorphism classes in its fibre are the orbits of \(\Gamma\) on these assignments. The automorphism group of an assignment is its stabilizer: a symmetry extends over the neutral cones, and an automorphism over the identity is trivial by rigidity and propagation. This argument also allows two marked sites to meet along a facet or along lower-dimensional cells.

If \(g\in\Gamma\) fixes an assignment and preserves any one site setwise, its lift restricts to an automorphism of \(B\) there. This fixes a complete tetrahedron flag and hence the whole reconstructed triangulation. Therefore a nonidentity \(g\) contributing symmetry acts without fixed points on the sites. Its site permutation has at most \(s/2\) cycles. Once a boundary frame on one representative in each cycle has been chosen, equivariance prescribes all the others. At most \(12^{s/2}\) assignments can be fixed by this \(g\). Thus the fraction of labelled assignments producing symmetry is at most \(24N\,12^{-s/2}\). The fraction of unlabelled orbits can be larger by at most another factor \(24N\). This bound holds separately for every neutralized object. Summing and adding the exponentially rare low-occurrence class proves the theorem.
