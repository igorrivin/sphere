# One polynomial-size linking number per vertex reads every branch assignment

Let a tree on \(m+1\) sheets have maximum valence at most a fixed \(D\ge2\). Assign its edges bijectively to the \(m\) components of a split unlink. The meridian of each component exchanges the endpoints of its assigned edge. There is **one marked base of \(O_D(m)\) tetrahedra and one probe knot**, independent of the tree and assignment, with the following properties.

* The branched cover is \(S^3\) and the whole inverse image of the probe is one knot.
* With one receiver circle per sheet vertex, the **unordered multiset** of its absolute linking numbers with the probe recovers the edge-labelled tree up to isomorphism. All entries are \(O_D(m^D)\).
* For a path on \(m+1\) sheets this gives all \(m!/2\) readings for \(m\ge2\), with entries \(O(m^2)\). Any scalar-multiset encoding of that many paths on \(m+1\) receivers needs entries of order at least \(m^2\).

The linear bound is for the base. Lifting that mesh gives an \(O_D(m^2)\) sphere mesh. Realizing the readings at \(o(m\log m)\) retained tetrahedra on a family whose logarithmic count is \(\Omega(m\log m)\) would give the requested superexponential sphere bound. The new input here is a uniform **polynomial** register, including all orders of the path edges. It replaces the [earlier powers of two](one-probe-knot-for-tree-branched-sphere-covers.md).

## Integer weights and their inverse

Take a prime \(p>\max(m,D)\) of order \(O_D(m+1)\), put \(B=1+D(p-1)\), and choose an even integer \(Q>D\) depending only on \(D\). Use edge names \(i=0,\ldots,m-1\). With residues in \(\{0,\ldots,p-1\}\), put

\[
 r_0(i)=1,\qquad r_k(i)=i^k\bmod p,\qquad
 w_i=\sum_{j=1}^{D} B^{j-1}r_j(i).
\]

Assign weight \(1+Qw_i\) to branch \(i\). The sum at vertex \(v\) gives its degree modulo \(Q\), hence exactly. Subtract this degree and divide by \(Q\). Its base-\(B\) digits give the sums of the residues at the incident edge names, without carries. Reducing the digits modulo \(p\) gives the first \(D\) power sums. Newton's identities determine the monic polynomial of degree \(\deg v\) with those incident names as roots in \(\mathbb F_p\), since \(1,\ldots,D\) are invertible. The names are distinct residues. Joining the two occurrences of each name recovers its edge, including the edge named zero. The case of a single edge has the evident two identical receivers. All weights are nonnegative.

For a path, the only ambiguity in the edge order is reversal. If \(m+1\) anonymous absolute integers lie between zero and \(H\), there are at most \(\binom{H+m+1}{m+1}\) readings. Combining \(m!/2\) with \(\binom nk\le(en/k)^k\) and Stirling gives \(\liminf H/m^2\ge e^{-2}\). In particular quadratic range is sharp in order.

More generally \(m^D\) is necessary in the worst case for any additive single-probe readout with fixed branch weights and one anonymous receiver per vertex. Choose a tree whose degrees are all 1 or \(D\), with \(I\) internal vertices, so \(m=(D-1)I+1\). Such trees have arbitrarily large \(I\), by expanding leaves. Even when leaf and internal readings can be distinguished, the leaf multiset is supplied by a subset of the \(m\) fixed edge weights, giving at most \(2^m\) possibilities. There are at most \(\binom{H+I}{I}\) possibilities for the internal readings. There are \(m!/|\operatorname{im}(\operatorname{Aut}T\to S_m)|\) edge assignments up to isomorphism, and the automorphism group has size at most \((m+1)(D!)^{m+1}\) by rooting and successively specifying neighbour permutations. Thus \(\log\binom{H+I}{I}\ge m\log m-O_D(m)\), giving \(H=\Omega_D(m^D)\) along this family. This sharpness statement uses the fixed additive branch weights in the readout.

## A finite set of handlebody operations produces all the weights

We give the construction because a separate binary tag for each residue could use \(O(m\log m)\) cells already downstairs. Form a column \(x(i)\) with a block for each \(1\le j\le D\). Block \(j\) consists of \(B^{j-1}r_k(i)\) for \(0\le k\le j\), and the additional coordinate \(B^{j-1}p\). A fixed row \(b\) picks the entry \(k=j\) from each block and sums them. Thus \(b x(i)=w_i\).

There are integer matrices \(A_i\) from a finite set depending only on \(D\) with \(x(i+1)=A_i x(i)\). Preserve each constant coordinate. For increasing the argument of the \(k\)-th power use

\[
 r_k(i+1)=\sum_{u=0}^{k}\binom{k}{u}r_u(i)-c_{ik}p,\qquad
 0\le c_{ik}\le 2^k.
\]

Multiplication by \(B^{j-1}\) uses precisely the coordinates already in that block. The potentially large integer \(p\) is part of the starting column, so every coefficient in a transition is bounded independently of \(m\).

Here is the geometric operation with a rank-\(h\) handlebody, where \(h\) is the dimension of the column. Give the incoming handlebody a based rose of core loops \(X_1,\ldots,X_h\) and a small ball at its vertex. Put a new unknot with meridian \(z\) in a clean side ball there. In the complement of the unknot, take a new based rose whose \(j\)-th loop follows

\[
 X_1^{A_{1j}}\cdots X_h^{A_{hj}}z^{Qb_j}.
\]

With its vertex and incident initial arcs prescribed, each edge path can be perturbed to an embedded graph in the three-dimensional interior. The loops only meet at the prescribed vertex. Take a small regular neighbourhood as the outgoing handlebody, disjoint from the new unknot. Put its vertex ball inside the preceding vertex ball and outside the new unknot's side ball. The access to \(z\) is based there. The old core loops for the displayed formula can be taken outside the side ball, which is disjoint from all earlier branch disks. The new branch disk may meet the outgoing handles away from their vertex ball. Every later branch disk lies inside that vertex ball, so the branch disks are disjoint. This is a split unlink.

For precision on size, for each allowed matrix make this construction once in an abstract parametrized handlebody. Triangulate the region between the two handlebody boundaries, retaining the unknot. Reserve a socket by each rose vertex on its handlebody frontier and a short access arc through the region between the sockets, with a spur to the new branch rim. These arcs can be chosen away from the finite graph before thickening it, using a common short access in the vertex ball. They can meet the rim from the side away from the interior of its spanning disk. The sockets can be taken on the boundary of the vertex balls away from the handle feet. Thus the access and the next station can be placed inside the successive vertex regions away from earlier disks. Prescribe a common boundary chart in rose coordinates at each end, using fixed PL collars to extend it. There are only finitely many blocks, so the cost per occurrence is bounded in terms of \(D\). The large multiplicities of a much later loop through the old spanning disks are intersection numbers, with no requirement to keep the interiors of those disks in the mesh.

Install the branch blocks with names in the decreasing order \(m-1,\ldots,0\). At the block with name \(i\) use \(A_i\) with arbitrary old-core part at \(i=m-1\). For each old branch the row of linking numbers with the current rose is multiplied on the right by the new matrix. For the new branch the row is \(Qb\). Its old-core contribution vanishes in its side ball. Consequently a final word with abelianization column \(x(0)\) has linking with branch \(i\) equal to

\[
 Qb A_{i-1}\cdots A_0 x(0)=Qw_i,
\]

with the empty product for \(i=0\). Under every transposition assignment all current rose loops have identity monodromy throughout. Begin with an unknotted handlebody before installing the branch components. At a new station removing the clean side ball does not change the fundamental group of the preceding exterior. Putting the unknot into that ball adjoins a free meridian by van Kampen. The old based words lie in the old factor and each \(z^{Qb_j}\) acts trivially since \(Q\) is even. Basepoint paths use the common access. The based word can be represented on the outside of the next reserved vertex ball with a basepoint on its frontier, leaving this calculation valid after installing the later components. This gives the claim by induction and applies to the final word.

The column \(x(0)\) has a fixed number of nonnegative entries of \(O_D(\log(m+1))\) bits each. To install it cheaply, adjoin a small nullhomotopic accumulator loop \(Z\) keeping all old core loops. Read the binary columns of \(x(0)\) most significant first. At one unbranched station keep the \(X_j\) and replace \(Z\) by \(Z^2\prod_j X_j^{\epsilon_j}\), where the \(\epsilon_j\) are that column's bits. Again take a regular neighbourhood of a perturbed rose and use the same marked boundary convention. These are finitely many templates. The final embedded \(Z\) has the specified abelianization and identity monodromy. Close the innermost handlebody with its actual standard core chart and retain \(Z\).

## One connected lift and the sheet readout

Along the common access band-sum one positively oriented meridian of every branch rim to a single loop \(U\). The joining bands lie off the branch disks. Its based word visits the \(m\) meridians once each in an access order. Every product of the edges of a tree as transpositions, each used once, is a full cycle. Indeed after any prefix there is one permutation cycle per component of the prefix forest, and the next transposition merges two components. Band-sum \(U\) to the final \(Z\) by the access near its terminal socket. The resulting probe \(P\) has full-cycle monodromy and linking \(1+Qw_i\) with branch \(i\). The probe, rims and access use \(O_D(m)\) cells. A second bank of the access, if required for the sheet tree, can be kept on the other side of the same access tube.

To install the whole based access star at linear cost, use a second narrow trunk beside the probe access. Its closed neighbourhood is a ball disjoint from all branch rims and the probe. At every station a short spur runs from a separate frontier vertex to the rim. Give the frontier its \(O_D(m)\) mesh and cone it to one interior vertex after the templates have been assembled. The \(m\) cone edges to spur feet now give a single based star. Its rays are homotopic to their original accesses within the branch-free ball. The station separators inside that auxiliary ball can be discarded. Lifting the entire chart therefore costs \(O_D((m+1)m)\).

The double of the ball obtained from the tree-branched page times an interval gives \(S^3\). Each ramified axis maps with longitudinal degree one to its branch rim. Pullback of the meridional cohomology class of \(P\) therefore gives \(\operatorname{lk}(\widetilde P,R_i)=1+Qw_i\) for the ramified axis \(R_i\). The tree-edge lifts of the access meet the active axes. Band-summing one parallel copy per incident axis at each sheet vertex gives its receiver, with exactly the required sum. The sheet and receiver construction, including the orientations and the two local ports on each axis, is detailed in the [tree-cover proof](one-probe-knot-for-tree-branched-sphere-covers.md#reading-the-assignment-upstairs).

The [arithmetic verifier](verify_modular_moment_branch_readings.py) checks the bounded carry matrices, reconstruction from vertex residues, and recovery of the full set of path assignments up to reversal.
