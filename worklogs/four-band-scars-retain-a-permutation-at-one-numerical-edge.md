# A three-band compression disk prints two source addresses on one bank

For every permutation \(\rho\) of \(k\) symbols, a compact triangulation of \(\Sigma_k\times I\) of size \(O(k)\) has one numerical edge and \(k\) disjoint marked paths. The two ends of each path occur around that edge. With the indicated root, orientation and finite colours, their pairings determine \(\rho\). Each pair is joined inside a private disk on **one** bank of a compression. The remaining topology has a description by \(k\) annuli. Each printed path crosses its own annulus from one boundary circle to the other.

## The four-band packets

Set \(n=4k+1\). Let the positive and negative faces of the [two-order residual surface](a-cheap-theta-cut-system-on-factorial-residual-products.md) have the following cyclic orders of band names. A guard \(r\) precedes all packets in both lists.
\[
 A=(r,\ (0_i,1_i,2_i,3_i)_{i=0}^{k-1}),\qquad
 B=(r,\ (0_i,3_i,1_i,2_i)_{i\ \mathrm{in}\ \rho}).
\]
At the ribbon vertex the successive darts after \(e_z\) and \(o_z\) are \(o_{B(z)}\) and \(e_{A(z)}\), respectively. The position \(t(z)\) of a positive dart is its index starting from \(r\) in
\[
 AB=(r,\ (1_i,3_i,2_i)_{i\ \mathrm{in}\ \rho},\ 0_0,\ldots,0_{k-1}).
\]
Indeed, \(1_i\) goes to \(3_i\) and then \(2_i\), which advances to the next packet of \(B\). The \(0_i\) advance in the order of \(A\). The guard joins the two runs. In particular there is one vertex, two faces and genus \(2k\). Take \(\lambda=B^{-1}\) in the coordinates \(t\). Both \(\lambda\) and \(s\lambda=A\) are cycles, so the [disjoint torus-pocket construction](a-factorial-matching-in-disjoint-torus-pockets.md) supplies this product with one path from every source position to its original donor occurrence.

Two details of that construction locate the path terminals. The native source label of band \(z\) is \(j=n-1-t(z)\). Immediately after the negative side of its old \(c_j\) in the donor face come the sides of \(a_j,b_j\), hence this donor gap carries exactly the endpoint of source strand \(j\). In the source face *all* marked \(a_j\) lie in order in the one gap immediately before the guard. This follows directly from the original vertex row: after a positive \(c_j\) the face exits the tail through the next negative \(b\) slot, except at the tail wrap, when it first traverses \(a_0,\ldots,a_{n-1}\). That wrap is the return to coordinate zero. The [verifier](verify_four_band_source_cuts.py) follows the original faces and checks these incidences.

## Printing both ends on the same scar

For each packet smooth the positive word \(w_i=1_i\,3_i\,0_i\). Connect the incoming and outgoing ends at the three adjacent slot pairs. Two connections cut off the donor gaps following \(0_i\) and \(3_i\), since \(B(0_i)=3_i\) and \(B(3_i)=1_i\). The third cuts off the source gap after \(0_i\), since \(A(0_i)=1_i\). The latter gap precedes \(1_i\), so it misses all the source entrances. The two donor corners are on the same side of the oriented curve: both follow the negative face in reverse while traversing the oriented bands. The curves for distinct packets are disjoint. They use disjoint bands and small corner arcs.

Cut through the product on the vertical annuli \(w_i\times I\) and cap each resulting vertical boundary annulus by \(D^2\times I\). Place the short turns in a collar of the vertex disk boundary. The old arcs avoid the residual band rectangles and can be kept off this collar except for their terminal segments. This follows by collars in the disjoint pocket construction, with one segment for each specified arrival through a gap. Thus the two selected strands each have exactly one intersection, through their respective donor corner. They approach from the large side of that corner. Their source stubs terminate on the **same exposed annulus**, on the bank away from the two small donor corners. Join those tips by an arc in the associated cap. It is private to the packet and avoids all other retained strands. Only the source stubs and this joining arc are needed. The source numerical edge in its facial prism and its original complete rotation survive.

The two source positions printed by this cap are
\[
  n-1-t(0_i)=k-1-i,\qquad
  n-1-t(3_i)=4k-2-3\rho^{-1}(i).
\]
Consequently the low run encodes the natural index and the sparse high run encodes its position in \(\rho\). All pairs are disjoint. The products and their middle matching can be triangulated with all vertical annuli and these cap arcs at \(O(k)\) total cost. The retained matching runs through the old compact vertex region. The annuli use only the band prisms and a narrow collar of the slot boundary, with bounded length and a bounded number of marked intersections per packet. Refining these disjoint regions and coning their individual caps has linear cost. The numerical reader can designate the retained paths by finite colours. Forgetting them costs at most \(\exp(O(k))\) decorations at this size. The verifier checks every permutation through seven packets.

## The remaining annuli

Outside the two seam transitions of the guard, each packet occupies two windows of the vertex rotation. Take both windows for packet \(i\) as
\[
 (e_{0_i},o_{3_i}),\qquad(o_{0_i},e_{1_i},o_{2_i},e_{3_i},o_{1_i},e_{2_i}).
\]
The positive track displayed above gives these windows also for the end packets, with the guard darts occupying the intervening gaps. Take a small disk at each window including its band feet. Their remaining attaching intervals face the central vertex disk. With the four bands these two disks form a connected orientable surface \(F_i\) of Euler characteristic \(-2\). Closing the two window rotations locally gives two boundary walks, one on the positive darts and one on the negative darts. Thus \(F_i\) has genus one and two boundary circles. The first window's attaching interval lies on the positive walk, the second's on the negative walk. These subsurfaces for distinct packets are disjoint.

The graph of the two disks and four bands computes first homology of \(F_i\). Both boundary circles carry the same primitive class up to sign, using all four bands. The class of \(w_i\) uses three of them. A separating simple closed curve has class in the span of the boundary classes, so \(w_i\) is nonseparating in \(F_i\). Compressing it leaves an annulus with the same two old boundary circles. This lowers the whole genus by one per packet and gives the product stated above. Its two window intervals still lie on opposite boundary circles. The printed path enters from the central vertex region at the two distinct windows and joins them across the private scar. Its portion in the annulus product projects to a spanning path. A core circle times \(I\) therefore has algebraic intersection of magnitude one with that portion, whereas the paths of other packets miss the annulus. A further cut on all these cores would cut the new pairings. The one-edge construction here gives a surface product; closing it as a sphere with the same readout is a further condition.
