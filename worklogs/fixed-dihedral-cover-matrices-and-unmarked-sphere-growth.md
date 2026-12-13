# Testing the unrestricted sphere rate on the fixed branch links

Let \(F_t(D,T)\) count the distinct absolute linking matrices in the [fixed-target one-leaf family](sphere-cover-growth-rates-over-fixed-dihedral-braids.md) at degree \(D\) that occur on a union of disjoint edge circles in some triangulated \(S^3\) with at most \(T\) tetrahedra. Forget the ordering of the circles. The edge link may have a different isotopy type from the ramification link giving the same matrix. One may require every individual edge circle to be unknotted. Write \(S_n\) for the unrestricted unlabelled generalized sphere count.

For one absolute \(C\),
\[
 \limsup_n S_n^{1/n}=\infty
 \quad\Longleftrightarrow\quad
 \sup_{t\ge1}\liminf_{D\to\infty} F_t(D,CD)^{1/D}=\infty .
\]
For each fixed \(t\) the matrices on the right come from one specified branch link at every degree. Their full supply has the explicit per-degree rate \(\lambda_t\sim t/(4\log t)\). The full supply admits native ramification links in \(O(D\log(2+t))\) tetrahedra with an absolute constant. Thus a uniform sublogarithmic tetrahedron cost per sheet on stocks retaining a fixed positive fraction of \(\log\lambda_t\) per sheet would already force superexponential sphere growth. An unbounded but slower rate on the right at linear cost also suffices.

## Cost for the full stock

Use the annular access construction for the [original calibrated covers](dihedral-rotations-join-arbitrary-reflection-pairs-in-sphere-covers.md#where-the-remaining-volume-is-spent). A test at phase \(i\le t<m\) translates each active central access by \(i\) of the \(m\) angular slots. Halve the annular ring circumferences for just \(\lceil\log_2(t+1)\rceil\) levels, stopping earlier if the circumference becomes constant. Use the reverse rings towards the other boundary. The whole chart has \(O(m)\) triangles. Follow a constant angle down each funnel, and do the angular interpolation in the waist. There the displacement meets \(O(1)\) triangles since the circumference is \(O(1+m/(t+1))\). Two accesses that are needed at the same time have ordered lifts at both ends; linear interpolation preserves their order. The strips for one local rotation have total length \(O(\log(2+t))\).

Each outer central patch has at most \(t+1\) test arms. Its ordered halving chart has size linear in the arm count plus one, and a single route to its frontier costs \(O(\log(2+t))\). At a phase the rotating three-sheet disks are disjoint, so their full twists can be made successively. The disk with one mark in each inactive component contributes the trivial class relative to that mark and boundary. There are \(O(D)\) rotations total, including calibrations. The sparse triangular prism construction referenced above charges only the traversed supports and their bounded stars at each time, plus the initial and final charts. It gives the asserted native bound.

## From an arbitrary sphere to the matrix of this family

Represent an \(n\)-tetrahedron sphere by its [injective permutation on \(k=29n+1\) positions](free-permutation-tangles-with-three-crossings-per-strand.md). It comes with a ball of at most \(C_0 n\) tetrahedra and disjoint strands connecting two ordered banks in that permutation. Fix \(t=2k\). Use the path numbering of the one-leaf proof. In the cycle of \(C=AB\), starting at vertex zero, the odd vertices occur in increasing order, followed by the positive even vertices in decreasing order. In particular
\[
 C^{j-\ell}(2j)=2\ell\qquad(0\le\ell<j<h).
\]
Thus one incidence between outside slot \(2\ell\) and inside strip \(j\) has phase \(j-\ell\). It is legal whenever this difference is between one and \(t\).

Reserve strips \(0,\ldots,t+3\). Use the required incidence \((u,j)=(0,0)\) at phase zero. For each \(1\le i\le t\), put a fixed incidence at strip \(j=t\) with outside slot \(2(t-i)\). These keep every free phase nonempty. For padding allow three more incidences, using strips \(j=t+1,t+2,t+3\) with \(\ell=j-1\), all at phase one. For \(p\) independent input spheres, allocate \(2k\) consecutive further strip indices to each permutation. In a block starting at index \(a\), use \(\ell\in[a,a+k)\) and \(j\in[a+k,a+2k)\). For each input rank \(x\in[0,k)\) connect \(\ell=a+x\) to \(j=a+k+\pi(x)\). Every difference belongs to \([1,2k-1]\). Even when many incidences have equal phase they belong to different strips, as required. The resulting matrix recovers all the ordered input permutations by the one-leaf inverse.

With \(h=t+4+2kp\) and no padding, the degree is
\[
 D=4h+2+1+t+kp=5t+19+9kp.
\]
For any larger degree take \(p=\lfloor (D-5t-19)/(9k)\rfloor\). Write the remainder as \(4d+e\), \(0\le e\le3\), and add \(d\) unused strips at the end and the first \(e\) padding incidences. This realizes the desired degree exactly.

## Realizing every entry at linear cost in the input

Build the weighted incidence graph first. Along the path it has triangles \(Z_v,P_v,Z_{v+1}\) with all three edges of weight two. An incidence has its own vertex and a length-two path to its slot and strip vertices, with edge weights six and one respectively. The calibration chains of the different blocks concatenate without any change of bank order. For each block place its supplied tangle in a ball. On the boundary draw the triangle chain in a strip along the two bank intervals in succession, exposing the chosen \(Z_{2\ell}\) on the first interval and the chosen \(P_{2j}\) on the second. A disk chart at either bank can be turned over in the boundary sphere to arrange the direction in which its diameter is traversed: the two ordered diameters are disjoint intervals, and an embedded arc on a sphere can follow both in either prescribed direction. Concretely, join their chosen ends by an arc in the annular complement of the two bank disks, and use its regular neighbourhood. Only the two unmarked complementary disk sides must be chosen.

The bank boundary can be replaced by this prescribed planar chart at linear cost. Match each original marked bank diameter (and its two subdisks) by a disk-prism collar with matched boundary intervals. Outside the two bank disks the boundary is an annulus without other marks. Cut it along a simple spanning edge path in the old chart, matching a spanning arc in the new chart, and compare the two resulting disks by a prism. Its side on the cut is paired back to itself. With a freely selected seam there is no prescribed annular twist to pay for. Across both collars retain the short endpoint traces of the strands. Subdivide each tangle strand once to supply its incidence vertex. In the reserved block the extra connections to strip \(t\) are one planar fan with distinct ordered ends. The three padding connections have bounded span and admit fixed-size patches. Make the chain connections between successive block balls along unmarked ports. Equivalently, boundary-connect-sum the balls end to end and close the remaining boundary sphere with a cone. All new planar chains and collars have size linear in the sum of the input ball sizes, \(h\), and the number of incidences. This embeds the entire weighted graph as subdivided edges in a sphere of \(O(D)\) tetrahedra, uniformly in \(p,k,t\).

Here is a direct conversion of that spatial graph to its linking matrix. At each vertex take the boundary of a thin ribbon disk around its star, truncating each branch inside a small ball at the midpoint of the corresponding incident edge. The disks for different vertices are disjoint and use linear total volume in the graph mesh: remove small disjoint disks around the incident directions in the vertex-link sphere. Join their boundaries by a tree in the remaining triangulated surface, using a dual spanning tree and one terminal arc to each boundary circle, then prune unused branches. Thicken this tree to a patch and continue through the terminal disks by narrow strips along the distinct edge tubes. The summed sizes of the vertex links are linear in the three-dimensional mesh. In each midpoint ball put a tip of each of the two ribbons side by side. A smaller ball there contains a single short boundary interval of each tip and no return strands. Replace those two intervals by a pure two-strand braid with the prescribed number of full twists and the sign matching the chosen orientations. Each twist contributes one to the linking of that pair. No other component enters this ball. The initial unlink has zero pairwise linking; summing the independent changes gives exactly the prescribed matrix. Each individual circle stays an unknot since, on deleting the other strand, its altered interval is isotopic to the original interval relative to the ball boundary. All weights are bounded by six. The vertex patches, tubes and two-strand replacements use a constant times the supplied mesh size, including at the one high-degree fan vertex. This construction realizes the numbers and the unknot condition at the claimed cost.

It follows with an absolute \(C\) that
\[
 F_{2k}(D,CD)\ \ge\ S_n^{\lfloor(D-10k-19)/(9k)\rfloor}
\]
for all sufficiently large \(D\). Hence the liminf in degree is at least \(S_n^{1/(9k)}\). Taking unbounded input rates proves the forward direction. Conversely, specifying the union of the edge circles on a \(v\)-tetrahedron triangulation takes at most \(2^{6v}\) choices. Its connected components and their absolute linking matrix are then determined. Thus \(F_t(D,T)\le\sum_{v\le T}2^{6v}S_v\) independently of the target. Any finite exponential sphere bound gives a uniform finite degree rate on the right at linear volume.

## A lower bound on the cost of a typical diagonal matrix

For the common-profile diagonal family put \(q=\lfloor\log m\rfloor\) as in the rate calculation. Let \(T(M)\) be the fewest tetrahedra in any sphere carrying an edge link with matrix \(M\), even allowing arbitrary knot types. Sample a matrix uniformly from this family. The [unrestricted upper coefficient](surviving-candidates-in-the-directed-polygon-bound.md) \(\gamma=0.2850136650\ldots\) and the counting inequality above imply, for every fixed \(0<c<1/\gamma\),
\[
 \Pr[T(M)\le cD]\le
 \exp\big(-(1-c\gamma)D\log D+O_c(D\log\log D)\big).
\]
Indeed the number of possible readings on all spheres up to size \(cD\) has log at most \(c\gamma D\log D+O_c(D\log\log D)\), whereas the log supply is \(D\log D-2D\log\log D+O(D)\). This is an unconditional restriction on the cost of realizing the matrix, even with freedom to change its link representative. If the unrestricted sphere rate is finite, the same argument at each fixed target with \(a_t(D)\sim c_t\lambda_t^D\) forces a typical cost of order \(D\log t\) for large \(t\): the supply of matrices below \(cD\log t\) is an exponentially small fraction for a sufficiently small absolute \(c>0\) depending on the finite sphere rate, and the explicit mesh supplies the matching upper order.
