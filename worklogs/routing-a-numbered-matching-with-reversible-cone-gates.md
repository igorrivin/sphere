# Routing a numbered matching with reversible cone gates

A completed sequence of embedded strip operations on the socket stock below yields a triangulation of the three-sphere from which a finite decoration recovers the entire matching. The order of operations can depend on the matching. If the selected paths use a total of $L$ bridges for $m$ matches, the final size is exactly
$$
                       1477m+294+4L .
$$
Keeping the two cone fillings on a long strip makes its two terminal tetrahedra identifiable even after other paths pass through the strip. The price is four tetrahedra per bridge. [Forward construction](verify_coned_socket_history.py) · [Inverse proof](unordered-recovery-of-coned-socket-writes.md) · [Independent facet-table decoder](verify_unordered_cone_decoder.py)

## Two numbered banks in a sphere

Prepare the $2m$ cyclically ordered slots of a $(1,2m)$ sphere book. Use its last $m$ slots as the sources. At each of its first $m$ slots attach a fresh $(1,2)$ receiver along the two-triangle disk $OxW\cup OWG_i$, identifying the material tip at that guard slot with the tip on one side of the receiver ear. The two slit spheres are balls and their union along the doubled disk is a sphere. Subdivide the private degree-seven socket edge at $u_i$. The guard has $288(1+2m)+6$ tetrahedra and each prepared satellite adds $870+7$. Thus the initial cost is $1453m+294$. The independent true edge $g$ of the guard orders the $2m$ slots, with one corner occurrence per slot marked in its edge link. The socket table specifies the signs for the two-face attaching disk and which of the two sides is registered. [Template and bank choices](verify_guard_binding_forest.py) · [Guard register](unequal-cyclic-sphere-books-and-a-numbered-guard.md)

## Charging each operation

Use the two fresh $OxW$ terminal triangles. On a common $xW$ rail, their two $OW$ edges can be joined by a path of bridges. One bridge uses two distinct triangles $OWP$ that share both true radial edges $OP,WP$. Its two remaining $OW$ edges are distinct. Any number of triangles with these same radii give transitions between every pair of their distinct $OW$ edges. The implementation takes centres from spent target registrations and all current images of old cone apex corners. A candidate path must give an embedded disk with the two private $Ox$ edges as boundary. In particular, a repeated interior vertex at different places of the abstract disk would disqualify it. Feasibility includes the three local resets at the fresh target. The stated cost and inverse apply to every such history.

For a path of length $\ell$, slit the $2\ell+2$ triangle disk. On each bank add the cone on the sphere consisting of the old disk and a standard two-triangle closing disk. Pair the two bases of the closing disk on that bank. The construction is the disk fold through a ball, with both cone triangulations retained. It adds $4\ell+8$ tetrahedra. Run the outer $Ou_iW$ reflection, the $u_iWZ_i$ bigon fold, and the $xWZ_i$ bigon fold of the target. Their costs are $0,8,8$. The faces used by the resets differ from every end face and every bridge face. All four fillings preserve the sphere. The two copies of each path $OW$ edge give radial triangles with the new apex on their respective shores, so later jobs may use several different exits at a single new apex. [Disk fold with its two cones](merging-the-two-pole-edges-across-an-embedded-bigon.md) · [Local restorations](two-writes-in-a-cyclic-receiver.md)

The inverse colours the original ear halves and the gate cone tetrahedra, distinguishes their cap bases, and marks the numerical edge and its slot occurrences. It can peel a pair of cones as soon as their lateral gluings are intact. Gluings touching a later base wait until the corresponding cut has been healed. Opposite-shore base pairs subdivide paths of facet occurrences, so removing complete pairs in different orders composes the same corner permutations. After the cones are removed, the remaining face pairings recover the numerical target of each stored pair of ear halves. This uses boundedly many colours per tetrahedron and a rooted oriented edge, for at most $e^{O(N)}$ decorations on a size-$N$ table.

## The counting requirement

If $H_m$ different matchings have feasible schedules with $L\le L_m$, put $B_m=1477m+294+4L_m$. Then
\[
                \log\sum_{n\le B_m} S_n \;\ge\; \log H_m-O(B_m).
\]
In particular, a stock with $\log H_m\ge c m\log m$ and $L_m=o(m\log m)$ would give unbounded exponential bases along a subsequence. Achieving $L_m=O(m\log m / \log^*m)$ for every sufficiently large $m$ on such a stock would give the iterated-log gain at every sufficiently large exact tetrahedron count by the existing padding argument. These criteria apply to an extension that preserves the inverse and size accounting. The single-pole geometry of the present family imposes an additional restriction discussed in the inverse note. [Exact-size padding](integrating-the-ranks-of-short-receiver-contacts.md) · [Projection to the pole link](unordered-recovery-of-coned-socket-writes.md)

For the matching $(1,4,0,6,3,7,2,5)$ in increasing source order, the native paths have lengths $(0,1,0,3,1,4,1,3)$. A shared pair of radii has five distinct exits before one of the final writes. The final sphere has 12,162 tetrahedra and is independently recognised after simplification. For $(2,7,1,5,0,4,6,3)$, using source order $(6,1,3,7,4,2,0,5)$, two greedy inverse priorities recover the same matching. Both inverse orders differ from the reversed input schedule. The decoder receives the final table, clock and finite marks. [Run the geometric check](verify_coned_socket_history.py) · [Run both inverse priorities](verify_unordered_cone_decoder.py)
