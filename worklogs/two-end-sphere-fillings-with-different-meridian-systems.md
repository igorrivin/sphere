# A two-end sphere filling with different systems of meridians

The two end decompositions of a compact triangulated product $X=\Sigma_g\times I$ may be different. This gives a second sphere certificate for a product with a readable matching. It uses ordinary normal generation in a free group.

On each end choose a decomposition into two $(g+1)$-holed spheres and their $g+1$ connecting annuli. Separately at each end, number the annuli and attach a planar product from the first punctured sphere to the second, inducing a permutation of the holes. Partition its cycles into those to be filled with the puncture slope and those to be filled with a transverse slope. Require every transverse cycle to be a fixed point, with at least one such reference point at each end. Fixed points may also receive the puncture slope. A transverse slope crosses a puncture circle once. All gluings produce an orientable manifold.

Identify both end surface groups with $\Pi=\pi_1(\Sigma_g)$ using the given product. Write $\delta_{\epsilon,i}$ for the puncture circle at annulus $i$ on end $\epsilon$, with base path and orientation immaterial for its normal closure. On each end choose basepoints on its two planar pieces. Let $a_{\epsilon,i}$ cross annulus $i$ from the first basepoint to the second, using paths on those pieces. Write $0_\epsilon$ for the reference fixed point.

**Criterion.** Suppose there is a quotient $\Pi\to F_g$, for example that defined by a handlebody bounded by $\Sigma_g$, with the following properties.

1. Every $\delta_{\epsilon,i}$ dies in this quotient.
2. The puncture circles in the cycles assigned the puncture slope, from the two ends together, normally generate its kernel in $\Pi$.
3. The images of $a_{\epsilon,i}a_{\epsilon,0_\epsilon}^{-1}$ over all transversely filled fixed points at both ends normally generate $F_g$.

Then the closed result is $S^3$. The two sets of puncture circles need not agree. The hypotheses are about the actual surface and free groups, with the stated choices of basepoint, up to the corresponding changes of paths and conjugacy.

## Why the distinguished relations suffice

Before filling the tori, attaching a planar product on an end has two connected attaching surfaces. Van Kampen adds one path $t_\epsilon$ going through the product and relations matching the images of its two planar fundamental groups after transport by $t_\epsilon$. There are no other new generators, since each attaching surface maps isomorphically into the planar product. Common base paths into $X$ give the corresponding usual stable-letter presentation.

The puncture-slope fillings kill the meridians of all their constituent annuli. Around each cycle they are conjugate up to inverse along old and new annuli. By condition 2 these relations kill the entire specified kernel. In the quotient by that kernel all the puncture circles vanish by condition 1. They generate the planar groups, so the planar gluing relations now impose no conditions. In particular it suffices to impose the remaining relations on $F_g$ and the two letters $t_\epsilon$.

On a transverse fixed-point torus, travel across its old annulus and back through the new product annulus. The resulting loop is its transverse slope up to a power of its puncture. In this quotient the end paths on the planar pieces are immaterial. Filling therefore identifies $a_{\epsilon,i}$ with $t_\epsilon$ as paths between its two basepoints. The reference fixed point eliminates that end's new letter. The other transverse fillings kill the fixed-point differences in condition 3. The resulting group is trivial, so the closed orientable three-manifold is $S^3$.

As a geometric check, in a torus filled with the puncture slope each individual old annulus core bounds its own meridian disk; these parallel disks can all be chosen disjoint in that torus. Cutting it on the disks gives balls, one at each intervening new annulus, providing caps for the corresponding holes of the planar product.

## A sufficient division of the free generators

Suppose $g=2r$ and the handlebody quotient has a free basis $v_{A_i},v_{B_i}$. It suffices if the active puncture circles on one end represent the old $A$ meridians and those on the other represent the old $B$ meridians, up to conjugacy and inversion, while every remaining puncture circle bounds a disk in the old handlebody. The old meridians together normally generate the kernel. If the transverse differences on the first end give the $v_{B_i}$, and those on the other give the $v_{A_i}$, condition 3 follows. This works with arbitrary permutations on the active sites of both ends. In particular individual meridians which occur only at transversely filled sites can move under a handle slide.

Once the supplied planar products have total size $L$, all puncture and transverse fillings together cost $O(|X|+L)$ tetrahedra by the [annulus construction](exchanging-a-heegaard-theta-spine-with-two-punctured-spheres.md). A use for sphere enumeration requires these group conditions, small charts, and a recoverable family on the same inputs.

## A direct certificate from spheres meeting the fixed edges once

There is a version for two disjoint theta graphs in any closed oriented $M$. Take their joint exterior $C$ with its two naturally decomposed boundary surfaces. The same van Kampen argument applies to $\Pi=\pi_1(C)$ and the quotient $\pi_1(C)\to\pi_1(M)$. Reattaching the two original handlebodies kills the normal closure of all old tube meridians: each boundary group surjects onto its handlebody group, and cutting its meridian disks down to balls gives the usual presentation. For this version replace $F_g$ in condition 3 by $\pi_1(M)$.

For each transversely filled nonreference edge, suppose an embedded sphere in $M$ meets that edge once and misses all other transversely filled edges of either graph, including the two references. It may meet arbitrarily many edges assigned the puncture slope. Take it transverse away from the graph vertices. In $C$ it is a punctured sphere, whose oriented boundary product gives a relation of conjugates of the meridians. Once the active meridians are killed, its one remaining puncture kills the specified fixed-edge meridian. Finally the reference meridian on each end vanishes by the boundary relation of the punctured vertex sphere. This proves conditions 1 and 2 directly. If the fixed edge paths relative to their references jointly normally generate $\pi_1(M)$, the filling gives $S^3$. This certificate is intrinsic to the drilled graphs, even when their joint exterior has complicated topology.
