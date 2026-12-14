# Smoothing both poles while preserving a material matching

There is a 140-tetrahedron tagged permutation table whose two genus-two vertex links can both be resolved by re-pairing nine triangular faces. The result is a triangulation of $S^3$. Each of its five letters is still a material vertex appearing on both exterior registers. The construction uses a third direction at the second cut. It gives an example in which the complete matching survives a positive-genus cancellation. The asymptotic count below describes how much freedom a restricted version of this operation allows.

## The physical cuts

Use the [double-detour table](verify_direct_exterior_permutation_tags.py) with permutation $(4,3,2,1,0)$. The letters are the five common material vertices on the two circuits of tetrahedra about the edges $HR$ and $DU$. Cone the five selected paths and bisect the unique resulting edge between the old singular vertex $Q$ and the cone point $Z$. Write $W$ for the midpoint. Both polar links have genus two. The auxiliary vertex $K$ comes from the original donor join. Its five edges to $H$ occur around $QK$, and the tetrahedra on its opposite side contain $U$.

For each of three selected edges from $W$ to $H$, open its radial face $QWH$ and its radial face $ZWH$. Give all the first faces the ordering $Q,W,H$ and the second faces the ordering $Z,W,H$. Reattach the positive sides of the first three faces to the negative sides using a three-cycle and do the same on the last three faces with its inverse. The result is a genus-two handlebody with ideal vertex $Q$ and ordinary vertex $Z$. At each selected old $QH$ direction choose a pre-existing $QKH$ face. Apply the inverse three-cycle to these three faces using their $Q,K,H$ orderings. Both exterior circuits still contain precisely their original ordered lists of common vertices.

The [native witness](verify_flat_polar_switches.py) tries the possible triples and the two bank orientations. It checks connectedness, closedness, orientability, all vertex links, both register words and Regina's recognition of $S^3$. It independently recognises the intermediate handlebody. It applies no simplification before reading the registers. The second cut works because the donor also has the auxiliary circle at $QK$. A second permutation of the first six faces alone could never increase the Euler characteristic of the original $Q$ link. In fact, in a one-cuff input every radial $QH$ and $QD$ direction at $W$ starts separate. Re-pairing those flags by permutations $a,b$ loses $|a|+|b|$ directions at $H,D$, and multiplying the original single $QW$ sector cycle by those permutations can gain at most that many cycles. Here $|a|$ is the minimum number of transpositions whose product is $a$.

## Counting a regular one-end model

The following count concerns an explicit permutation model for the three circles. Use $p$ sites and cyclic permutations $s,k$ whose product $f=s^{-1}k$ is also a $p$-cycle. These are the oriented orders about $ZH,QK,QW$, respectively. In a dipole the face walk passes the two endpoints successively, so its step on the $H$ corners is $s^{-1}k$ in these orientations. Assume a bijective assignment of the $p$ switch slots at $W$ to the $p$ slots at $K$, indexed by the old $QH$ directions. The native polygon stock can instead have a missing and a doubled lookup at its root seam. The witness verifier uses its actual lookup.

Write $c(x)$ for the cycle count on all $p$ letters, including fixed points. Set $|x|=p-c(x)$. In the regular model, a permutation $a$ on the $QWH$ faces, its mirror on the $ZWH$ faces, and its inverse on the corresponding $QKH$ faces leave $p$ final $QH$ directions. Passing each opened radial flag now steps across the switch before proceeding to the next old sector. In the indicated orientations the new cycles are as follows.

| Directions counted | Permutation of sectors |
| --- | --- |
| $QW$ and $ZW$, summed over the copies of $W$ | $fa$ |
| $ZH$ | $sa^{-1}$ |
| $QK$ | $ka$ |
| $KH$ | $a$ |

The mirror at $W$ makes each of its resulting links a suspension of one circle. The opposite $U$ side of $K$ remains connected. Thus $K$ is still a single material vertex. Its link has gained $c(ka)-1$ vertices from the $QK$ directions and lost $|a|$ from the $KH$ directions. Its spherical-link condition is $c(ka)=1+|a|$. In each original polar link the Euler characteristic was $3-p$. The other direction counts stay fixed at the poles, including restoration of the $p$ old $QH$ directions at the second switch. If every descendant of $Q,Z$ has spherical link, its total link Euler characteristic is at least two on each side. Therefore

$$
 c(fa)+c(ka)\ge p+1,
 \qquad c(fa)+c(sa^{-1})\ge p+1.
$$

The transposition triangle inequality gives $|fa|=|s^{-1}ka|\ge p-1-|ka|=|a|$. The first inequality gives the reverse bound. The second then forces $c(sa^{-1})\ge 1+|a|$, and the triangle inequality again gives equality. Consequently both $a$ and $ka$ lie on shortest transposition paths from the identity to the fixed cycle $s$. Indeed $|a|+|sa^{-1}|=p-1$, and

$$
 |ka|+|s^{-1}ka|=(p-1-|a|)+|fa|=p-1.
$$

There are at most $\operatorname{Cat}_p$ points on such paths. To see this, join the cycles of $x$ and $x^{-1}s$ by the $p$ site edges in their cyclic orders. The resulting bipartite ribbon graph has one facial walk $s$ and is connected. At equality in the path-length bound it has $p+1$ vertices, so is a tree. A rooted plane tree with $p$ edges and its root colour fixed determines $x$ by numbering the sites along the facial walk starting at 1. The number of such plane trees is $\operatorname{Cat}_p$.

Once $s$ is rooted, the pair $(a,ka)$ determines $k$. Thus at most $\operatorname{Cat}_p^2$ rooted tables can be completely smoothed by this regular one-end schedule, even with arbitrary cycle lengths in $a$. This counts possible tables satisfying the local link conditions. Recognising the resulting closed three-manifold can only decrease it. A second material end or further cuts can induce different sector permutations and are outside this count.

## Reproducing the geometric witness

With Regina's Python module available, run `python3 -B worklogs/verify_flat_polar_switches.py`.
