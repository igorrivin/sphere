# A two-pole sweep with factorially many programs

For each positive integer $m$, at least $m!/2^m$ different assignments can be executed in $S^3$ with exactly $54m+8$ tetrahedra apiece. Each assignment uses every target once, and leaves $m$ vertex-disjoint three-edge paths, one from each pivot to its assigned target. The target vertices still form an ordered path. This result counts programs with the original pivot numbering. The construction removes some of the edges that supplied that numbering, so forgetting it requires a separate multiplicity bound.

## The local operation

Start with the simplicial join of the four-cycle $P,U,Q,G$ and a polygon. Mark a gap edge $st$ with four original tetrahedra and the stated cycle as its actual link. Change the diagonal of its octahedral star from $st$ to $PQ$. The link of the new diagonal is $U,s,G,t$. Open the two faces $PQU,PQG$ with a two-tetrahedron pillow. In the link of $P$ choose an old two-edge path from the $U$ direction to the $G$ direction through a station $H$. Require that the middle direction is one true $PH$ edge. In the link of $Q$ independently choose such a path through $J$. In each link the new pillow supplies a closing edge, giving an embedded three-edge circle. Here $H,J$ are distinct fresh stations away from the gap.

Split each pole along its circle, using a subdivided splitting interval with private midpoint $L$ at the first pole and $M$ at the second. The join of that interval with the circle adds six tetrahedra per pole and supplies physical edges $HL,MJ$. Subdivide both new cross-pole edges, whose degrees sum to six. Denote the two new vertices by $D_s,D_t$, according to the original endpoint of the gap on their shore.

Around the pillow edge $UG$, the two closing faces $LUG,MUG$ divide its link into arcs. Each contains the two pole daughters facing the same side of the gap and their intervening $D_s$ or $D_t$. Open these closing faces with another pillow. Its transverse edge is $LM$. On each new $UG$ daughter use the two wings with tips at the two pole daughters on that side. Together they form a disk of two triangles. Fold it along the two boundary paths from $U$ to $G$, identifying those two pole daughters. The two folds cost eight tetrahedra apiece. They restore a single $U$ and $G$ lookup direction at each new pole. The subdivisions at $D_s,D_t$ keep the pole corners separated within individual tetrahedra.

The exchanges and pillows replace balls relative to their boundaries. The pole splits replace a ball by the join of a subdivided interval with its boundary link circle, with the two link disks retained at the ends. For the [two-triangle fold](merging-the-two-pole-edges-across-an-embedded-bigon.md), the two corner paths bound an embedded disk and the fold again preserves the ambient manifold. Thus the entire operation preserves $S^3$. Its size increase is $2+12+6+2+16=38$. The path $H,L,M,J$ uses four nonpolar vertices. Subsequent steps use fresh stations and gaps and preserve all four vertices and three edges.

## Why enough choices survive

Take a long polygon of length $4m+2$. In cyclic order first place $m$ triples $s_i,t_i,h_i$, next $m$ target vertices, and finally two spare vertices. Process the gaps $s_it_i$ in that order. Use $h_i$ at one pole and a remaining target at the other.

An unused station has two old meridians, the two paths from $U$ to $G$ through the station in the respective pole links. The invariant for the unprocessed contiguous part of the reserve is stronger. At each end pole there is a full copy of that polygon interval with all its old meridians in their original order. Initially these are the two copies in the join. In a pole link, the gap and the selected station divide the old meridians between the two shores of its split. This follows by cutting the $U$-to-$G$ paths at the chosen meridian and at the pillow gap. An unselected meridian in an open interval passes intact to that interval's shore. The return along $UG$ identifies the two shores adjacent to $s_i$ with each other, and the two shores adjacent to $t_i$ with each other. One can see this in the octahedron: the arcs in the link of the printer edge pass through $D_s,D_t$ respectively.

Starting at the current gap on its $t_i$ side, the reserve copy at the pivot pole meets $h_i$ before the rest of the reserve. The copy at the target pole contains the whole remaining reserve before it can reach the selected target. Thus the two copies of the remaining reserve pass to opposite new poles. Every unused target still has both of its old meridians somewhere on the two poles, possibly both on one. This proves the invariant for the next gap. In particular its four original gap cells form the required octahedron.

With $r$ targets left, one pole can reach at least $\lceil r/2\rceil$ different targets. Choose a maximizing pole by any fixed tie rule and use the other for the pivot. Multiplication gives at least

$$\prod_{r=1}^m \lceil r/2\rceil \ \ge\ m!/2^m$$

programs. The size is $4(4m+2)+38m=54m+8$. The unspent long edges between consecutive targets retain the whole target path. A fixed palette can select that path, orient it, and distinguish receipt edges and their two roles at exponential cost in the size. This reads the physical pairing of the target vertices with the surviving pivots. It does not yet order the pivots. Giving all pivot names externally costs up to $m!$, enough to absorb the bound.

The [Regina verifier](verify_two_pole_payload_sweep.py) checks the two pools at every step, all remaining gap stars, the exact volume, and the survival and vertex-disjointness of all paths in the final table. Its historical corner flags implement the verification of the prescribed assignments. They are not an inverse on unmarked triangulations.

## How little of the pivot order would suffice

Suppose a fixed finite marking, possibly on an enlarged sphere of at most \(Cm\) tetrahedra, tells which numbered target was assigned to each of \(r\) prescribed pivot positions. The other \(m-r\) targets can then be placed in at most \((m-r)!\) ways. There are at most \(\exp(O(m))\) markings, including the choice of output size. Applying the program count gives
\[
\log\max_{N\le Cm} S_N\ \ge\
\log\frac{m!}{(m-r)!}-O(m)
\ \ge\ r\log(m-r+1)-O(m).
\]
With \(r=\lceil m\log^*m/\log m\rceil\), this is \(\Omega(m\log^*m)\). In particular the geometric target is a vanishing fraction of the pivot positions. Recovering their numerical positions, or bounding the ambiguity of that recovery, is essential here.

An alternative only requires grouping the pivots. Suppose the original positions have a prescribed balanced partition into \(k\) classes, and one can recover the corresponding **unordered sets of numbered targets** in the final marked sphere. A given partition of the output then has at most \(k!\prod_i n_i!\) contributing programs, where \(n_i\in\{\lfloor m/k\rfloor,\lceil m/k\rceil\}\) are the prescribed class sizes. The balanced multinomial coefficient is maximal, hence it is at least \(k^m/(m+1)^k\) by the multinomial theorem. After accounting for markings one obtains
\[
\log\max_{N\le Cm} S_N\ \ge\ m\log k-O(m+k\log m).
\]
Even \(k=\lceil\exp(\log^*m)\rceil\) would suffice. Neither additional reading has been proved for this sweep.

Regina's unmarked isomorphism signatures detect genuine loss already at four pivots. The 24 legal histories at \(N=224\) give 21 unmarked spheres. Eighteen have one history each and three have two. At three pivots the six histories give six distinct spheres. To reproduce these construction-specific counts, run the verifier with its --fibres option at sizes 4 and 3.

## Ordered continuations

The repeated-station version now has a [volume-preserving ordered inventory](retaining-the-order-of-arms-at-a-repeated-station.md). When the separating rays have degree four, exchanging their diagonals joins consecutive station markers into one material path. At 32 stations all 32 one-write continuations preserve that path, and their unmarked isomorphism signatures are pairwise distinct. The [annular clock repair](healing-a-polygon-clock-and-preserving-both-write-banks.md) separately retains the entire numerical cycle and five disjoint assignment paths through successive writes. A [two-triangle disk in a pole link](writing-on-a-clock-gap-with-coincident-poles.md) also makes a write possible when the two poles at a previously discarded gap coincide. The product bound in the original sweep counts its own legal histories. Applying it to any of these ordered versions requires control of their accessible targets over successive steps.
