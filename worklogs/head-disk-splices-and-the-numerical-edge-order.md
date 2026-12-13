# The numerical edge order after shortening the meridian disks

Let $Y$ be the full subcomplex of a registered connector sphere on the vertices other than $G$ and the chronological filling centres. The material edge $qv$ is unique. Consider adjoining one abstract triangular disk $F_i$ along the three true edges of the cap head $q,A_i,v,q$. These are simple three-edge loops in $Y$. The ability to embed all the disks while prescribing the cyclic order on $qu$ can be tested without fixing the individual planar embeddings of the old vertex links.

## A disk at the end of a thickened edge

In an embedding in a three-manifold, take a regular-neighbourhood ball of the edge $qv$, including its endpoints. The face directions on its boundary sphere can be described by removing the $qv$ directions from the two endpoint links and splicing the two remaining half-edges for each triangular face on $qv$. The splice runs along the tube of the regular neighbourhood. In particular $qvD_i$ connects the $qD_i$ direction on the $q$ side to the $vD_i$ direction on the $v$ side. The new face $F_i$ connects the $vA_i$ direction to the $qA_i$ direction. This statement is necessary in any embedding, including ones with completely different rotations at other edges.

Remove a small open disk about the remaining $qu$ direction on the $q$ side of this sphere. On the boundary of the resulting disk the numerical ports $quD_i$ and $quB_j$ occur in the prescribed $qu$ order, up to reversal. Inside the disk take the following path for row $i$.

1. From the $quD_i$ port follow its link edge to the $qD_i$ direction and cross the splice for $qvD_i$.
2. Use the link edge of $vD_iA_i$ to reach the $vA_i$ direction. Cross the splice for $F_i$.
3. Use the link edge of $qA_iB_{\pi(i)}$ to reach $qB_{\pi(i)}$ and then the numerical port $quB_{\pi(i)}$.

Every interior vertex direction of this path has a private station $D_i,A_i$ or $B_{\pi(i)}$ as its other endpoint. The paths for distinct rows are therefore pairwise disjoint. If the prescribed numerical order is $D_1,\ldots,D_n,B_1,\ldots,B_n$, this forces $\pi(i)=n+1-i$. Indeed, any two pairs with $i<i'$ and $\pi(i)<\pi(i')$ have alternating endpoints on the boundary. Two such paths must intersect in the disk. The obstruction also applies when additional germs can occupy arbitrary gaps in the numerical order.

## The characteristic triangles and a relative collapse

Use zero-based indexing in the native table. Write $d$ and $b$ for the stock positions of $D_i$ and $B_{\pi(i)}$, and $s$ for the first of the 64 new structural tetrahedra of this write. The five original faces in the path have the following physical representatives as tetrahedron and opposite corner.

| Face | Representative |
| --- | --- |
| $quD_i$ | $(8d,1)$ |
| $qvD_i$ | $(8d+2,0)$ |
| $vD_iA_i$ | $(s+22,0)$ |
| $qA_iB_{\pi(i)}$ | $(s+1,1)$ |
| $quB_{\pi(i)}$ | $(8b,1)$ |

The two remaining directions come from edge $(1,2)$ in the second and third tetrahedra of the first bank of the cap, whose material labels are respectively $q,A_i$ and $A_i,v$. These are the directions in the attaching loop of $F_i$. The face table agrees at the physical edge of every successive incidence, including the two subpaths ending at $F_i$. The five faces lie in the fixed station and packet charts. Their marked directions persist under later surgeries along faces containing $G$. [Fixed connector packet](connector_three_packet_replacement.py) · [Registered cap construction](verify_pairing_loops_on_the_gu_rim.py)

There is an elementary collapse that removes this particular obstruction when the numerical decoder can be changed. The true edge $A_iB_{\pi(i)}$ has degree two in the ambient sphere. Its two incident tetrahedra are the two $qGA_iB_{\pi(i)}$ tetrahedra of the original pillow, and its two incident triangular faces are $qA_iB_{\pi(i)}$ and $GA_iB_{\pi(i)}$. In $Y$ only the first triangle survives. The new $F_i$ does not contain $A_iB_{\pi(i)}$. Removing $qA_iB_{\pi(i)}$ with its free edge $A_iB_{\pi(i)}$ therefore preserves the homotopy type, before or after adjoining the $F_i$. The $n$ free pairs are disjoint as cells, so they can all be removed. Both edges from $u$ to the midpoint $z_i$ survive this operation, as required for the separate [two-occurrence decoder](independent-pairing-loops-on-the-gu-rim.md). Planarity of the one-edge splice is a local necessary condition. A sphere construction after the collapse still requires compatible rotations at all retained edges and the intended order at the reading edge.

## Meridians with shared returns

Write $s_i$ for the path $q,A_i,v$ and $b$ for the true $qv$ edge oriented from $q$ to $v$. The head meridian at $q$ is $s_i b^{-1}$. Two substitutions preserve its normal-generation argument.

* Choose a tree on the rows and retain one head disk at its root. For each tree edge $ij$, attach a quadrilateral along $s_i s_j^{-1}$, with vertex word $q,A_i,v,A_j$. The root relation gives $s_{\rm root}=b$ in the fundamental groupoid, and the quadrilaterals propagate that equality to every row. Conversely the original head relations imply all the new ones. The total boundary length is $3+4(n-1)$.
* For any $i$, choose an existing triangle with the same true $qv$ edge and third material vertex $x$. Its other two sides specify an alternative path $b_i=q,x,v$ homotopic to $b$ relative to endpoints in $Y$. Attach the quadrilateral $s_i b_i^{-1}$ in place of its original head. A different physical path can be chosen for each row. For example, in the three-row identity input there are twelve $quv$ triangles using twelve distinct $uv$ edges, besides the available $qc_jv$ triangles. The homotopy conclusion requires that the chosen base triangle be retained at the time of replacement.

These moves distinguish the fixed length of a relator from the choice of material rows and true edge directions through which it runs. Preserving the normal closure alone does not prescribe a compatible planar rotation system.

## The cost of intersections between row subcomplexes

Suppose a connected finite complex $K\subset S^3$ has $H_1(K;\mathbb F_2)=0$ and is written as $K=\bigcup_{i=1}^n K_i$. Suppose each $K_i$ contains the same connected graph $C$, each pairwise intersection is exactly $C$, and row $i$ contains a marked two-edge circle $u,z_i,u$ meeting $C$ exactly at $u$. Attach a thin embedded decoder disk whose link at $u$ reads the $2n$ marked edge germs in their prescribed cyclic order. Its interior faces meet $K$ only along the radial parts of the marked edges, and it meets $C$ only at $u$. The row subdivision and its graph are hypotheses on a proposed construction.

Let $B$ be a small regular neighbourhood of $C$ in the ambient three-sphere, chosen relative to the finite complexes. Its boundary is an orientable surface of genus $g=\dim H_1(C;\mathbb F_2)$. There is a path in $K_i\cap\partial B$ joining the two marked tips of row $i$. To see this first use relative chains: $H_1(K,C)=0$ by the exact sequence and connectedness, and these relative chain complexes split over the rows because their intersections are in $C$. Thus the marked circle in $H_1(K_i)$ comes from $H_1(C)$. In the Mayer–Vietoris sequence for $K_i\cap B$ and the closure of $K_i\setminus B$, its connecting image in $H_0(K_i\cap\partial B)$ is zero. Indeed the image of $H_1(C)$ factors through the first piece. Cutting the marked circle at $\partial B$ computes that same connecting image as the sum of its two endpoint classes. They lie in the same path component. The neighbourhood can be chosen to have just the two transverse intersections with the marked circle.

Choose a simple such path for each $i$. They are pairwise disjoint since the rows meet only in $C$. They meet the circle traced by the decoder disk on $\partial B$ only at their own endpoints. Consequently the circular register together with its matching is an embedded graph on an orientable surface of genus $g$. When $C$ is a tree the alternatives are the two disks on the sides of the circle; the matching decomposes into two noncrossing submatchings. Even repeated choices of private material vertices and rotations in all row pieces cannot produce more than exponentially many such circular matchings.

In general the number of resulting size-$n$ register readings is at most $\exp(O(n))\,n^{4g+O(1)}$. For a proof take the induced rotation of the circle and its $n$ pairing paths after suppressing bivalent vertices, and cap its abstract ribbon boundary. This gives a cellular orientable map of genus $h\le g$ on $2n$ vertices and $3n$ edges, allowing parallel edges. Marking an oriented initial germ and the edges belonging to the decoder circle costs only $\exp(O(n))$. In this map delete all primal edges corresponding to a spanning tree of the dual map. The result is a connected map on the same vertex set with one face. Keep a rooted ordinary spanning tree in the resulting map. Euler's formula leaves exactly $2h$ extra edges. The rooted plane tree has exponentially many possibilities, and the $2h$ extra edges can be specified by inserting their ends in chosen corners in succession, with $O(n)$ options per end. Their order in this description may be chosen freely as part of the encoding; offering all choices overcounts and still costs only $O(n)^{4h}$. Restore the deleted dual-tree edges inside the single disk face. Distributing the new ends amongst its $O(n)$ boundary corners and choosing a noncrossing matching of these ends both take exponentially many possibilities. This proves the estimate, including for subfamilies obtained by any choice of root, orientation and a fixed palette.

In particular a gain of order $n\log^*n$ in the logarithm requires $g=\Omega(n\log^*n/\log n)$ in this construction, along the sequence exhibiting the gain. Here $g$ measures the independent cycles in the actual intersection graph of the rows. It does not count how many times the same private tetrahedra or cuts have been visited.

## Retaining a selected set of actual excursions

There is a positive crossing example within the same presentation. In the chronological $\pi=(0,1)$ sphere the two equatorial meridians have lengths three and seven. The second consists of its three-edge head and one excursion on the first write's material bridge. Keeping that excursion gives compatible orientable rotations for the full two-occurrence numerical register. The physical legs $vc_j$ at the two ends of an excursion are distinct even though the two appearances of $c_jz_j$ traverse the same edge. The four edges must be taken in their native order. This one retained excursion suffices to realize the crossing with two new meridian disks.

More generally choose any subset of the actual four-edge excursions in each native cap polygon, preserve their relative order, and keep its entire three-edge head. Cone the new parameter polygon to a private centre, using a separate radial edge for each boundary occurrence. Omitting an excursion preserves the based homotopy class because the two $c_jz_j$ occurrences cancel and the two remaining $vc_j$ legs bound the old private bigon disk. Thus all of the resulting relator collections normally generate. Keeping *every* excursion gives the actual equatorial disks in the ambient chronological sphere, and in particular supplies compatible rotations. If the total number retained is $k$, the incidence count in the new two-complex is $O(n+k)$.

For the following finite census the retained native part is the complete two-skeleton of $Y$ with the $n$ free $(qA_iB_{\pi(i)}, A_iB_{\pi(i)})$ pairs removed. Use the thin wheel containing all $2n$ marked $uz_i$ directions in the numerical order. Test every subset of actual excursions, keeping the prescribed order and the original choice of their two true $vc_j$ legs. Cap heads with no visits may be kept as single triangles.

| Input in source order | Chronological cap lengths | Subsets tested | Compatible subsets | Excursions in the compatible subset |
| --- | --- | ---: | ---: | ---: |
| $(0,1)$ | $3,7$ | 2 | 1 | 1 |
| $(0,1,2)$ | $3,7,11$ | 8 | 1 | 3 |
| $(0,1,2,3)$ | $3,7,11,15$ | 64 | 1 | 6 |

The last line is a minimum for those 64 prescribed two-complexes. It places no restriction on a different return word, a different retained subcomplex, another cyclic register or a different gluing of the boundary disks. The [subset census](verify_selected_meridian_excursions.py) uses the [native exporter](verify_three_edge_permutation_register.py), calls the [synchronized planar-rotation solver](syncplan_link_rotations.py), and independently checks all reported positive rotations by reconstructing the link faces and comparing the cyclic orders across every edge. After compiling the linked solver, the positional arguments `0 1 2 3` and `--solver /path/to/link-solver` reproduce the four-row check.
