# Removing the extra cycles from a two-end filling

Use the aligned product, local planar products, and common fixed hole of the [two-end sphere criterion](two-end-tree-fillings-of-a-registered-surface-product.md). Let $G$ be the bipartite graph of cycles of the two permutations $\mu,\nu$. Put
\[
 d=|E(G)|-|V(G)|+|\pi_0 G|.
\]
Without changing the interior of the product, there is always a sphere filling of size
\[
 O\bigl(M+L+d\log(d+1)\bigr).
\]
Here $M$ is the size of the given triangulated surface product, and $L$ pays for the two supplied initial end maps and boundary charts. In particular, at $M+L=O(n)$, **sublinear cycle rank** $d=o(n)$ suffices on a family with $\exp(\Omega(n\log n))$ recoverable inputs. Even $d=O(n/\log n)$ costs only $O(n)$ in all. Recoverability concerns the triangulation retained in the filled sphere.

## Permutation repair

Choose a spanning tree in each component of $G$. For each edge $i$ outside the trees, delete its label from the cyclic list of its right vertex and make it a separate fixed point of the right permutation. Every original right vertex keeps at least one incident tree edge. Thus each operation shifts one branch of the right permutation by a transposition of two outputs, with the left permutation fixed. It converts the non-tree edge into a leaf at its old left vertex. The final graph is the spanning forest with extra leaves. Its common fixed hole stays fixed.

The new right map differs from the old one by a permutation supported on at most $2d$ destination holes. In particular it suffices to postcompose one of the two given planar maps by a sparse rearrangement. The meridian choices of the forest theorem then close the result to $S^3$.

## Actual sphere family with quasi-linear size

Apply this to the [paired residual products](a-cheap-theta-cut-system-on-factorial-residual-products.md), indexed by $\rho\in S_g$. Their triangulated product and common theta chart have size $O(g)$. Use the same contour map on both copies, rooted at the common guard. Both planar products have size $O(g)$ by cutting along the indicated stars. Let $\sigma_\rho$ be the resulting common permutation on the $g$ data holes, with the cyclic directions chosen to give an orientable gluing. Each length-$j$ cycle contributes two vertices joined by $j$ parallel edges in the incidence graph. The distinguished edge contributes zero cycle rank. Thus
\[
 d_\rho=g-c(\sigma_\rho),\qquad
 N_\rho=O\bigl(g+d_\rho\log(d_\rho+1)\bigr).
\]
These are closed **sphere triangulations for every input**, and the original reading edges and matching paths survive. Uniformly $N_\rho=O(g\log(g+1))$.

The inverse costs less than an arbitrary colouring of the final triangulation. All the original matching paths, their marked terminals, and the flags identifying the two reading edges can be marked on $O(g)$ simplices, with a bounded alphabet and polynomially many root choices. In a triangulation with $N=O(g\log(g+1))$ tetrahedra there are $O(N)$ simplices. The number of ways to supply these marks is at most
\[
 \operatorname{poly}(N)\sum_{j\le Cg}\binom{C'N}{j}C''^{\,j}
   =\exp\bigl(O(g\log\log(g+2))\bigr).
\]
The marks read the rooted input up to polynomial ambiguity. After pigeonholing the size, for some $N_g=O(g\log(g+1))$ the construction therefore gives
\[
 \log S_{N_g}\ \ge\ \log(g!)-O(g\log\log(g+2)).
\]
Here $S_N$ counts unmarked generalized triangulations. This exhibits almost the entire factorial input count on closed spheres. Obtaining $N_\rho=o(g\log g)$ on a factorial-scale subset would turn it into an unbounded rate per tetrahedron.

One can instead **build the marks into an honest simplicial sphere** with a constant size factor. Mark the origins and directions of the two readings, including the guard used in recovering the rooted cycle, so the marked data determines $\rho$ exactly. These flags, the path subcomplex and the terminal types use a fixed alphabet. To apply a facet-colour encoding to the face-paired output, take its second barycentric subdivision. The first subdivision has distinct dimension types at the vertices of each chamber, so each chamber is embedded with its distinct faces; subdividing again yields the honest order complex of these faces. Give each original parameter tetrahedron any local ordering of its four corners. Each chamber of the second subdivision stores its two nested flag addresses in that ordered tetrahedron and the marks on the cells and flags of its parent. All of this is one of a fixed finite set of facet colours.

For the inverse, the vertices of the second subdivision have four global types according to their dimensions in the first subdivision. The four types propagate from one chamber through all adjacent chambers, giving at most $4!$ conventions. Given a convention, the flag address of each chamber specifies which of its facets lie in its parent tetrahedron boundary. Crossing just the internal facets groups the chambers back into their original tetrahedra. The boundary chamber addresses recover the old face pairings, including the flag matches on self-identifications, and the colours recover every mark. Thus even allowing the type convention costs only a constant in the inverse.

Here is a direct physical encoding of the facet colours. Subdivide the honest simplicial complex once more, extending the addresses to three flags and retaining the original marks. In the barycentric subdivision of a closed simplicial 3-manifold every vertex has at least five neighbours. For a vertex of the old complex, all the old cells containing it supply neighbours, and its link is a triangulated sphere. An old edge barycentre sees its endpoints and the cofaces around its circular link. An old face or tetrahedron has at least six nonempty proper faces. Encode each chamber colour by a distinct bounded positive integer. Inside that chamber perform this many stellar subdivisions of tetrahedra in a chain, each new subdivision taking a tetrahedron containing the last new vertex. In the resulting uncoloured sphere the degree-four vertices are exactly the latest tips of the nonempty chains: each older subdivision vertex gained a neighbour in the next operation, and all original vertices have degree at least five. Removing all tips and restoring the tetrahedra can be repeated intrinsically until the base returns. Counting the removals inside each recovered chamber reads its colour. The three flag addresses give the same inverse as before, with at most $4!$ rank conventions on the finest chambers. The size factor is constant. This is the stellar subdivision method of the general facet-colour encoding in [Adiprasito, Lackenby, Souto and Yashfe, Section 6](https://arxiv.org/pdf/2509.06275#page=23).

Consequently for some $N'_g=O(g\log(g+1))$ there are at least $g!/O(g\log(g+1))$ pairwise nonisomorphic **uncoloured simplicial spheres at that single size**. The denominator includes pigeonholing the integer size. This is a second inverse to the counting construction; its size constant can be much larger.

## Cost of rearranging selected holes

On a triangulated punctured sphere of $t$ triangles, an arbitrary permutation of $h$ specified boundary circles is realized by a mapping cylinder with $O(t+h\log(h+1))$ tetrahedra. The homeomorphism may be chosen freely subject to the prescribed permutation and can be taken to be the identity outside a disk with these $h$ holes. Here lengths of the old boundary circles are included in $t$. This assertion does not prescribe a braid.

First find a tree in the punctured sphere meeting each selected boundary circle at one leaf and otherwise lying in the interior, away from every other boundary. For instance use a tree in the triangle adjacency graph with one short terminal from its adjacent triangle to each selected boundary. A regular neighbourhood of the tree and collars of the selected boundaries is a disk with $h$ holes, of triangulated size $O(t)$ after bounded local subdivisions. The contour of the tree visits its terminal leaves once each. Just inside this neighbourhood take disjoint arcs joining successive holes in contour order and join one end to the outer boundary. These arcs cut the neighbourhood to a disk. Their total length is $O(t)$ since the contour uses each side of each tree edge once. They can be included in a mesh of the same order.

On the other side of a cylinder choose a rectangle with $h$ uniformly spaced holes in a row. A chain from the outer boundary through the holes gives the corresponding cut arcs. The cut disks have the same oriented boundary pattern by numbering the holes along the contour and choosing the matching banks of the chain. Build the cylinder by coning the triangulated boundary of the cut disk product and regluing its duplicated arc rectangles. This takes $O(t+h)$ tetrahedra, as in the [cut-arc construction](exchanging-a-heegaard-theta-spine-with-two-punctured-spheres.md). The outer boundary may use a constant number of edges at the model end. Its collar absorbs the old subdivisions.

In the row model one binary stable partition of the holes costs $O(h)$ tetrahedra. Draw a simple left-to-right proper arc going just below every hole assigned to the upper part and just above every hole assigned to the lower one. This requires bounded work per column. On the target rectangle put the upper holes first and the lower holes last, preserving the order within each part; draw its separating arc by the same rule. On each of the two source pieces cut one arc from every hole to its own position along the upper or lower outer edge, respectively. On each target piece the same ordered cuts are available. These four systems have total size $O(h)$ and corresponding cyclic cut patterns. The cut-disk product construction on the two pieces, with the same rectangle on their common separating arc, implements the stable partition in $O(h)$ tetrahedra. Boundary intervals can be matched monotonically. The persistent model can use constant subdivisions on its outer sides, with the subdivision points of the cuts introduced inside that layer using a collar. Equivalently, route the cuts to a parallel interior segment joined to the outer boundary and use its chain contour, so only a bounded number of ends reach the outer boundary.

Assign to each hole its target position in binary. Stable partitions by the successive bits, starting with the least significant, put all holes into the desired order in at most $\lceil\log_2 h\rceil$ stages. The standard triangulations on the successive row models can be used at the beginning and end of every stage: the separating arc and the cuts have boundedly many segments per model column and their subdivisions can be added or removed in product collars of $O(h)$ tetrahedra. Returning through the first cylinder in reverse restores the original end mesh. On the complement of the selected-holed disk use the identity product. The intervening subdivisions of its one interface annulus have total size $O(t+h\log(h+1))$ and can be accommodated in a collar of this boundary circle, cut at one transverse arc and coned as a disk product. Equivalently a shell between two triangulated annuli with corresponding ends is the same single-cut construction. No other component of the complement needs to be copied per sorting stage. This proves the claimed cost and the sphere estimate.
