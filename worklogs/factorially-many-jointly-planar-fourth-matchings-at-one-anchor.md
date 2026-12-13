# Factorially many jointly planar fourth matchings at one anchor

There are constants \(a>0\) and \(C\) such that for every covering degree \(d\ge1\), at the exact size \(n=ad+4\) black chambers, some **single** connected planar three-coloured residue \(A_d\) has at least

\[
                        d!\,\exp(-Cd)
\]

pairwise nonisomorphic four-coloured completions. Their other three residues are all connected spheres. The represented manifolds have first Betti number \(d+1\). Thus simultaneous tests of planarity and connectedness of all vertex links can admit factorially many fourth matchings even after choosing the entire anchor. The remaining rational-homology condition is essential to this counting approach.

## Covers and the cost of forgetting the projection

Fix a bipartite, properly four-coloured triangulation of \(M=(S^1\times S^2)\#(S^1\times S^2)\). Let it have \(p\) black chambers, \(p\) white chambers and \(v\) primal vertices in total. Choose \(p>v\). For example barycentrically subdivide a genuine closed triangulation with \(t>1\) tetrahedra and \(v_0\) vertices. It has \(2t\) faces and \(v_0+t\) edges by Euler characteristic, so the new counts are \(p=12t\) and \(v=2v_0+4t\). A dual spanning tree gives \(v_0\le t+3\), hence \(p-v>0\). The subdivision colours vertices by simplex dimension and the orientation supplies the two shores.

Write \(\pi_1M=\langle x,y\rangle\), a free group of rank two. For every \(\sigma\in S_d\), send \(x\) to \((1\,2\,\dots\,d)\) and \(y\) to \(\sigma\). The first permutation makes the action transitive. Isomorphisms of covers over the fixed base are simultaneous conjugacies of these actions. The centralizer of the displayed cycle has size \(d\), so there are at least \(d!/d\) cover classes. Every covering group is free of rank \(d+1\) by the subgroup index formula, giving the asserted Betti number.

Lift the coloured triangulation to each cover. A colour-preserving map from its connected chamber graph to the fixed base is determined by the image of one chamber, since an edge of specified colour has a unique continuation. This gives at most \(2p\) possible covering maps on any one source. Such a graph map specifies the simplicial covering when it comes from one, since each chamber map is forced by the vertex colours. Consequently the lifted graphs give at least \(d!/(2pd)\) distinct isomorphism classes even after forgetting the projection. Base automorphisms give no further loss beyond this bound. Each graph has \(pd\) black chambers and exactly \(dv\) primal vertices, since every base vertex has \(d\) lifts.

## Contracting to one residue of every type

If there are several components of the residue missing colour \(i\), connectivity of the whole graph gives an \(i\)-edge between two such components. Cancel this proper one-dipole. It deletes one chamber of each shore and joins the two complementary residues. In every three-colour residue containing \(i\), the edge is itself a proper two-dimensional one-dipole: its endpoints cannot be joined using the other two colours, since these belong to the three complementary colours in the original graph. Its cancellation leaves that surface component connected and preserves its topology. Hence the only change in the four component counts is a decrease of one in the residue missing \(i\). The represented closed three-manifold is preserved. [Proper dipoles and their counted inverse](../positive-dipole-descendants.md)

Continue until every three-colour residue is connected. There are exactly \(dv-4\) cancellations, so for every \(\sigma\) the terminal has

\[
                         n=pd-(dv-4)=d(p-v)+4
\]

black chambers. For a fixed terminal graph the number of inputs of size \(2pd\) obtainable by reversing the cancellations is at most \(\exp(O(pd))\), uniformly in the terminal. This is the [positive-dipole descendant theorem](../positive-dipole-descendants.md#counting-additions-with-arbitrary-colours), whose graph estimate allows arbitrary starting topology. It counts entire endpoint graphs, including every interleaving of the insertions. Applying it to one terminal per lifted graph leaves at least \(d!\exp(-O(d))\) distinct contracted graphs at that same size.

A connected planar three-colour residue with \(2n\) chambers is a planar cubic map with \(3n\) edges and finitely many edge and shore colours. Rooted planar maps with that many edges number at most exponentially in \(n\), so there are also at most \(\exp(O(n))\) unrooted anchor types. Pigeonholing the contracted graphs by their residue on colours \(1,2,3\) proves the claim with \(a=p-v\). On any fixed numbered representative of the chosen anchor, each distinct completion class requires a different bijection from the black to the white chambers for colour zero. All counts above already quotient by chamber-graph isomorphism.

For rational homology spheres the [rank identity at a connected planar anchor](factorial-family-passing-every-first-return-cycle-count.md#exact-rank-accounting-at-a-general-connected-planar-anchor) separates the sum of the three residue genera from the remaining linear-algebraic defect. In this family all genera vanish while the rational defect is exactly \(d+1\). The argument bounds the strength of the link tests and supplies no lower bound on the number of rational homology sphere completions.
