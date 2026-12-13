# One marked fibre filling retains every rooted dessin in an unmarked triangulation

Let \(T=(0\,1\,\dots\,H-1)\), let \(P\) range over \(S_H\), and put
\(Q=T^{-1}P^{-1}\). Write \(A(H,g)\) for the number of these permutations with
\(H+1-c(P)-c(Q)=2g\). There are absolute integers \(B>0\) and \(b\) such
that, for every \(H\ge1\) and every occurring \(g\), at size \(BH+b\) there
are at least \(A(H,g)\) pairwise nonisomorphic unmarked triangulations of
\(\#^{2g}(S^1\times S^2)\). For \(g=0\) this supplies
\[
                   S_{BH+b}\ \ge\ \frac{1}{H+1}\binom{2H}{H}.
\]
The injection uses one fixed-size filling on one lift and twelve extra
tetrahedra to remember an ordered tetrahedron intrinsically. It also retains
every positive-genus input in its indicated manifold.

## Putting the root in the filling

Use the [merged clock and its three ordinary branch fibres](the-circle-bundle-of-the-ungated-two-window-cover.md#a-fixed-three-fibre-link-gives-the-actual-secondary-map).
The fixed intermediate target is \(L(9,1)\) up to orientation. The second map
has degree \(H\), and away from the three branch fibres it is the pullback
from a pair of pants (a sphere with three open disks removed). This description works in every degree: for even \(H\) we may take the pullback of this same fixed bundle by the three-point surface covering directly. Choose one
ordinary target fibre, a tubular chart disjoint from branching, and a path
from a point of its chart to the chosen slit basepoint for the permutations.
Specify the lift of that chart by requiring that the path reaches sheet zero.
The regular fibre has trivial sheet action, so this is one entire
degree-one lift of the chart.

A rooted covering here determines \(P\) literally. Indeed the chosen lift
fixes sheet zero. The known long-cycle word determines successively all the
labels \(T^i(0)\). Following the fixed word for \(P\) at those sheets reads
all the entries. Equivalently, a simultaneous conjugacy preserving the root
and the named long cycle is the identity.

Remove that solid torus, keeping its torus boundary. Fill it by a fixed new
solid torus whose meridian maps to the old fibre slope. The base surface
punctured at the chosen regular point has trivial circle bundle. The result
is the identity open book of the once-punctured genus-\(g\) surface, hence
\(\#^{2g}(S^1\times S^2)\) as in the circle-bundle proof. Choose a fixed
triangulation of the target compatible with the three branch fibres and the
ordinary solid-torus chart. Choose a triangulation of the replacement torus
with the required boundary mesh and with an interior tetrahedron. Its
boundary identification and all its triangulations are independent of the
input. Pulled-back tetrahedra have full dimension and there are \(H\) per
target tetrahedron. Replacing one degree-one chart changes that count by a
constant.

## An intrinsic ordered tetrahedron

Take a fixed number of compatible derived subdivisions on both templates.
We can assume the closed output before making the mark is an honest simplicial
complex with **no vertex of tetrahedron degree four**. To see this, start
with an honest base triangulation. Each lifted cell has embedded closure
because its vertices have distinct images in the base simplex. After a
derived subdivision the resulting regular cell decomposition is simplicial.
Additional compatible derived subdivisions ensure the same property across
the replacement boundary. A final barycentric subdivision has flag vertex
links (links are joins of order complexes). A triangulated two-sphere with
four triangles is the tetrahedron boundary and is not flag. These fixed
subdivisions multiply the linear coefficient and constant size by absolute
constants.

In the replacement cap choose one ordered interior tetrahedron
\((v_0,v_1,v_2,v_3)\). Subdivide the following four tetrahedra successively
at their interior stellar centres, calling the new points \(x_0,x_1,x_2,x_3\)
in order:
\[
 \{v_0,v_1,v_2,v_3\},\quad
 \{x_0,v_1,v_2,v_3\},\quad
 \{x_1,x_0,v_2,v_3\},\quad
 \{x_2,x_1,x_0,v_3\}.
\]
Each step adds three tetrahedra. Only the most recent centre has degree
four: the next step raises the degree of every older centre that it
contains, and never lowers any old degree. Undo the four operations by
removing the unique degree-four vertex each time and restoring its
tetrahedron. Record the restored chambers. Their successive original
vertex sets drop \(v_0,v_1,v_2\) in order, leaving \(v_3\), so the unmarked
output determines the original cap flag with all four vertex names.

The flag determines the location of the entire fixed cap template. Propagate
its local simplicial embedding across all internal faces from the flagged
tetrahedron. The cap's interior dual graph is connected, and the opposite
tetrahedron on each known internal face is unique. Undo the filling using
the template boundary parameterization. The restored ordinary solid-torus
chart has its fixed map to the intermediate target. That map extends in at
most one way across the restored connected source: the image of an ordered
tetrahedron propagates across each face, as branch values lie in the
one-skeleton. This recovers the full covering and the distinguished lift.
Thus even an orientation-reversing isomorphism of two output triangulations
forces the input rooted permutations to agree.

Finally the pairs \(P,Q\) with \(QP=T^{-1}\) are bipartite maps with one face
and a root edge directed from its black end. The root and the face rotation
give exactly the numbering above. In genus zero the connected graph has
\(H+1\) vertices and \(H\) edges, so it is a plane tree. Conversely a rooted
plane tree with \(H\) edges has its unique alternating vertex colouring with
black root, and its rotations give one of these pairs. The depth-first
contour is a Dyck path of length \(2H\), proving the Catalan formula. For
positive genus the same inverse retains all rooted maps; a further
sphere-producing operation is needed to use their larger counts for \(S_N\).

## Retaining a finite marking at linear cost

The same mark can be used in every tetrahedron. Suppose a triangulated
three-sphere has \(n\) tetrahedra, each with an ordered flag and a symbol
from an alphabet of fixed size \(a\). There is an injective construction up
to isomorphism from these records to unmarked three-sphere triangulations
of at most \(C_a n\) tetrahedra. A distinguished root, a coloured subcomplex,
and finitely many orientation flags at its cells can all be included in
such a record. For a face or an edge, record its mark in all incident
tetrahedra using their indicated corner orders. Generalized input may first
be converted to a derived simplicial subdivision of fixed order, recording
the original simplex strata and flag incidences in the small chambers.

Use a compatible barycentric subdivision with no degree-four vertices as
above. Its tetrahedra inside each old tetrahedron can carry the original
information in a fixed finite alphabet: their four vertices have known old
face dimensions, and the chain of old faces specifies a permutation of the
four old ordered corners. These labels reconstruct the old ordered simplices
and their facet identifications. For each ordered small tetrahedron, encode
its label \(j\) by making \(4+j\) successive interior stellar subdivisions
along one nested sequence. Use the four steps above to encode its flag.
Thereafter subdivide a child containing the newest centre at each step,
choosing it deterministically using the flag and the preceding insertions.

In each unfinished old tetrahedron only its last centre has degree four.
All older centres had their degree raised by the next operation and lie
strictly inside their own old tetrahedron. Original vertices retain at
least their initial degrees at every stage. Simultaneously undo every
current last centre, record the restored cells, and repeat while there are
degree-four vertices. Interiors of the restored tetrahedra from distinct
sequences are disjoint. This recovers the mesh preceding the insertions.
The nested cells in each recovered tetrahedron give both its sequence length
and its ordered flag. The finite labels then recover the marked input.
This gives a multiplicative size constant depending only on the alphabet.
The single-cap construction above uses one sequence for
the entire triangulation and has a degree-independent additive marking cost.
