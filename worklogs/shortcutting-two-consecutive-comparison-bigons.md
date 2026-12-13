# Shortcutting two consecutive comparison bigons

Let \(e_1,e_2,e_3\) be distinct true edges joining distinct vertices
\(O,W\) in a closed triangulated PL three-manifold. Suppose a two-face
disk \(D_{12}\) connects \(e_1,e_2\) through its private centre \(p\)
and \(D_{23}\) connects \(e_2,e_3\) through a different private centre
\(q\). Each disk consists of a face on each of its two rails, with
the same two true radii on both faces. The disks meet exactly along
\(e_2\). Suppose their two terminal faces at \(e_2\) bound one
tetrahedral sector \(T\) there. Its four distinct corners are
\(O,W,p,q\).

**Eight extra tetrahedra add a two-face disk between \(e_1,e_3\) and
retain both original disks. The entire cyclic link of \(e_2\),
including every old terminal flag, is untouched.** The new centre
is private. At each outer rail its terminal is immediately adjacent
to the retained terminal of the old disk. Other two-face comparison
disks with distinct private centres remain available.
[Native incidence and sphere check](verify_consecutive_bigon_shortcut.py)

Write \(e_i*p\) for the triangle with numerical side \(e_i\) and
third vertex \(p\). The four faces

\[
 e_1*p,\qquad Opq,\qquad Wpq,\qquad e_3*q
\]

form an embedded disk \(K\) bounded by \(e_1,e_3\). Its two middle
faces are the other faces of \(T\). Replacing the two \(e_2\) faces
of \(D_{12}\cup D_{23}\) by these middle faces gives this disk.
Both interior vertices have triangular links and the two boundary
vertices have interval links. The distinctness of the four material
vertices, the three named rails and the two true radii of each old
disk verifies the characteristic edge and vertex identifications.
The disk misses the open middle edge.

Slit \(K\) and cone its doubled boundary from one new interior
vertex \(Y\). The boundary has eight triangles, so the replacement
uses exactly eight tetrahedra. Slitting a two-sided embedded disk
exposes a sphere, and the cone fills its original ball neighbourhood.
The cones over \(e_1,e_3\) give two triangles forming a new disk with
centre \(Y\). The outer face \(e_1*p\) of the old first disk now has
two copies. Choose the copy on the \(T\) side. It still shares both
true radii with \(e_2*p\). Indeed the old triangle \(e_2*p\) is
in the sector between \(Opq\) and \(Wpq\) on the \(T\) side at
\(p\). Use the same side for \(e_3*q\) and \(e_2*q\).
Consequently both original disks survive. A third old comparison
with a different private centre only meets this replacement at its
boundary rails or tips. In the circular link of each outer rail the
old terminal is replaced by its two copies with the new \(Y\) face
between them. No triangle in the slit contains \(e_2\); the old
tetrahedral occurrences around that edge and the pairings across
their \(e_2\)-faces stay fixed. A separate readout that uses other
radii incident to \(p\) or \(q\) must keep track of their two copies.

## A star can retain all its spokes

Suppose \(e\) is the hub of a star of such disks, with different
outer rails \(l_1,\ldots,l_d\) and pairwise distinct private centres
\(p_1,\ldots,p_d\) in circular order, \(d\ge3\). For each consecutive
pair to be used, require the actual tetrahedral sector above. One
can add every corresponding rim disk \(l_i\)–\(l_{i+1}\), at eight
tetrahedra per pair, without removing a spoke or changing the hub
link. This includes the full rim if every sector qualifies.

For induction, every unprocessed sector still has its original
tetrahedron and hub face pairings. The retained old spoke faces use
the matching radii on the hub side, so their next bypass is again
an embedded four-face disk. None of the new rim disks contains a
previous or future private spoke centre. A later bypass can therefore
meet a previous rim disk only on outer rails or tips. A gap comprising
two tetrahedra with one intervening chamber centre can first be
prepared by a legal 2–3 move on their common hub face. This extra
move preserves both spoke terminals and costs one tetrahedron.

The construction supplies simultaneous short comparisons at adjacent
positions, even at high valence. At a hub, a pair separated by other
live spokes may have no such tetrahedral sector. The construction
alone supplies no lookup bound for an arbitrary sequence of those
pairs.
