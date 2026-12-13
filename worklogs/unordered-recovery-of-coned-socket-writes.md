# Recovering the matching without knowing the order of the writes

Let a rooted numerical edge carry the two banks of the socket construction. A
write uses one original ear from each bank. It cuts a two-edged disk with those
two ear faces at its ends and fills each side with the cone over the disk
completed by a two-triangle cap. The two cap bases on each side are joined. The
receiver then performs its three local resets. The lemma below applies to
completed histories that use every slot once, with either bank processed in
arbitrary order. A disk can pass through the centre of a previous cone.

Use the following finite marks. Distinguish original source and target ear
tetrahedra, with their local corner order $O,x,W,G$. Distinguish a gate cone
tetrahedron and its apex corner, and give its two cap tetrahedra per shore a
separate colour. Mark one corner occurrence at each numerical slot and root
and orient their cyclic order. These marks use a fixed palette independent of
the number of jobs. In particular there is no mark shared by all tetrahedra
of one particular job.

**Recovery lemma.** The final marked facet pairings determine which original
source was joined to which numerical target. They admit an inverse that can
choose any presently complete pair of cones. For a fixed number $N$ of
tetrahedra, forgetting the marks costs at most $\exp(O(N))$, including the
choice of numerical root and orientation.

The hypotheses on the marks have concrete geometric content.

* The original source or target ear consists of two tetrahedra joined on
  $OxW$ by the identification of their displayed corners. Each raw source
  has a true $G$ tip on its numerical slot. Its mate is identifiable among
  marked source tetrahedra by the same true private $Ox$. Different sources
  keep distinct private $Ox$ edges. After its write no further write or
  reset uses either original end face. Only spent **target** tips and previous
  cone tips can be internal bridge centres.
* The outer reset uses $OuW$. The two small coned resets use $uWZ$ and
  $xWZ$, with receiver-private $u,Z$. They use none of the gate facet
  occurrences, even when they share an edge with a gate. Their facets omit
  every original registration tip $G$. After removing the gate insertions,
  the vertex identifications on those tips are therefore exactly as in the
  initial stock. On each original target ear at least one tip is on its own
  numerical slot, and every tip of that ear occurring on the clock is on
  that same slot.

Here and below, an occurrence means a particular face of a tetrahedron.
Sharing a vertex or a true edge does not identify two such occurrences.

## Recovering one pair of cones

The two source tetrahedra of a job give one starting triangle in the link of
each of the two putative cone apices. Match these triangles using the original
source corner order. Follow facets through each apex, propagating the
identification of ordered triangles. A lateral facet meeting another gate's
base is an outstanding later cut. The job can wait. Once this traversal closes
on both sides through lateral facets, and the two cap bases on each side are
paired, the two whole triangulated link spheres have been found. The match is
unique: a specified map of the three corners of one triangle determines its
extension across every dual edge. The connected link is the intrinsic
triangulated sphere used to fill that shore. This argument allows different
directions at the same ambient vertex.

Save the two marked target half-tetrahedra at the other end. The original
target *face* is distinguished from a bridge that merely visits a flank of
the same tetrahedron. Erase the two conical pieces and restore the gluing
across each of their corresponding outer bases. Compose the actual corner
permutations. Directly adjacent outer bases of pieces can be traversed on
the way to a surviving facet.

## Why the order of deletion is immaterial

There is an exact description using paths of facet occurrences. Start with a
separate two-end path for each original facet pairing. When a gate cuts one
pairing, insert the two new outer base occurrences into that path. The middle
interval records which opposite-shore bases heal each other and how their
three corners correspond. The two outside intervals are the actual new facet
pairings. Each new lateral gluing and each cap-base gluing starts a separate
two-end path. Later cuts subdivide these paths in the same way. The receiver
resets take place on their own original facets; equivalently, for this
description they can all be installed before inserting the gate bases. This
is an assertion about facet pairings, so intermediary tables need not be
manifold triangulations.

Consequently a lateral occurrence adjacent directly to a lateral occurrence
has reached its original mate. A surviving cut along its gluing instead
presents an outer base. A complete component found by the traversal is
therefore one original cone: if a cut isolated any of its triangles, the
connected original cone link would present a blocked lateral facet on the
boundary of the part visited. All restored corner maps are the true maps of
that gate. Deleting its matched base occurrences shortens paths, with the
gluing on the combined interval equal to the composite along the path.
Such deletions commute, including when retained pieces have adjacent outer
bases. A lateral or cap path discarded with a complete piece already has no
intermediate outstanding base on it. The latest remaining job in the
original chronology is always available. Every choice of a complete job
therefore leads to full recovery.

Finally compute vertex equivalence directly from the surviving facet
pairings. Compare the saved target corners to the numerical marks. This last
step works even if a spent target's original $G$ was split while another
gate used it. Roots and local flags have only exponentially many possibilities
on an unmarked $N$-tetrahedron complex. The result counts distinct
matchings; two processing orders for the *same* matching need not yield
different outputs.

The pure facet-table decoder and the native construction can be run with
arbitrary prescribed permutations. The decoder receives the final table,
the clock read around its final numerical edge, and the four unnumbered
colour classes. Neither the path lengths nor an input processing order are
passed to it. [Decoder](verify_unordered_cone_decoder.py) ·
[Construction](verify_coned_socket_history.py)

## What the link of one pole already records

For this specific family a single decorated planar map determines the entire
matching. Consequently at most $C^N$ different matchings can be realized by
its completed histories with at most $N$ tetrahedra, even if the order of the
sources and the routing choices can be chosen separately for each matching.
This assertion counts **matchings**.

To see this, retain the link of the common pole $O$. Every routing triangle,
both added cap triangles, and every tetrahedron of each gate cone contain
$O$. Each contains just one occurrence of $O$. In the sphere used as the
base of a cone, the link of $O$ is a circle. In the ambient link of $O$ the
new triangles on that shore therefore form a wheel centred at the direction
of the new edge from $O$ to the cone apex. The two original source
half-triangles can be grouped without knowing their source number: their
marked $Ox$ corners are the same vertex of the link, and different sources
have distinct private $Ox$ directions.

Starting from the known source edge in each wheel, follow the cyclic order
about its marked centre in both directions. These radial edges correspond
exactly to the cone's lateral facets that contain $O$. A lateral facet
opposite $O$ cannot be cut in a later routing disk because every face of
such a disk contains $O$. The receiver resets use only their own original
face occurrences. Thus an outstanding lateral cut is visible at a radial
edge, where a later cone presents its base. The two cap bases on each shore
are also visible: they give the paired outer edges of the two marked cap
triangles, opposite the centre of the wheel. The source edge with ordered
ends gives the unique correspondence on the two cyclic lists. In the
three-dimensional disk isomorphism all triangles and all their bases occur
in these lists. Smoothing the corresponding outer edges in the link is
therefore the projection of the genuine facet-table operation. The same
availability and commutation argument recovers all writes, retaining the
anonymous source and target triangles of each.

Afterwards the resulting link is the same fixed reference table for every
matching of the two banks of the given size. It remains to show that one
rooted component identifies every relevant triangle. Before any write, the
only edges of the $O$ link at which a receiver reset can change a gluing
are the two projected outer faces $Ou_iW$ per socket. The other two resets
omit $O$ and introduce no tetrahedron containing it. At socket $i$ the two
outer faces run from the same private direction $Ou_i$ to the common long
$OW$ direction and to the private short $OW_i$ direction, respectively.
Indeed the two original $OxW$ banks lie on opposite daughters of the socket
diagonal $OW$. The adjacent guard ear tetrahedron isolates the short guard
sector there; all later guard slots stay on the long edge. Subdividing the
socket's single $Ox$ edge at the private $u_i$ gives the two displayed
outer faces on these same daughters. The union of their projections is
the tree with branches $OW$–$Ou_i$–$OW_i$. The dual graph of the original
link triangles stays connected when crossings of those tree edges are
forbidden: a small regular neighbourhood of an embedded tree in the
sphere is a disk with connected complement. Thus the unchanged dual
adjacencies alone connect every source and target triangle to the
permanent numerical root after all gate wheels are removed. A rooted flag
of a connected triangulated surface determines an isomorphism to the fixed
reference table by propagation across facets. This identifies all the
saved triangles, and hence all numerical partners.

The final link is a triangulated sphere with at most $4N$ triangles and
a fixed palette on flags. Rooted planar maps with this many triangles have
an exponential count: choose a plane spanning tree, record the ordered
half-edges in its corners, and pair the remaining half-edges without
crossings in the disk obtained by cutting the sphere along the tree.
The tree, the placement in its corners and the noncrossing pairing each
have exponential counts in the number of edges. The finite colours and
root contribute at most another exponential factor. The conclusion concerns
this single-pole gate and these receiver resets. The three-dimensional
decoder above also applies when separate geometric channels preclude this
projection, provided its stated facet and registration hypotheses hold.
