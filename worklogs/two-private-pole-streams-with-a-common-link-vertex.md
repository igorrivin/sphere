# Two independent streams of private poles with a common vertex in the link

For any positive integers \(n,m\) there is a triangulation of
\(\#^{n+m}(S^1\times S^2)\) with \(282(n+m)+6\) tetrahedra and two
distinct edges \(f,g\) from \(O\) to \(x\). On \(f\) there are two
specified faces \(OxG_i\) for each of \(n\) distinct private vertices
\(G_i\); on \(g\) there are another two per job for \(m\) different
vertices. The \(2(n+m)\) directions \(OG_i\) in these faces are all
distinct, including the two directions belonging to the same job. In
the sphere \(\mathrm{lk}(O)\), every one of these directions is adjacent
to a single common vertex, the direction of one true edge \(OW\).
Thus any two chosen gate directions have a two-edge walk through this
vertex, regardless of their positions around the numerical edges.
[Incidence verifier](verify_private_poles_at_a_common_link_vertex.py)

## The spare station

Take the 274-tetrahedron pair sphere from the private-pole construction
and use station 4 on each row. Write \(O=q\), \(x=v\). In each row there
is exactly one ordinary \(qvW\) face at this station. Its incident
tetrahedra are \(qvWG_i\) and \(qvWU_i\) with four distinct vertices
each. Their indices are 33 and 34 in the source row and 125 and 126 in
the target row. Subdivide their interiors by one stellar subdivision
each. The two children on \(qvW\) have distinct new fourth vertices,
and share precisely that face. Declare them the incoming and outgoing
seam tetrahedra, choosing the two opposite signs of the ordered
corners \((q,v,W,\text{new vertex})\). The source seams and the target
seams are disjoint. The other external faces of the old \(G_i\)
tetrahedron persist. In particular the selected \(qvG_i\) face and
the \(qWG_i\) face have the same true \(qG_i\) edge.
[Private-pole pair sphere](geometric-surgery-on-private-book-poles.md)

Put the source and target rows of each job consecutively and take
connected sums along successive seam tetrahedra, matching the ordered
corners. Within a job the source-to-target join removes disjoint
tetrahedra from the same sphere and gives an orientable \(S^1\times
S^2\). The remaining incoming and outgoing tetrahedra are embedded and
share the surviving \(qvW\) face. The joins between successive jobs are
ordinary orientation-compatible connected sums. This sequential order
also describes the construction when two deleted seam tetrahedra in
the final table share a face. A surviving outside face is attached by
following the whole chain of matched and removed faces.

At a seam join the local links of an identified boundary edge are
spliced at the two open tetrahedral sectors. Hence their circular
lists concatenate and their degrees add with two subtracted. The
selected true \(qv\) and \(qW\) edges are identified on every join.
The selected \(qG_i\) edges and the vertices \(G_i\) have no incidence
with the seam tetrahedra and retain their distinctness. In a single
subdivided job the two row degrees at \(qv\) are 42 and 40, and both
have degree 5 at \(qW\). A stream of \(n\) jobs uses \(2n-1\) joins, has
\(282n+2\) tetrahedra, \(qv\) degree \(78n+2\) and \(qW\) degree
\(6n+2\). One \(qvW\) face survives between the two unused end caps.

## Joining two streams

In each stream insert a 0–2 pillow along that surviving \(qvW\) face
and its neighbour on the numerical edge in the end cap. This makes a
short numerical edge of degree two and leaves the specified \(qvG_i\)
faces on the long edge. The new short and long tetrahedra each have
distinct corners \(q,v,W,Z\), where \(Z\) is the centre of the old
stellar subdivision in the end cap. Both use the original true \(qW\)
edge. Join the two streams by deleting their short tetrahedra and
matching \(q,v,W,Z\). Orient the two independent streams compatibly for
this connected sum. This identifies the two hub edges, with degree
\(6(n+m)+6\), and leaves the long numerical edges distinct. All
selected \(qG_i\) directions and their two supporting faces survive.
The fixed stellar constructions, pillows and seam sums account for the
stated size.

The linear cost here is the cost to build the two initial streams and
all the indicated paths. Using a two-edge link walk as part of a cut
requires the cut's position relative to the other faces at \(OW\).
Even a simple proper spanning arc from the outer to the inner rim of
an annular panel can split the common edge: after slitting the panel,
the two copies of that arc combine to a transverse meridian of its
former regular neighbourhood. Their difference has winding number one
in a solid-torus filling whose meridian is the longitudinal core of
the panel. The filler alone then provides no bigon identifying these
two copies. This leaves open both a reusable common hub through the
surgeries and the cost of preserving the recorded pairs in \(S^3\).
[Annular interface and its filling slope](three-face-binding-disk-and-six-port-fusion.md)

## A three-sphere with one gate per job

Instead use only the source row of each copy of the subdivided pair
sphere. Leave the entire target row in its original copy. Join the
source rows in order. All \(n-1\) joins of an \(n\)-job stream are now
connected sums between different spheres, so the stream is a sphere.
The source \(qv\) edge has degree 42 and its \(qW\) edge has degree 5
before any join. The stream therefore has \(284n+2\) tetrahedra,
numerical degree \(40n+2\), common-edge degree \(3n+2\), and one
specified gate and wing per job. Splitting the spare and joining two
such streams as above again takes a connected sum of two spheres.

The resulting \(S^3\) has \(284(n+m)+6\) tetrahedra, long edges of
degrees \(40n+2,40m+2\), and one true \(qW\) edge of degree
\(3(n+m)+6\). Its \(n+m\) private gate directions are pairwise
distinct and all adjacent to this one vertex of \(\mathrm{lk}(q)\).
In each copy only its active source gate is counted. The construction
provides an initially unpaired sphere host. It supplies no matching of
its labelled jobs. The verifier checks the final true incidences for
both versions and independently recognizes the three-job single-row
output as a sphere.

## A choice among \(nm\) embedded disks in the sphere host

In the one-row construction, label the gates on \(f\) by \(i\) and those on \(g\) by \(j\). For **every** \((i,j)\) the sphere contains an embedded disk of six existing triangles bounded by \(f\cup g\) whose two halves identify those particular gates. These disks all exist in the same triangulation of \(284(n+m)+6\) tetrahedra.

In a selected gate's old tetrahedron \(OxWG_i\), the faces \(OxG_i,OWG_i,xWG_i\) survive its stellar subdivision. Their union is a triangular disk with boundary the gate edge, \(OW\), and \(xW\). Its interior vertex is \(G_i\). All seam identifications match both \(OW\) and \(xW\), and the final pillows preserve these true edges on both rails. Thus a disk from the first rail and one from the second meet exactly along \(OW\cup Wx\). They have different third boundary edges and distinct private interior vertices. Their union is the stated embedded bigon. The check constructs each such surface from the actual face maps and checks its boundary and the injectivity of its vertices.

There are two further disks of two faces each. The retained long tetrahedron on either rail has corners \(O,x,W,Z\) with the same \(W,Z\) in both tetrahedra. Their two \(OxW\) faces form a disk bounded by \(f\cup g\), as do their two \(OxZ\) faces. The interiors of these last two disks are disjoint. Using a six-face disk for a cut can split the common edges used by the other choices. The \(nm\) choices count available individual disks before a cut. A sequence recording a matching would also have to retain or rebuild these incidences after each use.

In this host a fresh vertex cannot duplicate the role of \(Z\) in the two opposite angular gaps while retaining the original \(OxZ\) faces. In \(\operatorname{lk}(O)\), two distinct edges from the direction \([OW]\) to a fresh direction \([OZ']\) form a Jordan curve. Suppose the new direction differs from both rail directions, the original \([OZ]\), and every gate direction. There is a connected subgraph disjoint from this curve containing both rail directions and every gate direction: use the path \([f],[OZ],[g]\) supplied by the two cap faces and the paths from the rails to the gates supplied by the station triangles. That subgraph lies on one side of the curve. Every gate-to-\([OW]\) link edge therefore approaches \([OW]\) from that same side. One of the two circular intervals between the proposed new edges contains no gate rays. This controls adding fresh parallel backups to this particular host with its original cap faces intact.
