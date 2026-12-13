# A unit-framed annulus at a private reset disk

Let four distinct true edges \(b,a,c,d\) join distinct material vertices
\(O,x\). Suppose the consecutive bigons \(D_{ba},E_{ac},D_{cd}\)
form an embedded PL disk. The bigons have disjoint interiors and meet
along precisely their indicated seams, including in the links of
\(O,x\). The four-edge order is the one used in the six-port
replacement. Assume that \(E_{ac}\) is the two-face bigon with a
private interior vertex \(P\). Its two faces are distinguished by their
boundary edges \(a,c\).
[Six-port filling and its forced slope](three-face-binding-disk-and-six-port-fusion.md)

There is an annulus \(E'\) with outer boundary \(a\cup c\), with either
chosen unit framing relative to the original disk longitude. Its inner
boundary is an unknot in a ball. The two original end disks attach to
\(E'\) to form an embedded annulus. The original sectors at the open
edges \(a,c\) and their incident corner germs at both ends can be
retained; the changed part of the corner lies strictly between these
germs. The full original face on \(c\) can be included in \(E'\).

For a uniform bound on the tetrahedra, it suffices that the following
local data have bounded complexity. In the vertex link
\(L=\mathrm{lk}(O)\), the corner of \(D_{ba}\) is an embedded arc
\(A\) from the direction of \(b\) to that of \(a\). The closed star
of this arc, counted with triangle occurrences, is the required local
bound. More generally one may supply a bounded triangulated
neighbourhood of the arc, together with its interface to the adjacent
triangles. The short edge \(a\) itself should have bounded degree. Only
the tetrahedral corners above this patch and the bounded neighbourhood
of the \(a\)-face of \(E_{ac}\) are required. The estimate is
independent of the valences of \(c,d\). Any extra flags that must
survive as entire original triangles must avoid the modified patch or
be explicitly part of its relative boundary.

## Change the corner at one vertex

In \(L\), write \(C\) for the disjoint arc from \(c\) to \(d\)
supplied by the other end disk. The corner \(\eta\) of the original
middle bigon joins \(a\) to \(c\); it goes through the direction of
\(OP\). Take a small regular neighbourhood \(U\) of \(A\), disjoint
from \(C\) and \(OP\). It meets \(\eta\) just in an initial arc by
\(a\). Choose a collar of \(\partial U\) so that this initial arc
traverses it once, and make one Dehn twist in that collar in either
direction. The new arc \(\eta'\) is embedded, it agrees with
\(\eta\) near its endpoints, and it stays disjoint from \(A,C\)
except at its designated endpoints.

Use a thin one-sided PL ribbon along the simple closed curve
\(J=a\cup c\). Along each open edge take the inward side supplied by
the original disk. At \(x\) keep the old corner. At \(O\) use the
sector coned over \(\eta'\). To see the ribbon is embedded, choose
disjoint small vertex balls about \(O,x\). The coned corner disk in
each such ball meets the edge strips just at its two ends. In the
open-edge product neighbourhoods use the old strips. The free rim of
this collar is \(K\); the other rim is \(J\). The old germs at the
ends make the joins consistent. The collar is disjoint from the
interiors of the two end disks by the disjointness of the link arcs
and the unchanged strips away from \(O\).

One may make this construction only on the triangular \(a\)-face of
the bigon. Use the boundary of that face for the initial ribbon,
leaving its two sides \(OP,xP\) untouched and using the old corner
at \(P\). At \(O\) the changed arc now ends at the direction of
\(OP\). Attach the entire old \(c\)-face along \(OP\cup Px\).
The resulting surface is again an annulus. This version keeps the
\(c\)-face and avoids introducing a vertex on either long numerical
edge. It also shows the distinction between the change to the corner
at \(O\) and a rotation of the open-edge sector along \(a\).

Let \(K_0\) be the inner boundary made with the original corner. Its
linking number with \(J\) is zero since it comes from the original
disk. The change to its class in the complement of \(J\) is, up to
sign, one copy of \(\partial U\) on the small link sphere about
\(O\). Indeed the old and new corner paths coincide outside the
twisting collar, and in that collar their difference is one turn.
The small disk on the \(A\) side of \(\partial U\) meets \(J\)
exactly once, at its \(a\) direction. Thus
\(\mathrm{lk}(K,J)=\pm1\). The same small disk meets the closed path
\(a-b\) twice with opposite signs and misses \(c-d\), as required by
the two end disks. Since \(J\)
bounds the original bigon and \(K\) is isotopic to it along an
embedded annulus, the core is an unknot. The solid torus
neighbourhood of the annulus lies in a ball. Its
unknotted core lies in the interior of a ball, and an ambient isotopy
shrinks the solid torus into any sufficiently small neighbourhood of
that core. Pull the ball back by this isotopy.

The framing of the whole three-panel annulus along its inner rim is
the same as that of \(E'\): the two end disks attach outside a collar
of that rim. Its mixed six-port filling is therefore unit surgery on
an unknot in a ball. It preserves the initial ambient manifold.

## Relative size and markings

The support in the link can be taken in a subdivision of the closed
star of \(A\), with the two end arcs and the \(OP\) direction
distinguished. Split corners and sectors only inside the patch. A
single twist has bounded PL complexity in each bounded-size chart.
Cone the resulting corner sectors in the tetrahedra at \(O\), and
extend across the adjacent ordinary ribbon pieces. This can equally be
done by relative triangulation. The boundary conditions include all
unaffected old faces, the open-edge seams and the fixed \(c\)-face;
on the two end disks a relative subdivision is allowed away from
these protected faces. The twist is stationary near the two numerical
edge germs, so the old numerical edges can be kept as single edges.
For any fixed bound on the patch, there are finitely many such
tetrahedral corner tables with distinguished faces. Triangulating one
PL representative relative to its boundary for each gives a uniform
constant. Boundary identifications in a generalized triangulation
are imposed after agreeing on the common face charts. No star of a
remote numerical edge needs to be subdivided.

For example a two-face end disk through a private interior vertex
\(Y\) has corner arc \(b,OY,a\). Bounded degrees for \(a,b,OY\)
give the stated bound. A longer disk of bounded face count can still
have an interior corner direction of large degree; in that case its
star must be accounted for. The linking issue is also distinct: a
twist confined just around an interior point of \(a\) adds a
meridian of \(a\) alone. It has nonzero pairing with \(a-b\) and
therefore cannot leave an attached spanning disk for \(a-b\)
disjoint from \(K\). The corner turn above encloses both directions.

A protected old link edge which exits the twisting collar may be
crossed by \(\eta'\), even though the direction at the numerical
edge itself stays fixed. Such a face may have to be subdivided. The
construction gives the unit-framed replacement for an isolated
bounded source patch. It does not identify a persistent pair of
recorded numerical flags through a sequence of these replacements.
