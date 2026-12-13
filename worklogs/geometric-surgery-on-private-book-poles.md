# A dual sphere for every private book pole

For each permutation of \(n\) letters there is a triangulation of
\(\#^n(S^1\times S^2)\) with \(270n+2\) tetrahedra. One material edge orders
\(2n\) stations and two material edges per pair display the permutation.
A choice of either of two poles for each pair gives a geometrically dual
surgery curve. Resolving curves at the chosen poles and performing framed
surgery gives a three-sphere with the full marked permutation. If a relative
tangle in the pole balls costs \(t\) tetrahedra, the resulting sphere costs
\(O(n+t)\). The construction below gives \(t=O(n\log(2n))\) for every
permutation. On factorially many permutations, \(t=o(n\log n)\) would give a
superexponential lower bound.

## The constant sphere with two rows

Start with two disjoint eleven-station, two-direction books. In each, use
0–2 moves on the numerical edge \(qv\) at the pairs of stations \((6,7)\)
and \((9,10)\), starting the indices at zero. In each pillow use the new
tetrahedron on the main numerical edge as a seam tetrahedron. In the
source book apply the four-site packet at \((A,D,R)=(2,3,1)\); supply its
fourth site \(B=2\) from the target book. Use the packet with second
auxiliary \(U\) and the two-face cap at the source. The relative face table
applies before identifying any source corner with a target corner.
[Four-site packet](four-station-receipts-and-relative-filling-slopes.md)

The resulting closed triangulation \(C\) has 274 tetrahedra. The finite
check below verifies sphere recognition and the following characteristic
incidences. Its vertices \(q_s,q_t\) are distinct, as are \(v_s,v_t\). The
two copies of \(G\) agree, as do the two copies of \(U\). Each row has two
embedded seam tetrahedra meeting exactly along its true \(qv\) edge. The
source seam tetrahedra have vertex sets disjoint from those of the
target seam tetrahedra. Their only pole vertices are their own \(q,v\).
Each station \(R\) or \(B\) has its numerical triangle at its own row's true
\(qv\). Around this edge the incoming seam, outgoing seam and station occur
in the same oriented cyclic order for both rows. The true degree-two
edges \(RA,AB\) are disjoint from the seam tetrahedra. The edges from
both \(q_s,q_t\) to \(G\) exist, as do those from \(v_s,v_t\).
[Executable port and recognition check](verify_private_pole_surgery_ports.py)

Take \(n\) copies and arrange the source rows in input order, followed by
the target rows in output order. At each successive pair of rows remove
the outgoing and incoming seam tetrahedra and identify their boundaries
by an orientation-reversing map matching \(q\) to \(q\) and \(v\) to \(v\).
The oriented link circles at the numerical edges splice at their seam
sectors. Following the common arc that contains the station in each row
reads the two banks in order, up to reversal and choice of start. This
uses \(274n-2(2n-1)\) tetrahedra.

## The reducing spheres and the surgeries

In a copy of \(C\) let \(N\) be a small regular neighbourhood of the union
of the two closed source seam tetrahedra. Each tetrahedron collapses
onto the shared edge relative to that edge. Their union is collapsible,
so \(N\) is a PL three-ball. Its complement in \(C=S^3\) is also a ball
by PL Schoenflies. Choose \(N\) to miss all target seam tetrahedra and the
entire receipt \(RAB\). For each of the four indicated edges at \(G\),
truncation in a small star at its endpoint suffices. The arcs
\(q_sGq_t\) and \(v_sGv_t\) cross \(\partial N\) exactly once each, on
their source edge. The source and target row axes lie respectively
inside and outside \(N\). All of this occurs in one fixed finite pair
chart and has constant subdivision cost there.
[Hudson, *Piecewise Linear Topology*, regular neighbourhoods](https://webhomes.maths.ed.ac.uk/~v1ranick/surgery/hudson.pdf#page=62)

The spheres \(S_i=\partial N_i\) miss every seam used for splicing and
remain pairwise disjoint. Cut them and cap each copy before making the
seam identifications. This produces two separate three-spheres from
each \(C_i\), each with the two seam tetrahedra of just one row. Now the
seams form a path on the \(2n\) rows. Successive connected sums along
that path give \(S^3\). In particular the original manifold is
\(\#^n(S^1\times S^2)\), and the \(S_i\) form an actual complete system
of reducing spheres.

After splicing, \(q_sG_iq_t\) and \(v_sG_iv_t\) become two-edge loops.
Choose one per \(i\). The different loops meet only at their shared
choice of pole. Subdivide the common numerical edge twice. Read the
station triangles on its middle subedge, which has neither pole as an
endpoint. Take small balls at \(q,v\) disjoint from this middle edge,
its station triangles, \(RAB\) and all the \(S_i\). Replace the radial
parts of the loops in these balls by any system of disjoint properly
embedded arcs with the prescribed pairing. The resulting circles are
disjoint and meet \(S_j\) in exactly \(\delta_{ij}\) points. This holds
with any knotting of the arcs in the balls.

Use the \(S_i\) as the belt spheres of the \(n\) four-dimensional
1-handles on a 4-ball; the preceding cut-and-cap argument gives this
identification. A framed 2-handle along each resolved loop meets its
own belt sphere transversely in one point and misses the others. The
handle cancellation theorem removes all \(n\) pairs. The boundary after
these surgeries is \(S^3\). The material paths \(RAB\) and their ordered
station triangles survive because the surgery tubes miss this finite
readout. [Handle cancellation theorem](https://web.ma.utexas.edu/users/gdavtor/notes/4manifolds.pdf#page=11)

## Relative cost of resolving the attaching link

Count the tetrahedra in relative triangulations of the two pole balls
which contain the chosen tangle arcs as one-dimensional subcomplexes.
Call this count \(t\). Truncating the poles and stellar subdividing the
numerical edge twice cost \(O(n)\) tetrahedra. The remaining exterior
parts of the curves use bounded-valence edges and private corners of
the pair charts. Subdivision gives disjoint regular neighbourhoods of
the resolved curves with \(O(n+t)\) total boundary flags. A longitudinal
section of each tube follows its successive segments once. Within each
corner or segment block the section can traverse its triangulated
annulus using at most a constant times the number of flags of that
block. This supplies \(O(n+t)\) total subdivision work to make all sections
simplicial, relative to the readout. Attach a 2-handle along the annular
neighbourhood of each section, then cap the resulting sphere boundary
with a ball. Triangulate these handles and caps by coning their boundary
polygons and spheres. The total is \(O(n+t)\).

Here is a uniform relative bound for an arbitrary prescribed pairing on
a triangulated sphere with \(O(n)\) faces and at most \(2n\) terminals.
First put the terminals on a simple PL circle in \(O(n)\) flags. Take the
boundary of a thin neighbourhood of a spanning tree in the surface
one-skeleton. At each terminal bring the frontier to that vertex and
back through one sector between its incident tree directions. The
modifications are disjoint and use \(O(\deg x)\) flags at vertex \(x\).
A collar extends this subdivision over the original boundary in linear
size, carrying the terminals along disjoint vertical intervals.

Use nested spheres with a copy of the resulting circle, marked with a
cut point away from the terminals, on each level. A stable binary
partition of the terminals costs \(O(n)\) tetrahedra in one shell.
Take two annuli both spanning the two circles, with disjoint interiors,
pushed slightly to opposite sides of their product annulus. Put each
of the two monotone families of arcs in its own annulus. After opening
along the cut point each is a disk with disjoint noninterleaving arcs
and has a triangulation of linear size relative to its circles. The two
outer components of the shell cut along the annuli are balls. The
middle component, with its boundary corners rounded, is a solid torus
of the form \(S^1\times D^2\). Its transverse disk at the cut point has
constant boundary length. Cut there, cone the resulting triangulated
ball boundary, then reglue the disk. The complete shell has linear
size relative to its level spheres. Use identical triangulations for
successive copies of each level sphere.

Give both endpoints of a pair its pair number. Stable binary partitions
on successive digits from least to most significant put equal numbers
next to one another in \(O(\log(2n))\) shells. Join these adjacent
endpoints in the innermost ball with disjoint arcs in a disk and cone
on the two sides. Thus \(t=O(n\log(2n))\). If a factorial subfamily has
cheaper relative resolutions, the two pole balls may be chosen
independently and their costs added. With \(N=o(n\log n)\) on such a
subfamily, marking the three receipt roles, the oriented root of the
numerical edge and its incident triangles costs at most \(e^{O(N)}\).
Consequently the logarithm of the resulting unmarked sphere count,
divided by its size bound, is unbounded along a subsequence.

## What the disjoint disks give after drilling

The topology can also be checked entirely in three dimensions. Remove an open tube about each of the \(n\) resolved loops. Each \(S_i\) becomes a proper disk \(D_i\) in the exterior \(X\), with boundary the meridian of the tube. Cut \(X\) along these disks. Equivalently, cut the original manifold along all the \(S_i\) first. After capping its \(2n\) sphere boundaries the result is \(S^3\). Each cut loop gives a single arc joining its two distinct cap balls. The unions of the two cap balls and a tube along the joining arc are disjoint three-balls, one per pair. This identifies the cut-open \(X\) with \(S^3\) minus the interiors of those \(n\) balls. Arbitrary knotting before the cuts is allowed in this argument.

To recover \(X\), attach a single one-handle with both feet on the boundary of the same ball hole for each \(i\). A collar of that sphere together with its handle is a solid torus with an open ball removed, with meridian \(\partial D_i\) on its torus end. Thus \(X\) is the exterior of the \(n\)-component unlink. Every slope intersecting \(\partial D_i\) once caps this punctured solid torus by a punctured \(S^3\), as the two solid tori have meridians meeting once. This proves the sphere conclusion for every choice of such slopes. In the filled manifold the \(n\) new core circles bound disjoint disks. Extend each \(D_i\) by the annulus from its boundary longitude to the core of the filling torus.

For a numerical threshold, suppose that for infinitely many \(n\), at least \(\exp(cn\log n)\) permutations admit a joint resolution with
\[
                   t\le C\,n\log n/\log^* n .
\]
Then there are unbounded sizes \(N\) with \(\log S_N\ge c' N\log^* N\). Indeed the size budget \(M=O(n+n\log n/\log^* n)\) costs \(O(M)\) bits for all finite markings and \(O(\log M)\) more to select an exact size. The remaining logarithmic count is at least \((c/2)n\log n\) for large \(n\). Since \(N\le M\) and \(\log^* M\le \log^* n+O(1)\), this gives the inequality. The uniform sorting construction above supplies the larger \(O(n\log n)\) budget.
