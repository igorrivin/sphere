# Two private end windows over an intact cut path

A cut need not duplicate any of the old batch vertices when the two daughter caps can be built on an intact base. The following relative ball replacement gives two separate poles, two disjoint four-vertex end windows, and a bounded strip joining the windows. The cost is linear in the cut path even if the two lists are long. The base, with every old edge and its other incident tetrahedra, is fixed. This strengthens the [split into two cones over a common path](noncrossing-epoch-marks-and-a-cut-disk-charged-only-to-separated-batches.md).

## Merge two cap windows

Write an input free cap as \(u*D\), where \(D\) is a triangulated disk with boundary consisting of an ordered rail from \(a\) to \(b\) and the two sides \(a p,p b\). The pole \(p\) and the cone apex \(u\) are distinct. The two triangles \(upa,upb\) form its end window, a disk with quadrilateral boundary. Suppose two donor balls are glued along a single embedded boundary disk which pairs the corresponding windows, taking \(u,p,a,b\) to their counterparts, and meets each cap in precisely its window. Assume no further identifications on the caps or their bases. The result is a ball. In each paired cap, the combined region is the cone from \(u\) on two base disks joined along \(a,p,b\). This common path is a boundary interval of both bases, so the combined base \(D_0\) is a disk, both rails occur on its perimeter, and the old \(p\) is a single interior vertex. Any previously marked edges and vertices of those bases retain their incidence. The uncut base can also be used as the input of the next local operation directly.

## Split above the base with private poles and separate neutral ends

Let \(a\) be one point of the merged boundary and let \(y\ne a\) be the chosen threshold there. Take a simple edge path \(\gamma\) from \(a\) to \(y\) whose other points are interior to \(D_0\). Its shores \(D_L,D_R\) are disks with actual common subcomplex \(\gamma\). Assume the cone over \(D_0\) is free on its lateral surface. The replacement below is relative to \(D_0\), so any opaque region behind the base keeps its tetrahedra. Replace the free cone by
\[
 u_L*D_L\quad\cup\quad [u_L,p_L,p_R,u_R]*\gamma
       \quad\cup\quad u_R*D_R .
\]
All four vertices on the first factor of the middle join are private and distinct. The middle region is a ball, as the join of two intervals. Attach the two end cones to it along the respective disks \(u_L*\gamma,u_R*\gamma\). The result is a ball whose old base is \(D_0\), with one actual copy of every vertex on \(\gamma\). The lateral surface is a disk and the perimeter of \(D_0\) is fixed, giving the same relative PL ball. The two free cap regions inside it have poles \(p_i\), bases \(D_i\cup(p_i*\gamma)\) and distinct apices \(u_i\). The central part \([p_L,p_R]*\gamma\) retains the true common path. The excess over the old cone is \(3|\gamma|\) tetrahedra, where the length counts edges.

Give each cap two fresh neutral endpoints \(a_i,b_i\) for \(i=L,R\). Layer a single tetrahedron \(u_i p_i a a_i\) on \(u_i p_i a\) and one \(u_i p_i y b_i\) on \(u_i p_i y\). This extends its base by two triangles. The old \(a,y\) lie on the extended rail, and may be treated as spent or assigned to designated shores for counting. Its new window
\[
                  W_i=(u_i p_i a_i)\cup(u_i p_i b_i)
\]
has four private vertices. In particular \(W_L\) and \(W_R\) are disjoint even at their vertices, while data on the base path still have the same true identities. Exactly four tetrahedra purchased this separation.

There is a material strip of three boundary faces
\[
          (a_L,p_L,a),\qquad(p_L,p_R,a),\qquad(a,p_R,a_R).
\]
It is a disk meeting each \(W_i\) in its edge \(a_i p_i\). The two windows plus this strip form one embedded seven-triangle disk. A second choice runs through \(y\), using \(b_i\) in place of \(a_i\); it attaches to the other end of each window. The two strip interiors are disjoint and share the edge \(p_Lp_R\) between their middle triangles.

The joining disk can be made to meet the two caps **only in their windows**, including lower-dimensional cells. Cap the three-face strip through \(a\) by coning it from a fresh vertex \(g\), adding three tetrahedra. Its boundary path \(a_L,p_L,p_R,a_R\) now supports the three exposed triangles of the fan from \(g\). Choose these three triangles as the new strip and leave the two remaining cone faces (those containing \(a\)) out of the joining disk. The new strip meets the left cap exactly in \(a_Lp_L\) and the right cap exactly in \(p_Ra_R\). All its other vertices and edges are outside the open caps, including their old bases. The new seven-face disk therefore glues two corresponding pairs of caps between independent donors without identifying any old station of the common path. Both cap pairs merge by the preceding window lemma. This pays \(3|\gamma|+7\) tetrahedra over the initial cone for a split with this joining disk.


In the growing hierarchy the new windows must be attached to windows descended from **other** slots as well. Disjoint private windows prevent a spurious identification of their poles. Gluing solely along the separate windows would attach multiple disjoint disks between the same two donor balls. It needs a single embedded connecting surface with compatible base incidences to keep the ambient ball and to repeat the operation. The local three-face strip only supplies that connection for sisters. Its presence does not supply a uniform arrangement of the other strips, or settle the number of sphere triangulations.

The [native verifier](verify_private_cap_windows.py) compares donor cut paths of four different pairs of unequal lengths up to twelve. It takes a second cone on the old base as a fixed filling, checks the identity of its path vertices and the exact tetrahedron count, and pairs the seven physical faces between two donors. Regina recognizes all four mergers as balls and their capped triangulations as spheres.
