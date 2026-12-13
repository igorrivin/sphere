# Which address a split-axis disk must cross

In the first off-axis station write, a six-face disk does span the two physical edges from \(G\) to \(W\). Its intersection with the written chord and the chord’s address is odd. This determines which data a relative flattening must change, independently of its tetrahedron budget.

## The six faces

Start with \(C_4*C_n\), with axial vertices \(q,G,W,X\) in that cyclic order. Let \(u,a,v\) be consecutive stations and \(b\) a distant target. Use the off-axis writer with its length-two return \(a,W,b\). Denote the resulting pair of \(GW\) edges by \(e_1,e_2\), and their union by \(\gamma\). In the tested fixture the following six actual facets form an embedded disk \(K\):

\[
GWu,\quad Guv,\quad GvW,\quad Wua,\quad Wav,\quad uav.
\]

The first three give the path from the direction of \(e_1\) to that of \(e_2\) through \(u,v\) in the link of \(G\). The last three supply the remaining side. The boundary is the two-edge circle \(\gamma\), the interior vertices are \(u,v,a\), and the link paths at the boundary vertices run through \((u,v)\) at \(G\) and \((u,a,v)\) at \(W\).

For a reproducible instance, use the [off-axis writer](verify_off_axis_pair_writes.py) with `seed(20)`, guards at zero-based offsets 2 and 4, source at 3, target at 14, and fresh label −1. The six facets above each have a unique physical triangle. Their representative tetrahedron/facet pairs, in the displayed order, are \((22,3),(81,0),(24,3),(42,1),(43,1),(84,0)\). Comparing the intrinsic edge indices gives a pair of copies of every interior edge and the two distinct singletons \(65,70\) at \(GW\). The ambient tetrahedron degrees at \(u,v,a\) are \(12,12,14\). The two virgin stations at offsets 8 and 18 have physical edges \((qG,GW,WX,Xq)=(0,70,87,108)\) and \((0,65,87,108)\), respectively. All subsequent parity statements require just the named faces and their incidence, so the choice of tetrahedron numbering plays no role.

## Odd linking before the repair

Let \(s,t\) be virgin stations on opposite \(GW\) edges such that \(s,t\) alternate with \(a,b\) in the link of the common edge \(qX\). The offsets 8 and 18 in the fixture satisfy this condition. Write \(F_s\) for the cone from \(s\) over the physical quadrilateral \(qG, GW, WX, Xq\) incident to it. Assume the four faces share their actual station rays, as they do in the unmodified station stars. The corresponding disks \(F_s,F_t\) meet in the three-edge path \(GqXW\). Therefore \(D= F_s\cup F_t\) is an embedded disk with boundary \(\gamma\).

Take a point \(p\) in the relative interior of \(qX\). Join \(p\) straight to \(a\) inside the face \(qXa\), then use the material chord \(ab\), then return from \(b\) to \(p\) through the face \(qXb\). This circle \(L\) misses \(\gamma\). It meets \(D\) only at \(p\). There the two radial segments approach through opposite sectors between \(qXs\) and \(qXt\), precisely because the four directions alternate. Local smoothing makes the crossing transverse. Hence

\[
\operatorname{lk}_2(\gamma,L)=1.
\]

In particular the interior of every spanning disk of \(\gamma\) meets \(L\). The six-face disk \(K\) meets \(L\) only at \(a\). At that vertex its two local sides contain the germ of \(ab\) and the germ of the radial segment from \(a\) to \(p\), respectively. Pushing \(K\) off \(a\) on the side clear of the chord therefore crosses the old address segment. Using \(p\) on \(WX\) gives the same conclusion with the second angular register when it has the same alternating order. This argument applies equally to any proposed contraction of \(\gamma\) to a single interval in the complement of the marked circle \(L\), since the image of its boundary would traverse the interval twice.

## A constraint after any number of writes

In any resulting triangulated sphere, if the two virgin stations use the same *four* physical axial edges as well as their respective intact station rays, \(F_s\cup F_t\) is an embedded 2-sphere. For a common register such as \(qX\), two intact radial addresses separated by \(qXs,qXt\) lead to opposite components of its complement. A material chord disjoint from the sphere cannot join them.

Consequently, suppose \(qG,qX,WX\) are common at the protected sentinels, and one of their angular registers still reads every marked endpoint. For each written pair, choose either of the two open intervals between its addresses on that register. Give each sentinel one bit for membership in the chosen interval. Sentinels with different bit vectors must use different physical \(GW\) edges. In particular, place \(j\) sources in order on one arc and all their matched targets on a disjoint arc. Protect a sentinel on each of the \(j+1\) stretches before, between and after the sources on the source arc. The vectors along it toggle a previously untouched coordinate at each source, giving at least \(j+1\) distinct \(GW\) edges. The bound also applies to the number of distinct tuples of physical axial edges if more than one axial family is allowed to split, provided a common register survives. These conclusions specifically concern the angular register and material chords. An address kept elsewhere has to be analyzed using its own physical incidences.
