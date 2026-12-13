# Which angular gaps can a reset disk use?

A bigon formed by two material edges with the same endpoints has an embedded
boundary circle \(f=f_1\cup f_2\). Folding an embedded disk spanning it
merges the two edges. Each boundary tangent of the disk specifies where to
open the cyclic link of the corresponding edge before splicing the two
link circles. The following relative intersection formula constrains that
choice even if the numerical reference edge has no endpoint on \(f\).
[Bigon fold](merging-the-two-pole-edges-across-an-embedded-bigon.md)

## A difference of intersection numbers

Work over \(\mathbb F_2\) in a closed orientable PL 3-manifold \(M\). Fix a
point \(p\) in the interior of one edge \(f_j\) and a small transverse disk
to \(f_j\) at \(p\). For each marked ray \(H\) on that edge take a path
\(P_H\) from \(p\) to a common point \(w\) away from \(f\). Its first
segment has the indicated angular direction in the transverse disk, and
its interior misses \(f\). For a material flag triangle it suffices to go
from \(p\) across the triangle to its third vertex and to continue along
a marked reference path. Parameterized chains are sufficient; paths may
share a terminal subpath.

Let \(D_0,D_1\) be embedded disks with the same boundary \(f\). Choose a
PL collar of \(p\) in which their inward directions are rays. Avoid all
marked rays for these directions and put the rest of each path in general
position with the disk interiors. Write \(I_D(H)\) for the number modulo
two of intersections of \(P_H\) with \(D\) away from this collar. For two
rays \(H,K\) choose either circular interval \(J\) between them in the
transverse circle. Smooth the concatenation \(P_H+P_K\) near \(p\) along
that small interval to obtain a closed 1-cycle \(C_{HK}\) missing \(f\).
Write \(a_D(J)=1\) if the inward ray of \(D\) belongs to \(J\), and zero
otherwise. Then

\[
 a_{D_1}(J)+a_{D_0}(J)
 = \langle[D_1+D_0],[C_{HK}]\rangle
 + I_{D_1}(H)+I_{D_1}(K)+I_{D_0}(H)+I_{D_0}(K).
\]

Indeed the mod-two intersection of \(D\) with the closed path outside the
small transverse disk is \(I_D(H)+I_D(K)\). Its short closing arc contributes
\(a_D(J)\). Adding the two equalities gives the formula because the two disk
boundaries cancel as chains. Choosing the other interval changes both
angular terms by one and gives the same result.

In particular, suppose both disks miss all retained paths off \(p\), and
each \(C_{HK}\) on a given daughter edge is nullhomologous in \(M\). The
two disk tangencies lie in the same gap of its surviving rays. Otherwise
two rays separate the tangencies and the corresponding interval gives a
contradiction. The conclusion applies separately to each daughter. If
the proposed new disk misses the paths but the reference disk meets some,
then the parities \(I_{D_0}(H)\) enter the formula even for nullhomologous
\(C_{HK}\).

## Application to the two numerical edges

Subdivide the old numerical edge into \(q\! -\! x\! -\! w\! -\! v\).
A pillow on \(qx\) creates daughters \(f_1,f_2\). Suppose a same-row
sentinel \(H\) retains a flag \(f_jH\), an edge \(Hw\), and the homotopy
of \(xH+Hw\) to the old edge \(xw\) in the surgered manifold. The old
middle triangle \(xwH\) gives such a homotopy whenever it survives there.
A 2–3 change inside the middle triangle's bistellar ball leaves the same
homotopy in that ball, even though the triangle has disappeared from its
face table. Within the daughter flag triangle, \(pH\) is homotopic to
\(px+xH\). Hence \(P_H=pH+Hw\) is homotopic relative to its endpoints to
\(px+xw\), and \(C_{HK}\) is nullhomologous for any two such sentinels on
the same daughter. When a reference reset disk misses those numerical
paths, any reset disk which keeps them must use its original gaps. This
rules out a cyclic swap of these retained same-row sentinels by the
choice of disk alone.

For the private-pole pair the source and target share a single actual
\(U\). A reference through its **target** \(wU\) occurrence can be coupled
to a **source** \(qxU\) flag. In the original isolated pair sphere the
source seam ball contains the source numerical edge and misses \(U\) and
the target numerical edge. A path from a source edge point through \(U\)
to the target reference has odd intersection with the separating sphere;
the analogous target-to-target path has even intersection. If the
meridian annulus and the surgery tube miss the paths in question, the
same parities hold for the portions of the paths meeting the punctured
separating sphere in the reference reset disk. These are baseline
intersection terms, rather than vanishing terms from ordinary same-row
sentinels. The formula still requires the homology classes of the actual
chosen closed paths in the surgered manifold. A joint surgery using other
live handles may alter those classes or the baseline disk. The formula
does not decide whether a useful crossed or joint reset exists.
[Geometrically dual private poles](geometric-surgery-on-private-book-poles.md)

The following check from the `worklogs` directory counts the distinct
flag triangles on the indicated **true** main edge of the fixed pair.
It returns `(10, 9)` in the source row and `(9, 9)` in the target row,
with entries ordered as \(U,G\).

```python
from verify_private_pole_surgery_ports import build_pair, vertex_refs
from verify_recovered_station_edges import FaceTable

pair, rows, _ = build_pair()
table = FaceTable(pair, vertex_refs(pair))
counts = []
for row in rows:
    q, v = row['q'], row['v']
    flag, = table.lookup((q, v, row['signal']))
    main = table.edge_id(flag, q, v)
    counts.append(tuple(
        sum(table.edge_id(f, q, v) == main for f in table.lookup((q, v, row[key])))
        for key in ('u', 'g')
    ))
assert counts == [(10, 9), (9, 9)]
```
