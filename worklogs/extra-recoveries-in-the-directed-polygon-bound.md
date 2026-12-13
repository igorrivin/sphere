# Extra recoveries in the directed polygon bound

For unlabelled generalized triangulations with \(N\) tetrahedra, let \(S_N\) count three-spheres and \(H_N\) count rational homology three-spheres. At the original tetrahedron count,

\[
 \log S_N\le \log H_N\le \gamma N\log N+O(N\log\log N),\qquad
 \gamma=\frac{6\beta E}{E+D}=0.285020542084930\ldots,
\]

where \(E=14840/49291\), \(\beta=(3+64\log 2)/972\), and \(D=7\beta-1/3\). The previous directed polygon estimate gave \(0.285030231112319\ldots\). The improvement comes from the signed polygon reconstruction on the original triangulation. The bounded-return row count for normalized crystallizations uses different variables. [Directed polygon bound](directed-polygon-dependencies-in-the-sphere-upper-bound.md) · [Signed polygon walks](signed-polygon-walks-for-the-sphere-upper-bound.md)

## A second set of recoverable vertices

Use the full set of high bundle rows, those with triangle degree \(d_i\ge3\). Their balanced polygon sums have row corank at most \(b\), the bad-circuit allowance. Take a nonsingular minor of full row rank on this restricted matrix, meaning of order equal to its rank. Seed the at most \(b\) high rows outside the minor. A nonzero determinant term matches each of the remaining rows to a distinct pivot polygon. Draw an arc \(i\to j\) if row \(i\ne j\) has nonzero coefficient on the pivot of \(j\). Registering \(i\) discharges this prerequisite of \(j\). The outdegree of \(i\) is at most \(d_i-1\), since its own pivot already uses one of its at most \(d_i\) polygon incidences.

Process strongly connected components in topological order. Their square diagonal blocks are nonsingular because the full minor is block triangular. Recover every vertex in any component with at most five vertices as one nonsingular block. In each larger component draw a uniform total order of its vertices. All neighborhoods and degrees in the next construction are internal to that component.

Let \(I\) consist of the vertices earlier than all their outneighbors. Every arc within \(I\) goes forward. A vertex \(v\) with \(D_v\) outneighbors belongs to \(I\) with probability \(1/(D_v+1)\ge1/d_v\). For every \(v\) with \(3\le d_v\le5\), choose once and for all a directed two-step path

\[
                   v\longrightarrow w\longrightarrow z,\qquad
                   z\notin\{v\}\cup N^+(v).
\]

Such a path exists. The set \(\{v\}\cup N^+(v)\) contains at most five vertices and is a proper nonempty subset of the component. Strong connectivity gives an arc leaving it, and any such arc starts at a neighbor of \(v\). In particular \(1\le D_v\le d_v-1\).

Select \(v\) as a candidate if, among \(\{z,v\}\cup N^+(v)\), the first three vertices in order are \(z,w,v\). Its probability is

\[
           \frac{1}{(D_v+2)(D_v+1)D_v}
           \ \ge\ \frac{1}{(d_v+1)d_v(d_v-1)}.
\]

Each candidate has exactly one backward outgoing arc, to \(w\), and \(w\notin I\) because \(w\to z\) goes backward. Consider just the backward arcs between candidates. They strictly descend the order and their outdegree is at most one. Their underlying undirected graph is a forest: on an undirected cycle its latest vertex would have two backward outgoing arcs. Retain a larger colour class of this forest alongside \(I\). Every arc in the resulting set goes forward. An arc starting in \(I\) goes forward by definition. A backward arc from a retained candidate can go neither to \(I\) nor to a retained candidate. Therefore the retained rows can be recovered singly in the stated order, once the other rows in this component have been seeded.

Write

\[
 f_d=\begin{cases}
      1/d+1/[2(d-1)d(d+1)] & 3\le d\le5,\\
      1/d & d\ge6 .
     \end{cases}
\]

Linearity of expectation gives at least \(\sum f_{d_i}\) recoveries on average over the matched rows, including the small components, where every row is recovered and \(f_d<1\). Some choice of orders attains the average. Returning the unmatched rows changes this saving by at most \(O(b)\). If \(e_d\) counts the degree-\(d\) core bundles, the resulting unrestricted seed count obeys

\[
                      s\le \sum_{d\ge3}(1-f_d)e_d+O(b).            \tag{1}
\]

For a singleton the pivot circulation has one unknown nonzero coefficient. For a small block, invert its diagonal block to isolate each unknown as a linear combination of the corresponding pivot circulations. Conservation gives a path between the endpoints of that unknown edge using registered edges in the union of the supports, as in the cited polygon decoder. Earlier components contain all prerequisites outside the current component. A polygon occurs in just one chosen block. Thus the total path length on the balanced components is at most five times their total polygon support size, at most \(15g\) for diagram genus \(g\). The remaining low-component and forest steps keep their previous budget. The certificate stores the actual paths and local indices and uses \(O(g\log(2+B))\) bits at patch size \(B\).

## Exact mixture and optimization

Mix (1) with the previous bounds from 2- and 3-dicolouring, using respective weights \((3120,886,765)/4771\). This gives \(s\le\sum_{d\ge3}a_de_d+O(b)\), where

\[
 a_d=1-\frac{3120}{4771}f_d
        -\frac{886}{2\cdot4771}\mathbf1_{d=3}
        -\frac{765}{3\cdot4771}\mathbf1_{d\le4}.
\]

The cap-nine greedy inequality is \(s\le e/3-\sum_{d\ge3}c_de_d+O(b)\), with \(c_d=7/60-1/[(j+1)(j+2)]\) and \(j=\min(d,9)\). Take \(T=44520/4771\). The difference \(Tc_d-a_d\) vanishes at \(d=3,4,5\). At \(d=6,7,8,9\) its exact values are respectively \(148/4771,5258/100191,955/14313,12043/157443\). For all \(d>9\), \(Tc_9-1=201/52481>0\). Adding \(T\) times the greedy bound to the mixture yields

\[
                  s\le \frac{T}{3(1+T)}e+O(b)=Ee+O(b).
\]

For these global mixtures (1) and the cutoff inequalities, the ratio \(T\) is optimal. Give degrees \(3,4,5\) respective masses \(98,49,8\). Each of the three individual bounds saves exactly 49 of the 155 units of mass. At a cutoff \(k\ge4\) the corresponding \(1/k\) recovery across eligible degrees saves at most \(155/k<49\). Every such mixture must therefore leave mass at least 106, while \(T(98c_3+49c_4+8c_5)=106\). This argument concerns the stated inequalities and does not require the test masses to be realizable by a manifold.

Finally the previous planar estimate gives \(s\le6\beta g-De+O(b)\). Mixing with \(Ee+O(b)\) eliminates \(e\). The original-size reconstruction uses \(g=N+O(1+N/\log N)\), \(b=O(N/(\log N)^2)\), and \(B\asymp(\log N)^6\), giving the claimed coefficient and remainder. [Original-size transfer](directed-polygon-dependencies-in-the-sphere-upper-bound.md#the-coefficient) · [Exact arithmetic and finite order checks](verify_extra_directed_polygon_recoveries.py)
