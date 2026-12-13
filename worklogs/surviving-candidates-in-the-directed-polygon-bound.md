# A candidate's backward neighbour rarely qualifies for recovery

Let \(H_N\) count unlabelled generalized triangulations of rational homology three-spheres with \(N\) tetrahedra and \(S_N\) count those of \(S^3\). At the original tetrahedron count,
\[
 \log S_N\le\log H_N\le\gamma N\log N+O(N\log\log N),\qquad
 \gamma=\frac{6\beta E}{E+D}=0.2850136650255517\ldots,
\]
where \(E=4204/13977\), \(\beta=(3+64\log2)/972\), and \(D=7\beta-1/3\). The [previous random-order reconstruction](extra-recoveries-in-the-directed-polygon-bound.md) gave \(0.285020542084930\ldots\).

## Retain candidates whose unique backward neighbour fails the same test

Use the nonsingular minor of the high bundle rows and its determinant matching from the previous reconstruction. A vertex is a matched row, and an arrow \(v\to w\) means the pivot polygon for \(w\) has nonzero coefficient on \(v\). Order the strongly connected components topologically. Each diagonal block is nonsingular. A component with at most five vertices can be recovered as one block. For a larger component draw one uniform total order. Write \(N^+(v)\) for the internal outneighbours, \(k=|N^+(v)|\), and \(d_v\) for the triangle degree of the row, so \(1\le k\le d_v-1\).

Let \(I\) contain the vertices earlier than all their outneighbours. For every vertex with \(3\le d_v\le5\), fix a path \(v\to w_v\to z_v\) with \(z_v\notin\{v\}\cup N^+(v)\). Such a path exists because the component is strongly connected and \(\{v\}\cup N^+(v)\) is a proper subset. Call \(v\) a candidate if \(z_v,w_v,v\) occur first in that order among the \(k+2\) vertices of \(A_v=\{z_v,v\}\cup N^+(v)\). Let \(J\) be the candidate set. Retain
\[
                  I\ \cup\ \{v\in J:w_v\notin J\}.
\]
A candidate has just one backward outgoing arrow, directed to \(w_v\). That neighbour lies outside \(I\) since \(w_v\to z_v\) goes backwards. For a retained candidate its neighbour is also outside \(J\). All arrows within the retained set therefore go forward.

Condition on \(v\in J\). For \(w_v\) to be a candidate its own unique backward outneighbour must be \(z_v\), which already precedes it. In particular the witness preassigned to \(w_v\) must have the form \(w_v\to z_v\to y\) with \(y\) earlier than \(z_v\). If \(w_v\) has no witness or a different first step, the conditional probability is zero. If \(y\in A_v\) the condition is impossible, since \(z_v\) occurs first in \(A_v\). Otherwise the position of the fixed outside vertex \(y\) among the order of \(A_v\) is uniform on its \(k+3\) insertion positions, even conditional on the candidate event. Thus
\[
 \Pr(w_v\in J\mid v\in J)\le\frac1{k+3}.
\]
The candidate probability is \(1/[k(k+1)(k+2)]\). The probability of retaining \(v\) as a candidate is at least \(1/[k(k+1)(k+3)]\), disjoint from its probability \(1/(k+1)\) of belonging to \(I\).

Write \(e_d\) for the number of core bundles of degree \(d\) and \(b\) for the bad-circuit allowance. Summing expected recoveries in the components, including the full recoveries in small components, gives the seed estimate
\[
  s\le\sum_{d\ge3}(1-f_d)e_d+O(b),\qquad
  f_d=\frac1d+\frac{\mathbf1_{3\le d\le5}}{(d-1)d(d+2)}.
\]
Here the high rows outside the minor cost at most \(b\) seeds. After seeding the complement in a large component, the retained vertices are recovered in forward order, one unknown at a time. For small components the inverse of the diagonal block isolates each unknown using its block's polygon supports. Each polygon is used in one block and each block has at most five rows, so total path length is still at most \(15g\) on the balanced components. The same path certificate and the remaining forest steps from the [signed polygon decoder](signed-polygon-walks-for-the-sphere-upper-bound.md) apply.

## Combining the estimates

Mix the new estimate and the previous two- and three-dicolouring estimates with respective weights \((312,76,67)/455\). The resulting seed coefficient at degree \(d\) is
\[
 a_d=1-\frac{312}{455} f_d
        -\frac{76}{910}\mathbf1_{d=3}
        -\frac{67}{1365}\mathbf1_{d\le4}.
\]

The [greedy vertex-order inequalities](directed-polygon-dependencies-in-the-sphere-upper-bound.md#the-coefficient) also hold with degree cap ten. Explicitly set \(p(r)=1/[(r+1)(r+2)]\), \(\mu_1=1/30\), \(\mu_j=(p(j)-p(j+1))/2\) for \(2\le j\le9\), \(\mu_{10}=0\), and \(\lambda_j=\mu_j-\mu_{j+1}\) for \(1\le j\le9\). All weights are nonnegative. For \(c_2=0\), \(c_d=7/60-p(\min(d,10))\) when \(d\ge3\), and \(G_j(d,r)=(d+j+1-2r)\mathbf1_{r\le j}-(j+1)\), these weights give
\[
 p(r)\le\tfrac16-c_d/2+\sum_{j=1}^9\lambda_j G_j(d,r).
\]
For \(2\le d\le10\) and \(1\le r\le d\) this is the finite rational substitution checked below. For \(d>10\), \(G_j\) is nondecreasing in \(d\); for \(r\ge10\) every \(G_j\) is constant in \(r\) and \(p\) decreases. Summing over nonroots and restoring the \(O(b)\) root error gives \(s\le e/3-\sum_{d\ge3} c_d e_d+O(b)\).

Put \(T=4204/455\). The values of \(Tc_d-a_d\) at \(d=3,4,5\) vanish. At \(d=6,7,8,9,10\) they are respectively
\[
 2603/95550,\quad13639/286650,\quad1249/20475,\quad5266/75075,
 \quad383/5005.
\]
For \(d>10\), \(Tc_{10}-1=199/25025>0\). Adding \(T\) times the greedy estimate to the mixture eliminates the degree counts and gives \(s\le Ee+O(b)\), where \(E=T/[3(1+T)]=4204/13977\). Combining this with \(s\le6\beta g-De+O(b)\) and using the original-size reconstruction with \(g=N+O(1+N/\log N)\), \(b=O(N/(\log N)^2)\), and \(B\asymp(\log N)^6\) gives the displayed coefficient. [Native tetrahedron reconstruction](patch-potentials-and-external-bundles.md#consequence-on-the-original-tetrahedron-scale) · [Exact arithmetic and finite order checks](verify_surviving_directed_polygon_candidates.py)
