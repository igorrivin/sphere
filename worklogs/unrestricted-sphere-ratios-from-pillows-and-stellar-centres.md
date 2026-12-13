# Successive-size ratios and local densities for spheres with arbitrary numbers of vertices

Let \(F_N\) count generalized triangulations of \(S^3\) with \(N\) tetrahedra and one ordered tetrahedron, allowing every number of true vertices. Write \(\lambda=\lim F_N^{1/N}\in(0,\infty]\). In a uniform fully flagged sphere let \(P_N\) be the number of removable single-face triangular pillows with a private central vertex, and \(D_N\) the number of vertices allowing a \(4\to1\) stellar move. Then
\[
 \frac{\mathbb E P_N}{N}=2\frac{F_{N-2}}{F_N}\longrightarrow\frac{2}{\lambda^2},
 \qquad
 \frac{\mathbb E D_N}{N}=\frac{F_{N-3}}{F_N}\longrightarrow\frac{1}{\lambda^3},
 \qquad
 \frac{F_{N+1}}{F_N}\longrightarrow\lambda .
\]
For finite \(\lambda\), each of \(P_N/N,D_N/N\) has exponentially small probability of a fixed positive deviation from its limit. For infinite \(\lambda\) both densities tend to zero with superexponentially small upper tails. The concentration and density limits also hold for uniform **unflagged** spheres. Thus proving that either of these two counts has sublinear expectation in the unrestricted uniform census on any unbounded subsequence would give the superexponential lower bound. The all-size growth limit and the arbitrary-donor join used below apply to this same population. [All-size growth](../sphere-growth-alternatives.md) · [Recoverable join for arbitrary spheres](two-tetrahedra-per-letter-in-a-folded-sphere-fan.md)

The two types of private vertices have different degrees. Writing \(V_N\) for the total number of true vertices, we have \(V_N\ge P_N+D_N\). In the finite-rate case this gives the lower bound
\[
       \liminf_N \mathbb E V_N/N \ \ge\ 2/\lambda^2+1/\lambda^3
\]
under either uniform measure, with exponentially small probability of a fixed shortfall below the right side. In particular a proof that the mean **total vertex count** is sublinear along any unbounded subsequence of the unrestricted census would also settle the superexponential alternative.

The vertex-weighted count also gives the unconditional numerical bound \(\lambda>11.944\). [Four identifiable types of new vertex and exact evaluation](#combined-lower-bound)

## Two insertions available everywhere

In the first insertion choose a physical face of an arbitrary sphere. Open its two parameter banks. Take two tetrahedra, each a cone on a copy of the parameter triangle, and join the two cones along the three faces through their common apex by the identity on the formal corner names. Glue the remaining bases to the exposed banks, using the old crossing to transport the names. The new apex is a private vertex. All \(2m\) physical faces of a size-\(m\) donor allow the operation, including when their banks belong to two facets of the same tetrahedron or some physical rim edges coincide. Attach the pillow to the first formal bank before restoring the outside identifications. The resulting replacement of the adjacent parameter tetrahedron by that tetrahedron together with a triangular ball has the same four formal boundary faces, giving a relative homeomorphism. The two tetrahedra of the pillow determine the inverse from the new vertex. Their three internal face maps agree on the formal corners and give the correspondence of the bases. We count a removable pillow precisely when these side identifications yield this relative ball and both base facets exit its two tetrahedra. The surrounding tetrahedra are allowed to coincide on the two exits. [Triangular pillows on folded and ordinary faces](recursive-stellar-cores-and-the-sphere-growth-rate.md#building-cores-with-identifiable-choices)

In the second insertion replace any one of the \(m\) parameter tetrahedra by the cone from its centre over its four faces. This adds three tetrahedra. All outside identifications are restored, including self-pairings on that tetrahedron. The inverse is a \(4\to1\) move at the new vertex with four distinct incident tetrahedra. Cutting apart their outer facets recovers the original parameter boundary, even when some of those very facets were identified to each other. In either operation every isomorphism preserving a set of input sites extends uniquely across the new centres. Flattening induces the inverse correspondence on isomorphisms.

## Simultaneous independent insertions

Work with \(U_m=F_m/(24m)\), the total of \(1/|\operatorname{Aut}|\) over unflagged types at size \(m\). The uniform flagged law is exactly this weight normalized by \(U_m\). In either of the two cases let \(k\) denote the size increase and \(b m\) the number of sites, so \((k,b)=(2,2)\) for pillows and \((3,1)\) for stellar moves.

For a fixed output construct a graph whose vertices are its removable centres of the chosen type. In the stellar case join centres whose four-tetrahedron supports intersect in a tetrahedron. In the pillow case also join centres whose two supports are adjacent across a face. Every independent set of \(j\) centres can be collapsed simultaneously. The untouched boundary pairings of the individual parameter replacements make the result independent of the order. Stellar collapses leave \(j\) different tetrahedra in the donor. Pillow collapses leave \(j\) different physical faces: each of their two outside banks belongs to an unselected tetrahedron, and no bank can belong to two of the selected pillows. The complement is nonempty because a selected pillow has its two exits.

Conversely insert simultaneously at a subset of \(j\) distinct donor sites. The stellar supports are tetrahedron-disjoint, including when their old tetrahedra shared a face. Pillows placed at distinct faces have a donor chamber on either side of each pillow. Hence the inserted pillows are disjoint and not face-adjacent, also when the selected faces were different facets in the same donor tetrahedron. These inverse constructions preserve stabilizers. A chain of consecutive pillows on the same old face is thereby excluded from a simultaneous selection.

Write \(I_G(u)=\sum_J u^{|J|}\) over independent sets in the graph of removable centres and \(C_N\) for its vertex count under the uniform flagged law (\(P_N\) or \(D_N\)). Coefficientwise in \(z,u\), the pairing above gives
\[
 \sum_{N\ge1} U_N z^N\,\mathbb E[I_G(u)]
       =\sum_{m\ge1}U_m z^m(1+u z^k)^{bm}
       =U\bigl(z(1+u z^k)^b\bigr).
\]
In particular \(U_N\mathbb E C_N=b(N-k)U_{N-k}\) for \(N>k\). These are the two exact first moments in the statement.

## Uniform control for both signs of the marking variable

The conflict graphs have an absolute maximum degree bound \(\Delta\). Each possible inverse centre in a tetrahedron is one of its four vertices. The support of a move contains at most four chambers and the closed dual neighbourhood of this support contains at most twenty, giving for example \(\Delta=80\). Also \(C_N\le4N\).

For every finite graph of maximum degree \(\Delta\) and real \(u\) sufficiently close to zero,
\[
 I_G(u)>0,\qquad
 \left|\log I_G(u)-|V(G)|\log(1+u)\right|
       \le c_\Delta |V(G)|u^2 .
\]
Here is a direct verification, including negative \(u\). For \(|u|\le1/(8(\Delta+1))\), induct on the graph size to show every deletion ratio \(I_G/I_{G-v}\) is positive and differs from one by at most \(2|u|\). The independent-set recurrence gives
\[
 \frac{I_G}{I_{G-v}}=1+u\,\frac{I_{G-N[v]}}{I_{G-v}} .
\]
The fraction on the right is a product of inverses of at most \(\Delta\) smaller one-vertex deletion ratios. By induction it is positive, at most \((1-2|u|)^{-\Delta}\le2\), and lies within \(O_\Delta(|u|)\) of one. This proves the inductive claim and gives \(\log(I_G/I_{G-v})=\log(1+u)+O_\Delta(u^2)\). Multiply along any sequence deleting all vertices.

## Finite exponential rate

Put \(\rho=1/\lambda>0\). For real \(u\) sufficiently close to zero, including \(u<0\), the radius of the independent-set generating function in \(z\) is the real solution \(R(u)\) near \(\rho\) of
\[
                      R(u)(1+uR(u)^k)^b=\rho .
\]
Indeed \(I_G(u)>0\), and the exponential bounds above give a positive radius. The argument of \(U\) increases throughout the real segment up to \(R(u)\), with nonzero derivative there. A smaller radius would give a positive singularity by Pringsheim's theorem, while the composition on the right is analytic up to that point. Extension past \(R(u)\) would continue \(U\) through its positive singularity using the local inverse. Implicit differentiation now gives \(-R'(0)/R(0)=b\rho^k\).

The all-size limit \(U_N^{1/N}\to\lambda\) identifies the limsup of \(N^{-1}\log\mathbb E I_G(u)\) with \(\log(\rho/R(u))\). For \(s\) real near zero take \(u=e^s-1\). The uniform polynomial bound implies
\[
 \limsup_N N^{-1}\log\mathbb E e^{s C_N}
 \le \log(\rho/R(e^s-1))+O(s^2)
 =b\rho^k s+O(s^2).
\]
Small \(s>0\) and \(s<0\) in the exponential Markov inequality give the two concentration tails. Boundedness implies \(\mathbb E C_N/N\to b\rho^k\). By the exact first moments, \(F_N/F_{N-2}\to\lambda^2\) and \(F_N/F_{N-3}\to\lambda^3\). Their quotient at lagged sizes gives \(F_N/F_{N-1}\to\lambda\).

## Infinite exponential rate

When \(C_N\ge\epsilon N\), the degree bound supplies an independent set of \(j=\lfloor\epsilon N/(2(\Delta+1))\rfloor\) removable centres. It suffices to take \(0<\epsilon\le1\). Put \(m=N-kj\). The independent-set identity bounds the probability by \(U_m\binom{bm}{j}/U_N\), since every qualifying output contributes at least one such set. The two-letter sphere join for arbitrary fully flagged donors gives \(F_N\ge 9F_m F_{kj-4}\) once \(kj-4\ge1\). Hence the probability is at most \(e^{O(N)}/F_{kj-4}\). Since \(kj-4\) grows linearly and \(F_\ell^{1/\ell}\to\infty\), its \(N\)-th root tends to zero. This yields the density limits and the extended two- and three-step ratio limits.

For the successive ratio, the same greedy argument applies to \(3\to2\) Pachner moves, choosing disjoint nonadjacent three-tetrahedron supports. Their reverse marks are a subset of the physical faces of a size-\((N-j)\) sphere. This proves a vanishing normalized mean for the number \(Q_N\) of collapsible degree-three edges, using the arbitrary-donor join above. Every size-\(n\) donor has at least \(n-1\) distinct-tetrahedron faces permitting \(2\to3\). Their inverse marked objects are precisely the collapsible edges, giving \(U_{n+1}\mathbb E Q_{n+1}\ge(n-1)U_n\), so \(F_{n+1}/F_n\to\infty\). All moves used here preserve sphere topology and the uniform measure includes every vertex count. [Detailed Pachner incidence proof](sphere-growth-from-the-density-of-one-two-tetrahedron-ball.md#the-successive-size-ratio-in-the-infinite-rate-case)

At size \(N\) the number of flag orbits of an unflagged sphere belongs to \([1,24N]\). The change to uniform unflagged spheres therefore multiplies either tail probability by at most \(24N\), preserving the density limits and concentration estimates. [Independent finite census of compatible sets](verify_unrestricted_sphere_patterns.py)

## Weighting the number of vertices

Give each sphere with \(v\) true vertices weight \(y^v\), with \(y>0\). Write \(F_n(y)\) for the resulting fully flagged count and \(\lambda(y)=\lim_n F_n(y)^{1/n}\). This limit exists at every positive \(y\). The two-letter fan sends donors with \(v,w\) vertices to a sphere with exactly \(v+w-1\) vertices. Its nine recoverable flags give
\[
       F_{n+m+4}(y)\ge (9/y)F_n(y)F_m(y).
\]
Hence \((9/y)F_{k-4}(y)\) is supermultiplicative on \(k\ge5\). The shifted Fekete argument applies since every size occurs. Also \(F_n(y)\ge y a_n\), where \(a_n\) counts the one-vertex flags. In particular \(\lambda(y)\ge\lambda_1\) for all \(y>0\), with \(\lambda_1=\lim_n a_n^{1/n}\). The bound \(1\le v\le4n\) shows that finiteness at one positive \(y\) is equivalent to finiteness at every positive \(y\). [Exact vertex count in the arbitrary-donor fan](two-tetrahedra-per-letter-in-a-folded-sphere-fan.md)

Every independent insertion adds exactly one true vertex per chosen site. In the earlier independence-polynomial identity this changes \((1+uz^k)^{bm}\) to \((1+uyz^k)^{bm}\) and replaces each sphere count by its \(y\)-weighted count. In the finite-rate case the same argument therefore gives concentration of \(P_n/n,D_n/n\) about
\[
                    2y/\lambda(y)^2,\qquad y/\lambda(y)^3
\]
under the \(y\)-weighted law. The first-moment identities acquire the same factor \(y\), and the two lagged ratios again yield \(F_{n+1}(y)/F_n(y)\to\lambda(y)\).

These formulas compare the unrestricted and one-vertex growth rates. Put \(p(s)=\log\lambda(e^s)\). If the rate is finite, \(p\) is a finite convex function, the pointwise limit of \(p_n(s)=n^{-1}\log F_n(e^s)\). At each differentiability point the convex secant bounds on \(p_n'(s)\) give \(p_n'(s)\to p'(s)\). The derivative \(p_n'(s)\) is the \(e^s\)-weighted mean of \(V_n/n\). Since \(V_n\ge P_n+D_n\), for almost every \(y>0\),
\[
              \frac{d}{dy}\lambda(y)^2
                \ \ge\ 4+\frac{2}{\lambda(y)}.
\]
The function on the left is locally absolutely continuous by convexity of \(p\) and composition with smooth functions. Integrate from \(y_0\) to one, use monotonicity \(\lambda(y)\le\lambda(1)\) on that interval and \(\lambda(y_0)\ge\lambda_1\), then let \(y_0\downarrow0\). In particular the unrestricted rate \(\lambda=\lambda(1)\), when finite, satisfies
\[
                 \boxed{\lambda^2\ge\lambda_1^2+4+2/\lambda.}
\]

## Additional degree-two vertices in folded rings

Counting a second type of private degree-two vertex first gives
\[
                            \lambda>11.932 .
\]
Start with the unary folded ring of size \(k\ge2\) built from one portal tetrahedron and a run of \(k-1\) snapped tetrahedra. The two seams at the portal align apexes and each of the \(k-2\) intervening seams misaligns them. Open the portal. This is a ball with two embedded boundary triangles on three distinct vertices, no interior vertices, and a degree-one edge in every snapped tetrahedron. Subdivide any one of those \(k-1\) edges at its midpoint. Its unique tetrahedron splits into two snapped tetrahedra meeting along their aligned equatorial triangle. The resulting ball has size \(k+1\) and one private vertex. Its two incident tetrahedra each have a self-paired facet, distinguishing its star from the ordinary pillow centre. The stellar centre has degree four. [Construction, vertex accounting and ring frames](counting-all-placements-of-folded-sphere-rings.md#recovery-and-the-number-of-placements)

Fix one physical donor face and a temporary choice and ordering of its entry bank. Installing a two-triangle ball there allows \(12/|\operatorname{Aut}(B)|\) relative choices, since a boundary chart selects a bank and orders its three corners. The sum of inverse automorphism orders of the original unary rings with \(k-1\) snapped gaps, before choosing an edge, is \(2^{k-2}/4\) by the ring-frame count. Choosing one of their \(k-1\) private edges multiplies this mass by \(k-1\). Opening the portal preserves the group since the two exposed maps are recovered by closing it with the fold that interchanges the opposite corners and fixes the other two. Subdivision preserves the stabilizer of the chosen edge. Indeed the midpoint is the only interior vertex, and removing it restores the original edge with its endpoints unordered. Thus the number of relative placements per face is \(3(k-1)2^{k-2}\).

The inserted vertex specifies the entire ball even for an arbitrary vertex count or a face with both banks in the same donor tetrahedron. Start from its two incident tetrahedra and follow both directions along the run, using the two non-self-paired facets of each snapped tetrahedron. Both ends reach the same portal tetrahedron, which now has no self-paired facets. Its remaining two facets attach to the donor. These chambers, with their two exits left open, determine the relative ball and its two boundary names up to the same symmetries as before. Suppressing the midpoint and flattening the ball recovers the donor face. This inverse recognizes the size \(k\), so different lengths cannot claim the same private vertex. Other vertices in the same sphere may of course recognize overlapping balls.

Let \(C_{N,k}\) count vertices produced in this way with old ring size \(k\). Marking just one such vertex gives the exact first moment under the vertex-weighted law,
\[
 \frac{\mathbb E_y C_{N,k}}{N}
   =6(k-1)2^{k-2}y\,\frac{F_{N-k-1}(y)}{F_N(y)} .
\]
There are \(2(N-k-1)\) donor faces, and weighting the vertex adds the factor \(y\). At any finite rate the successive-ratio result applies term by term. The vertex classes are disjoint from \(P_N,D_N\), so one may sum over any finite set of lengths before taking a limit inferior, then let the length cutoff tend to infinity. The extra lower bound on the normalized vertex expectation is
\[
      \sum_{k\ge2}\frac{6(k-1)2^{k-2}y}{\lambda(y)^{k+1}}
        =\frac{6y}{\lambda(y)^3(1-2/\lambda(y))^2}.
\]
The series converges since \(\lambda(y)\ge\lambda_1>2\). The differential inequality gains \(12/[\lambda(y)(1-2/\lambda(y))^2]\). This function decreases on \(\lambda(y)>2\), and integration gives
\[
            \lambda^2\ \ge\ \lambda_1^2+4+
                   \frac{2+12/(1-2/\lambda)^2}{\lambda}.
\]
With the existing folded-ring inventory, the exact rational one-vertex iteration at \(\lambda_1\ge 23389/2000=11.6945\) exits after 512 steps. Substituting \(q=2983/250=11.932\) into the right side gives more than \(q^2+7/1000\). As the right side decreases with \(q\), this proves the stated strict unrestricted lower bound. The rational check uses the options `--one-vertex 11.6945 --unrestricted 11.87` in the existing program. [Folded-ring certificate](verify_folded_ring_reassembly_rate.py) · [Independent count by tetrahedra and true vertices](verify_subdivided_snapped_ring_vertices.py)

## Combined lower bound

One more identifiable vertex has a four-triangle link with degrees \(2,2,4,4\). Insert a native lune at two positions on a common edge, then bisect its new central edge. The two degree-two poles in the link identify the edge to recover. This gives a term \(2[3+18/(1+\theta(y))]/\lambda(y)^2\) in the lower bound for the derivative of \(\lambda(y)^2\), where \(\theta(y)\) is the almost-everywhere limiting weighted vertex density. [Marked inverse and degree count](vertex-density-from-bisecting-a-new-lune-edge.md)

Since \(\theta(y)\ge0\) and \(\theta(y)/y=(\log\lambda(y))'\),
\[
 \int_0^1\theta(y)\,dy\ \le\ \log(\lambda/\lambda(0+))
           \ \le\ \lambda/\lambda_1-1 .
\]
Jensen's inequality gives \(\int_0^1(1+\theta(y))^{-1}dy\ge\lambda_1/\lambda\). Using also \(\lambda(y)\le\lambda\), the two degree-two vertex types and the two four-triangle vertex types together give
\[
 \lambda^2\ \ge\ \lambda_1^2+4+
       \frac{2+12/(1-2/\lambda)^2}{\lambda}
       +\frac{6+36\lambda_1/\lambda}{\lambda^2}.
\]
This was derived at finite rate. At \(q=11.944\), substituting \(q\) for \(\lambda\) on the right and \(11.6945\) for \(\lambda_1\) gives more than \(q^2+8/1000\). The right side is decreasing in \(\lambda>2\) and increasing in \(\lambda_1>0\). Thus the unrestricted growth rate is **strictly greater than \(11.944\)**, including the infinite alternative. [Exact rational evaluation and split-ring enumeration](verify_subdivided_snapped_ring_vertices.py)
