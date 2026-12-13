# Every set of linking numbers at the cost of its successive gaps

Given \(0=s_0<s_1<\cdots<s_d\), write \(g_i=s_i-s_{i-1}\). There is a triangulated \(S^3\) with an edge-subcomplex unknot \(K\) and a \(d\)-component edge-subcomplex unlink such that their unordered set of absolute linking numbers is exactly \(\{s_1,\ldots,s_d\}\). The tetrahedron count is at most

\[
                    C\left(d+\sum_{i=1}^d\log(1+g_i)\right)
\]

for an absolute \(C\). All receiver circles are meridians on separate parallel copies of one standard genus-three Heegaard surface. The probe and both handlebodies can be fixed at the start. Keeping a receiver uses one constant-size chart, including when its linking number is very large.

In particular, the [linking sets in the sphere-growth criterion](sphere-growth-in-arbitrarily-narrow-superlinear-linking-ranges.md) satisfy

\[
 L_d\!\left(\left\lceil C'd[1+\log(1+H/d)]\right\rceil,H\right)
                          =\binom Hd \qquad(H\ge d).
\]

This follows by concavity of the logarithm and \(\sum_i g_i=s_d\le H\). Thus at \(H=\lfloor d f(d)\rfloor\), even with arbitrarily slowly diverging \(f\), the entire numerical alphabet can be realized in \(O(d[1+\log(1+f(d))])\) tetrahedra. A savings factor tending to infinity on any fixed positive fraction of its logarithmic count would yield superexponential sphere growth. The construction establishes the stated uniform cost.

## Three meridian disks and a fixed probe

Take the boundary connected sum \(H_{\rm out}\) of three standard solid tori in a genus-three Heegaard splitting of \(S^3\). Let \(F=\partial H_{\rm out}\). Denote the oriented boundaries of its three meridian disks by \(U,X,Y\), also using these letters for their classes in \(H_1(F;\mathbb Z)\). They are a basis of the meridian subgroup. Inside the \(X\)-summand choose its oriented core \(K\), an unknot in the sphere. Evaluation of linking with \(K\) on this subgroup takes \(X\) to one and \(U,Y\) to zero, by intersection with the three disks. The evaluation is unchanged on parallel surface levels in a collar of \(F\).

Two handlebody homeomorphisms will be used. Write \(T\) for the transformation on meridians \(U\mapsto U+X\), fixing \(X,Y\). Write \(A\) for the transformation fixing \(U\) and sending \(X\mapsto X+Y,\ Y\mapsto X\). To realize an elementary addition on meridians, slide one disk over a parallel copy of the other along an arc in the cut surface, orienting the band sum for the indicated sign. The resulting disks still cut the handlebody to a ball. A homeomorphism identifying the ordered oriented disk systems follows by matching their spotted boundary balls and extending across the balls. Permutations of the disk handles are obtained by the same identification. An addition and a swap on \(X,Y\) realize \(A\). The particular extensions on the rest of \(H_1(F)\) are immaterial. Fix such homeomorphisms once and use their boundary restrictions.

## A positive gap in logarithmically many fixed moves

Use \(F_0=0,F_1=1\) for Fibonacci numbers. On the meridian subgroup

\[
        A^j X=F_{j+1}X+F_jY,\qquad
        (A^j T A^{-j})U=U+F_{j+1}X+F_jY .
\]

Each conjugate fixes \(X,Y\). Use a greedy Fibonacci expansion \(g=\sum_{j=0}^L\epsilon_j F_{j+1}\) with digits zero or one, choosing only one copy of the repeated value one. Subtracting the largest Fibonacci number at most the remainder leaves a number smaller than its predecessor, apart from the terminal choice one. Fibonacci growth gives \(L=O(\log(1+g))\). In increasing \(j\), the product of the conjugates with these digits telescopes as

\[
 T^{\epsilon_0} A T^{\epsilon_1} A\cdots A T^{\epsilon_L}A^{-L}.
\]

It has \(O(\log(1+g))\) individual letters. On the meridian classes it fixes \(X,Y\) and takes \(U\mapsto U+gX+c_gY\), with \(c_g=\sum_j\epsilon_j F_j\). The unused \(Y\)-coefficient makes no contribution to linking. Applying the gap words successively therefore gives the value \(s_i\) after the \(i\)-th word.

## Realizing every prefix in one sphere

Choose one marked triangulation of \(F\) carrying the simple curve \(U\). For \(A^{\pm1},T^{\pm1}\) prepare a product collar changing this chart to its image under the specified homeomorphism. These four fixed PL transitions have bounded tetrahedron counts. More explicitly, one can use the common refinement of the two fixed end charts and product collars for the refinements. On each new layer the change is transported by the cumulative boundary homeomorphism. This puts the image of \(U\) under each word prefix on an actual nested parallel level, while pricing a step by the same fixed number independently of the cumulative image.

At the end of each gap word insert one copy of the fixed chart prism and retain \(U\) on that level. After the final reading run the entire change sequence in reverse, omitting the readings. Both ends now have the original parametrized surface chart, so the two standard handlebodies close the product to the original \(S^3\) and \(K\) stays the chosen unknot. The \(i\)-th retained circle links \(K\) with the required sign because its class is \(U+s_iX+(\sum_{j\le i}c_{g_j})Y\).

Every prefix homeomorphism extends across \(H_{\rm out}\), so every retained circle bounds a meridian disk towards the outside of its collar level. Starting at the outermost retained circle, such a disk avoids all the remaining inner circles. After omitting \(K\), a small ball around the disk splits this receiver unknot from the remaining link. Repeat on the remaining circles, proving that their whole sublink is an unlink. None of these meridian disk interiors are needed in the counted mesh.

Equivalently the cut levels can be put on one signed pierced disk. The ordered, oriented receiver unlink is ambient isotopic to oriented concentric circles in the chosen nesting order. Pull back their common planar disk and put its interior transverse to \(K\) relative to its material circles. The signed intersection of \(K\) with the innermost disk is \(s_1\), and its signed intersection with the successive annular differences is \(g_i\). This gives one actual disk with the prescribed integral drops. Its interior need not be a subcomplex and geometric intersections may cancel in pairs.

The same proof realizes any ordered sequence of nonnegative target levels, with cost \(O(d+\sum_i\log(1+|s_i-s_{i-1}|))\), by allowing inverse gap words and zero changes. In that statement the numerical observations alone give the multiset. Ordering the targets increasingly is what gives the uniform bound for all \(d\)-element sets.

## One moving disk for a precomputed alphabet

There is a second implementation of the prefix sums. Take a standard exterior handlebody with meridians \(U,X_1,\ldots,X_h\) and let its probe be the core dual to \(X_1\). Prepare a new basis by sliding \(X_j\) over \(X_1\) \(j\) times for \(2\le j\le h\). The new basis, named \(U,Y_1,\ldots,Y_h\), has probe evaluations \(0,1,2,\ldots,h\). This preparation uses a fixed finite cost depending on \(h\), paid once. For each letter \(a_t\in\{1,\ldots,h\}\) slide just the active meridian over \(Y_{a_t}\), fixing all of the \(Y\)-coordinates on meridian homology. Retain the new active curve at its own level. Restore the original chart by the reverse word before capping, as above.

The \(d\) new circles form an unlink and have linking numbers \(\sum_{u\le t}a_u\). Positivity supplies the time order in the numerical set. First differences recover all letters, including repetitions. There are exactly \(h^d\) readings and their maxima are at most \(hd\). The genus-three construction already places every one at \(O(d\log(1+h))\) cost. The higher-genus description uses just one type of disk slide per letter with a choice of stationary handle. Its algebraic length does not bound its mesh size uniformly in \(h\). Obtaining \(o(\log h)\) amortized tetrahedra per letter for \(h^{\Omega(d)}\) such readings, after an arbitrary one-time preparation depending only on \(h\) absorbed by taking \(d\) sufficiently large, would yield the superexponential sphere bound.
