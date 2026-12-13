# The ungated two-window space is a circle bundle in positive dessin genus

Let \(P,Q,T\) act on \(H\) coarse sites with \(T\) the long cycle and \(TQP=1\). The [15-lane construction](two-window-matchings-with-spherical-axis-links.md) allows \(P,Q\) of any cycle types. Use its original disk before attaching the matching bands, omit the selective gate, and fill the axis with meridian \(tD^2\). Let \(g\) be the genus of the unicellular bipartite dessin on these \(H\) edges:
\[
                        2g=H+1-c(P)-c(Q).
\]
Here \(c\) counts permutation cycles including fixed points.

For \(g\ge1\), the closed domain is homeomorphic, up to orientation, to the oriented circle bundle of Euler number \(9H\) over this surface. Its first homology over the integers is
\[
                     \mathbb Z^{\,2g}\oplus\mathbb Z/(9H).
\]
At \(g=0\) the same fundamental-group calculation gives a cyclic group of order \(9H\), hence a lens space. This argument leaves the genus-zero lens parameter undetermined. For the full/full stock every input at size \(H\) therefore gives the same underlying closed manifold, while the branch-graph covering actions remain distinguishable.

## The noncommutative branch relators

Compose permutations rightmost first and read the lifted groupoid words in traversal order. Contract the disk covered by the three nonmatching colours. The other projection edges can all be based by paths in this disk. Its time-conjugacy relations transport the time arrow from any sheet to any other with the same value \(t\), since every intervening baseline loop is already trivial. A traversal \(L_j\to R_{\pi(j)}\) through the matching has generator \(x_j\); the reverse traversal has word \(x_j^{-1}\) and the fixed leaf has trivial meridian. This is the unabelianized version of the [slit and disk presentation](an-integral-quotient-for-the-two-window-axis-filling.md#the-ungated-cover).

Write \(a_j=t^{-1}x_j\). A left or leaf orbit of the filled meridian \(\theta=tD^2\) traverses the \(x\)'s backwards, with a \(t\) after each. In a lane of row permutation \(B\in\{1,P,Q\}\) this gives the forward cyclic product of the \(a\)'s equal to one on each \(B\)-cycle. In particular \(a_j=1\) on every identity row. At an unchanged seam \(tXt^{-1}X^{-1}\) reads \(x_jt^{-1}x_{j-1}^{-1}t=1\), hence \(a_j=t^{-1}a_{j-1}t\). Within the windows choose generators so that
\[
     a_{15u+i}=t^{-i}p_ut^i\quad(i=0,1,2),\qquad
     a_{15u+i}=t^{-i}q_ut^i\quad(i=6,7,8).
\]
At a changed seam one side is an identity row. More explicitly, a left discrepancy step reads \(t a_j t^{-1} a_{\pi^{-1}(\pi(j)-1)}^{-1}\). If the previous row is identity these steps multiply the conjugated \(a_j\)'s around the current row cycle; if the current row is identity they multiply inverses of the previous row's \(a\)'s in reverse order. These are precisely the existing row relations. A right discrepancy orbit gives the same relator up to cyclic conjugation and inversion by following the alternating cycle from its other shore. The left and seam relations have therefore reduced to the cyclic products of \(p\)'s along \(P\) and \(q\)'s along \(Q\).

On the right bank, take three successive \(\theta\) steps, bringing the lane back. Put \([e,w]=t^ewt^{-e}\) in the next table only. A right step crosses two matching bands forwards and then crosses time. In each three-step word the six matching lanes are \(i+1,i+3,i+6,i+8,i+11,i+13\bmod15\). Substituting \(x=t a\) and moving the nine time letters to the right gives the following words *before* their final \(t^9\).

| Initial lane | Ordered factors for the three steps |
|---|---|
| 0 | \([0,p_u]\,[-2,q_{Pu}]\,[-3,q_{QPu}]\) |
| 1 | \([-1,p_u]\,[-3,q_{Pu}]\) |
| 2 | \([-4,q_u]\,[8,p_{P^{-1}u}]\) |
| 3 | \([-4,q_u]\,[7,p_{P^{-1}u}]\) |
| 4 | \([-5,q_u]\,[7,p_{P^{-1}u}]\,[6,p_u]\) |

Rows 1, 2, and 3 return to the very same coarse site. The equality of the closed words for rows 2 and 3 forces \(t\) to commute with every \(p_u\). Row 1 now gives \(q_{Pu}=t^{-9}p_u^{-1}\), so \(t\) commutes with every remaining generator. These formulas imply both neutral relations in rows 2 and 3. The word including \(t^9\) on row zero becomes \(q_{QPu}\); its return is \(P^{-1}QP\), so closing the orbit gives an existing \(Q\)-cycle word. Row 4 gives \(p_u\) with return \(P\), again an existing relation. This accounts for every axis elevation, including nonfull return cycles.

Writing products in the indicated forward cyclic order, the entire group is therefore
\[
 \left\langle t,(p_u)\ \middle|\
   [t,p_u]_{\rm comm}=1,\quad
   \prod_{u\in B}p_u=1\ (B\in{\rm cyc}(P)),\quad
   \prod_{w\in W}p_{P^{-1}w}^{-1}=t^{9|W|}\ (W\in{\rm cyc}(Q))
 \right\rangle.
\]
The [independent presentation check](verify_circle_bundle_two_windows.py) starts with all \(15H\) matching generators and the unreduced seam and axis words. For every \(P\) at \(H=1,3,5\) it compares abelianization and all index-two subgroup abelianizations against the usual circle-bundle presentation, across genus zero, one and two.

## Identifying the closed manifold

Make a black oriented polygon for each \(P\)-cycle, with side words \(p_u\), and a white polygon for each \(Q\)-cycle, with the negative side words above. Glue equal edges with opposite orientations. The head of edge \(u\) is the tail of \(Pu\) in the black boundary. In the white boundary its tail is the head of \(P^{-1}QP u\). The endpoint orbits are consequently the cycles of \(QP=T^{-1}\). There is one vertex, and this polygon surface is dual to the connected bipartite dessin. Its Euler characteristic is \(1-H+c(P)+c(Q)\).

Take a product circle bundle over its one-skeleton. Attach the black polygon bundles with zero obstruction to extending the section and the white bundles with obstruction \(9|W|\). This gives exactly the displayed group, with \(t\) the fibre. The Euler class evaluated on the oriented surface is the sum \(9H\), up to the choice of signs for the circle and the surface. Equivalently the standard presentation has central \(t\) and a genus-\(g\) surface relation equal to \(t^{\pm9H}\). [Circle bundles and their group presentation](https://users.monash.edu.au/~ahammerl/hps-seifert.pdf#page=22)

For \(g\ge1\) this group has a nontrivial infinite center and is not cyclic. It cannot be a nontrivial free product. Prime decomposition, together with Poincaré for simply connected summands, makes the original manifold prime; the orientable exceptional prime \(S^1\times S^2\) has a different group. The original manifold is therefore irreducible. Its positive first Betti number gives a closed incompressible surface by compressing a nonzero oriented homology representative. The circle bundle has the same properties. Waldhausen's homeomorphism theorem for sufficiently large closed orientable irreducible three-manifolds now identifies their homeomorphism types. When \(g=0\), geometrization for closed manifolds with cyclic fundamental group gives the stated lens-space conclusion. [Waldhausen's theorem as stated in Orlik](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/orlik.pdf#page=141)

## Filling a regular fibre and keeping the surface dessin

The genus-\(g\) surface is a degree-\(H\) branched cover of \(S^2\) with monodromies \(P,Q,T\) in the corresponding cyclic order. Pullback multiplies the Euler class by \(H\). Thus for \(g\ge1\) the same abstract manifold is obtained by pulling back the Euler-nine circle bundle on \(S^2\). It has a fibrewise nine-fold cover, of Euler number \(H\), which covers the Hopf bundle branched over three regular fibres of \(S^3\).

In this bundle model remove one regular fibre at a point off the embedded dessin. Its exterior is \(S_{g,1}\times S^1\). Filling the **fibre** slope rounds this into the identity open book of \(S_{g,1}\), whose closed manifold is \(\#^{2g}(S^1\times S^2)\). To see the last equality, the Heegaard surface is the double of the page and the two handlebodies have identical disk systems from any cut system of the page. The punctured page with the entire marked dessin survives. This material construction costs \(O(H)\): triangulate the two-dimensional dessin chart with a puncture in its face using \(O(H)\) triangles, take a constant subdivision of its product with the circle, and attach the fibre-slope cap on the puncture. Restoring the original Euler-\(9H\) filling in this same model costs at most \(O(H)\) with repeated unit changes on a constant-size puncture chart. The rigidity identification is an identification of domains; this cost tracks the horizontal dessin, and gives no complexity bound for the image of a specified edge of the original clock triangulation under the homeomorphism.

To cap directly to \(S^3\) while carrying the surface map, two complete curve systems for the two handlebodies of a standard Heegaard splitting suffice. Put their traces on opposite sides of the marked surface chart. The material cost is \(O(H+L)\) if their combined number of passages across its edges is \(L\); their mutual intersections are on different levels. A fixed finite palette retains the map in the resulting triangulation. For the factorial full/full stock this would preserve a superexponential count if \(L=o(H\log H)\) on a subfamily of size \(\exp(\Omega(H\log H))\). The circle-bundle identification and the single fibre filling give the linear-size intermediate free-manifold model; they do not provide those short complementary systems. [Two disk systems and their actual mesh cost](separate-disk-fillings-of-one-face-maps.md)
