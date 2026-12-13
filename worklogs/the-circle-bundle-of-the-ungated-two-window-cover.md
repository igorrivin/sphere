# The ungated two-window space is a circle bundle over the dessin surface

Let \(P,Q,T\) act on \(H\) coarse sites with \(T\) the long cycle and \(TQP=1\). The [15-lane construction](two-window-matchings-with-spherical-axis-links.md) allows \(P,Q\) of any cycle types. Use its original disk before attaching the matching bands, omit the selective gate, and fill the axis with meridian \(tD^2\). Let \(g\) be the genus of the unicellular bipartite dessin on these \(H\) edges:
\[
                        2g=H+1-c(P)-c(Q).
\]
Here \(c\) counts permutation cycles including fixed points.

The closed domain is homeomorphic, up to orientation, to the oriented circle bundle of Euler number \(9H\) over this surface. Its first homology over the integers is
\[
                     \mathbb Z^{\,2g}\oplus\mathbb Z/(9H).
\]
At \(g=0\) this is \(L(9H,1)\) up to orientation. The map-level calculation below identifies the secondary branch link with three regular fibres and fixes the lens parameter. For the full/full stock every input at size \(H\) therefore gives the same underlying closed manifold, while the branch-graph covering actions remain distinguishable.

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

Take a product circle bundle over its one-skeleton. Attach the black polygon bundles with zero obstruction to extending the section and the white bundles with obstruction \(9|W|\). This gives exactly the displayed group, with \(t\) the fibre. The Euler class evaluated on the oriented surface is the sum \(9H\), up to the choice of signs for the circle and the surface. Equivalently the standard presentation has central \(t\) and a genus-\(g\) surface relation equal to \(t^{\pm9H}\). [Circle bundles and their group presentation](https://users.monash.edu.au/~ahammerl/hps-seifert.pdf#page=7)

For \(g\ge1\) this group has a nontrivial infinite center and is not cyclic. It cannot be a nontrivial free product. Prime decomposition, together with Poincaré for simply connected summands, makes the original manifold prime; the orientable exceptional prime \(S^1\times S^2\) has a different group. The original manifold is therefore irreducible. Its positive first Betti number gives a closed incompressible surface by compressing a nonzero oriented homology representative. The circle bundle has the same properties. Waldhausen's homeomorphism theorem for sufficiently large closed orientable irreducible three-manifolds now identifies their homeomorphism types. This argument on its own gives only the cyclic fundamental group for \(g=0\). The peripheral calculation below identifies the actual fillings in all genera. [Waldhausen's theorem as stated in Orlik](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/orlik.pdf#page=141)

## A fixed three-fibre link gives the actual secondary map

First merge the two unmarked clock branch values \(A_0,F\) to one meridian \(C\). Before the selective gate their two-value disk lifts to a single disk on the central orbit and trivial disks on the leaves. Its mapping torus has disk fibre, with the same outer-circle covering and time identification before and after merging. A prescribed boundary homeomorphism of a disk extends over the disk, with a unique unmarked isotopy class rel boundary. Equivalently the two disk-bundle solid tori attach to the same outer marked torus with the same disk meridian. Thus the unmarked domain and the probe using \(C,Z,X\) in the exterior of these disks persist. On the merged based generators \(Z,C\) the ungated clock turn acts trivially as words (it conjugates \(C\) by \(C^2\)). The cut exterior has generators \(z,x,c,t\), with \([t,z]=[t,c]=1\). Its branch and filling meridians are
\[
           z,\quad x,\quad c,\quad txt^{-1}x^{-1},\quad t(zxc)^2 .
\]

Forget the coarse coordinate \(u\). This gives an intermediate cover through the 45 sheets of the \(H=1\) example \(M_1\). Over the open edges the residual cover branches only on the following subset in \(M_1\): the central clock core, eight lifted joining-edge intervals, and fourteen lifted axis intervals. The indices are computed by following the displayed five meridians in the 45-sheet action, carrying formal coarse words on \(P,Q\) with \(TQP=1\). The nonempty coarse words are conjugate to \(P,Q,T\) or inverses. At each affected right axis preimage just two directions of the secondary branch set continue (one outlier pole and the single active discrepancy value). At each affected left or leaf preimage the directions are the two active poles, or one pole and the single active discrepancy. At an \(X\) vertex the initial two-sheet cover branched over the matching strands has two preimages of the discrepancy direction on its link sphere; both are active or both inactive. Consequently the indicated subset is an ordinary PL link \(J\). If a particular \(P\) or \(Q\) is trivial some of its components may be unbranched in that particular cover; retain the fixed \(J\).

The [elementary presentation certificate](verify_three_fibre_two_window_quotient.py) cuts out a regular neighborhood of \(J\). It lifts the two commutator relations to the 45 sheets, and attaches an orbit meridian precisely when its formal coarse word is freely trivial. A spanning tree in the lifted four-generator bouquet leaves 136 generators. The calculation uses 133 eliminations of a generator occurring once in a defining relation, eight multiplications of one relator by a conjugate of another, and one invertible free-basis change. Together with recorded peripheral paths these give
\[
 \pi_1(E)=\langle a,b,f\mid [a,f]=[b,f]=1\rangle=F_2\times\mathbb Z,
 \qquad E=M_1\setminus\operatorname{int}N(J).
\]
The unoriented meridional homology vectors in this basis are
\[
                       (1,0,0),\quad (0,1,0),\quad (1,1,-9).
\]
The meridian vectors come from all 23 lifted edge segments and the closed clock core counted among them. The verifier transports the words at each generator elimination and basis change; it works with integers and free reductions throughout.

The earlier presentation gives \(H_1(M_1)=\mathbb Z/9\), so the rank three of \(H_1(E)\) shows \(J\) has three components by the homology sequence for a link exterior in a rational homology sphere. The group of \(E\) has nontrivial center and is freely indecomposable. A simply connected sphere summand with boundary could have no torus boundary by duality, and closed simply connected summands are spheres. Prime decomposition therefore gives irreducibility. The Seifert fibre space theorem now applies to the infinite normal cyclic subgroup. In a Seifert fibration of this manifold the regular-fibre subgroup lies in the unique central infinite cyclic factor: a normal cyclic subgroup projects trivially to the nonabelian free factor. The orientable base orbifold has underlying surface with three boundary components. Its fundamental group has no finite nontrivial central subgroup (it is a free product with a free factor of rank at least two). The fibre consequently generates the full center, the base group is \(F_2\), and there are no cone points. This proves \(E\cong S_{0,3}\times S^1\). [Seifert fibre space theorem](https://onlinelibrary.wiley.com/doi/10.1155/2014/694106)

Every boundary circle of the pair of pants is primitive in its first homology. The first two coordinates of each displayed meridian vector are primitive as well. Each meridian therefore goes exactly once around its base boundary, so each filling extends the fibration by a regular fibre. The resulting oriented circle bundle over \(S^2\) has absolute Euler number nine, either by the three vectors or by its first homology. Its added cores are three ordinary fibres in \(L(9,1)\) up to orientation.

Finally the universal coarse transport is a homomorphism \(\pi_1(E)\to F(P,Q)\). From \(L_0\) take the \(C,Z\) tree paths to any of the 45 sheet roles and lanes without a coarse wrap. A matching traversal in lane 1 returned by those paths reads \(P\); in lane 7 it reads \(Q\). Thus the homomorphism is surjective. The central fibre goes to the center of the free group and is trivial there. The induced epimorphism \(F_2\to F(P,Q)\) is an isomorphism since finitely generated free groups are Hopfian. In particular the actual secondary covering over \(E\) is the pullback of the pants covering, with meridians \(P,Q,T\) up to the slit paths and orientation. The peripheral identifications extend over its standard branched disk fibres. This proves the circle-bundle identification, including the genus-zero lens parameter, directly from the merged branch map.

## Filling a regular fibre and keeping the surface dessin

The genus-\(g\) surface is a degree-\(H\) branched cover of \(S^2\) with monodromies \(P,Q,T\) in the corresponding cyclic order. Pullback multiplies the Euler class by \(H\). The merged cover realizes this pullback of the Euler-nine circle bundle on \(S^2\). It has a fibrewise nine-fold cover, of Euler number \(H\), which covers the Hopf bundle branched over three regular fibres of \(S^3\).

In particular independent filling slopes on the full preimage of these three physical fibres, or on any additional ordinary fibres, can give \(S^3\) only when \(g=0\). The drilled space projects onto the punctured base. Composing with capping its boundary surjects onto \(\pi_1(S_g)\) and kills every peripheral subgroup, so this quotient survives every choice of slopes. At genus zero the single fibre-slope change below does produce \(S^3\). Thus selective changes away from the fibre tori are necessary in positive genus.

In this bundle model remove one regular fibre at a point off the embedded dessin. Its exterior is \(S_{g,1}\times S^1\). Filling the **fibre** slope rounds this into the identity open book of \(S_{g,1}\), whose closed manifold is \(\#^{2g}(S^1\times S^2)\). To see the last equality, the Heegaard surface is the double of the page and the two handlebodies have identical disk systems from any cut system of the page. The punctured page with the entire marked dessin survives. This material construction costs \(O(H)\): triangulate the two-dimensional dessin chart with a puncture in its face using \(O(H)\) triangles, take a constant subdivision of its product with the circle, and attach the fibre-slope cap on the puncture. Restoring the original Euler-\(9H\) filling in this same model costs at most \(O(H)\) with repeated unit changes on a constant-size puncture chart. There is also a bound for the actual merged-cover probe. In the fixed 45-sheet model choose an ordinary fibre away from the three removed fibres and the edges of the \(C,Z,X\) probe. A PL graph misses a generic fibre by projection to the base. A fixed triangulation can include that fibre's product neighborhood, its meridian and fibre slopes, and the probe. Each of its \(H\) lifts is an ordinary degree-one copy, because the secondary cover is pulled back from the base. Change the filling on **one** such lift to the fibre slope. This costs a bounded number of tetrahedra beyond a constant-size refinement per sheet, preserves the lifted probe as a subcomplex, and gives exactly \(\#^{2g}(S^1\times S^2)\). When \(g=0\) this already yields \(S^3\). The bounded probe reads the coarse action up to sheet conjugacy; a rooted central sheet fixes position in \(C\), and forgetting that root costs at most \(45H\).

To cap directly to \(S^3\) while carrying the surface map, two complete curve systems for the two handlebodies of a standard Heegaard splitting suffice. Put their traces on opposite sides of the marked surface chart. The material cost is \(O(H+L)\) if their combined number of passages across its edges is \(L\); their mutual intersections are on different levels. A fixed finite palette retains the map in the resulting triangulation. For the factorial full/full stock this would preserve a superexponential count if \(L=o(H\log H)\) on a subfamily of size \(\exp(\Omega(H\log H))\). The circle-bundle identification and the single fibre filling give the linear-size intermediate free-manifold model; they do not provide those short complementary systems. [Two disk systems and their actual mesh cost](separate-disk-fillings-of-one-face-maps.md)
