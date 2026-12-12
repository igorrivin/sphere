# Saving three edge stars per input sphere

Let a flag simplicial \(S^3\) with \(n\) tetrahedra have an ordered edge \(e=ab\) of degree \(d\). Orient and start its rim \(C=\operatorname{lk}(e)\). Choose two disjoint rim edges \(f=xy\) and \(g=uv\) at fixed positions in this order, of degrees \(h,j\). Assume
\[
              V(\operatorname{lk} f)\cap V(\operatorname{lk} g)=\{a,b\}.
\]
Let \(F\) count these isomorphism classes with all parameters fixed. If the indicated rims, positions and degrees occur, the unrestricted sphere growth rate satisfies
\[
             \lim_N S_N^{1/N}\ \ge\ F^{\,1/(n-d-h-j+4)} .
\]
Here \(d,h,j\ge4\). For the same marked stock this saves another \(j-3\) tetrahedra per entry beyond the two-direction bound. An ordinary flag donor has no tetrahedron containing both \(f\) and \(g\). One specially chosen sphere per row supplies the missing tetrahedron. The star of \(g\) then needs a repair because the earlier junction vertices of the row lie in both transverse links. [Edge-star words and the perpendicular two-direction construction](edge-star-joins-with-a-readable-interval-of-donor-sizes.md)

## The spacer and three stacks

There is a fixed simplicial spacer sphere with the same \(e\)-fan, the same two marked rim edges and exactly one tetrahedron \(xyuv\). In the disk bounded by \(C\) cut off the gaps between \(y\) and \(u\) and between \(v\) and \(x\) by diagonals when needed. This leaves the quadrilateral \(xyuv\). Triangulate its two outside gaps arbitrarily and introduce the diagonal \(xu\) in the quadrilateral. Cone this polygon disk to \(a\), layer one tetrahedron to flip \(xu\) to \(yv\), and cone the new upper disk to \(b\). This is a ball with the suspension boundary \(\{a,b\}*C\). Its two cones have distinct cone vertices, and the layered tetrahedron supplies the only interior diagonal absent at the lower stage. Attaching \(e*C\) gives the spacer. Denote its size and transverse degrees by \(n_0,h_0,j_0\).

Form an \(e\)-stack with this spacer first and then \(k\) independently selected ordinary donors. All rim identifications preserve the chosen start and direction. Removing each donor's \(e\)-fan leaves a ball; joining these balls along their cone doors and capping the stack by one fan preserves \(S^3\). The row is simplicial. The rim is induced and the cone doors are full in all the ordinary exteriors by flagness. Thus only the spacer can supply an extra simplex on vertices of \(C\), and gluing it first introduces no duplicate simplex. A simplex meeting a private vertex is in its own letter. The new cap edge between the two end tips was absent, and all its boundary faces have their original identifications.

Each transverse edge meets the old axis in one tetrahedron. Its link in every opened donor is a path from its entrance tip to its exit tip. In the row these paths concatenate and the final cap edge closes the cycle. The \(f\)- and \(g\)-degrees in the row are
\[
             H=k(h-1)+h_0,\qquad J=k(j-1)+j_0.
\]
The \(xyuv\) tetrahedron in the spacer survives. Thus \(g\) is now an edge of the \(f\)-rim. In an ordinary open letter neither path has an internal vertex on \(C\): an additional common neighbour of the ends of \(f\) or \(g\) on that induced cycle would give a triangle in it. The two path interiors are also disjoint from one another by hypothesis. Hence the common vertices of the two full row links are precisely all \(k+2\) junction and end tips, together with a fixed set of internal spacer vertices. Let \(B_k=k+O(1)\) be their number.

At every junction between two ordinary donors write \(w\) for the common tip. The two tetrahedra on the face \(uvw\) have opposite vertices \(z_L,z_R\) private to the respective adjacent donors. Indeed each opened link path of length \(j-1\ge3\) has a private interior site on either end. These opposite vertices are distinct and nonadjacent, since no single old simplex meets the two private vertex sets. The simplicial \(2\)-to-\(3\) move on \(uvw\) therefore applies. It puts in the single new edge \(z_Lz_R\); its replacement cluster has precisely one tetrahedron on \(g\), with the new edge opposite \(g\). This deletes \(w\) from the \(g\)-rim, increases the row size by one and decreases its \(g\)-degree by one. The chosen clusters use disjoint tetrahedra and distinct new edges. They miss the \(f\)-star because the only tetrahedron on \(f,g\) is in the spacer. At each of the remaining \(B_k-(k-1)=O(1)\) shared sites, stellarly subdivide \(uvw\) instead; this adds four tetrahedra and replaces the site in the \(g\)-rim by a private new vertex. These boundedly many moves can be made after the \(2\)-to-\(3\) moves in a prescribed link order.

The two links now have disjoint vertex sets. The row size and its new \(g\)-degree are
\[
 n_R=d+k(n-d)+(n_0-d)+(k-1)+4[B_k-(k-1)],\qquad J'=J-(k-1).
\]
The repaired row is simplicial, though it need not be flag.

Now stack \(l\) of these independent rows on \(f\), aligning the oriented edge \(g\) in their common \(f\)-rim, and cap again. The result is a sphere of size \(n_C=H+l(n_R-H)\). The \(g\)-degree is \(G=1+l(J'-1)\). The closed \(g\)-star is embedded. Around \(g\) the opened rows give simple \(g\)-link paths whose endpoints are the two \(f\)-axis tips. All their interior sites lie outside the common \(f\)-rim by the repair. Only the successive tips are identified, and the cap gives one closing edge between the end tips. Consequently the rim of \(g\) has distinct vertices, each distinct from \(u,v\). Its tetrahedra, including their faces, give an ordinary embedded fan even if unrelated simplices of the column have the same vertex lists.

Finally stack \(t\) columns on \(g\) and cap. The last output is a generalized triangulated \(S^3\) of size
\[
            N=G+t(n_C-G),\qquad
            \lim_{k,l,t\to\infty}N/(klt)=n-d-h-j+4.
\]
All outside identifications are inherited from the actual sphere tables. In particular the last fan removal uses a ball with embedded boundary. Positivity of the limiting denominator also follows directly in this setting: the two already removed data stars \(e,f\) and the third data star \(g\) have no triple intersection of tetrahedra; the \(ef,eg\) overlap by one tetrahedron each and \(fg\) do not overlap. Thus \(n-d-h-j+2\ge0\), before adding two per ordinary junction for the size and degree changes.

## Reading the array

It suffices that the inverse hints have \(o(klt)\) log choices for the fixed donor parameters. Guess one flag for the last cap, with its two tips and oriented rim edge. In the opened stack also guess the set of its \(t-1\) planted internal cone tips. There are at most \(\binom{4N}{t-1}\) such choices. For a planted tip \(s\), its triangle on each known physical \(g\)-rim edge \(v'w'\) is unique. In a column \(v',w'\) are distinct and lie *outside* its common \(f\)-rim. Indeed this holds for every remaining site of each opened row's \(g\)-link as well as the \(f\)-junction tips. No two distinct \(f\)-row exteriors share both these vertices. The only possible two such vertices of a cap simplex are the two ends of the stack, whose connecting edge belongs only to the cap for \(l\ge3\). Within a single repaired row there was at most one triangle on the specified three vertices by simpliciality. The cap at \(f\) also cannot duplicate a three-vertex face with both end tips. Hence the corresponding \(g\)-door triangle was unique in the column at that tip and edge. In the final \(g\)-stack the two adjacent copies have precisely that same door triangle glued. The recovered disks are mutually interior-disjoint, and cutting and capping yields the ordered columns. This argument only uses uniqueness at the *planted* tips in columns, so additional cone disks in the output are harmless.

For each column guess the flag of its \(f\)-cap. The repaired rows were simplicial and all have known size \(n_R\); the ordinary [one-edge inverse for simplicial letters](edge-star-joins-with-a-readable-interval-of-donor-sizes.md#joining-spheres-along-the-rim) recovers all of them, even in a generalized column. In each recovered row choose the oriented \(g\)-edge and one directed site of its link. Knowing which link began at the spacer gives the inverse repair schedule on the circle: the spacer has a fixed link path, and each ordinary letter originally supplied \(j-1\) link edges. The stellar moves retained one site and each \(2\)-to-\(3\) move replaced a marked junction by one edge between its old neighbours. Thus all surviving stellar centres and all new edges are specified by the fixed positional pattern. Undo the stellar moves and the \(3\)-to-\(2\) inverses in reverse order. Each bistellar inverse regains its junction face with its existing junction vertex \(w\). The old row and its \(e\)-cap flag now recover all its ordinary donors. The spacer's known size comes first, followed by the fixed ordinary size. One can also specify its cutting tip in the row at a polynomial cost. For fixed-size simplicial letters the cone-disk spacing proves uniqueness of a seam at any prescribed cumulative volume.

Each column hint costs \(O(\log(2+n_C))\) nats, and each row's edge and flag choices cost \(O(\log(2+n_R))\). Reading the last marked tip set, the column flags and the row hints therefore costs
\[
                 O\big(t\log(2+n_C)+lt\log(2+n_R)+\log(2+N)\big)=o(klt).
\]
Take \(k=l=t\) tending to infinity, for instance. Thus \(F^{klt}\) ordered donor arrays, divided by this subexponential multiplicity, give the asserted bound at exact output sizes. [Existence of the all-size rate](../sphere-growth-alternatives.md)

## An explicit family with a strict third rebate

Begin with \(C_a*C_d\), \(a,d\ge6\), writing the two vertex cycles as \(A_0,\ldots,A_{a-1}\) and \(D_0,\ldots,D_{d-1}\). Take \(e=A_0A_1\), \(f=D_0D_1\), \(g=D_3D_4\). For each \(i=2,\ldots,a-1\), in that order, subdivide the edge \(A_iD_{\epsilon_i}\) with \(\epsilon_i\in\{0,1\}\). Each subdivision preserves flagness: a clique containing the new midpoint uses at most one old endpoint and its remaining vertices form a clique in the old edge link. A clique of old vertices that does not contain the cut edge was an unaffected old simplex. The \(e\)-star and the \(g\)-star never meet the cut edges in a tetrahedron. Each move replaces \(A_i\) in the \(f\)-link by a fresh vertex, leaving \(h=j=a\), and no fresh vertex lies in the \(g\)-link. Only \(A_0,A_1\) now lie in both links. The \(g\)-link reads the old \(A_i\) in order from \(e\); exactly the chosen adjacency \(A_iD_{\epsilon_i}\) is missing, so the marked sphere reads the entire binary word.

Initially each selected mixed edge has degree four. A previous split can raise the degree of the next such edge only when the two cut edges are disjoint opposite edges of a common tetrahedron. Among earlier indices this happens only at \(i-1\) with the opposite bit, in one tetrahedron. If the bits agree, only one of the two new tetrahedra from an affected old tetrahedron retains the current edge. Thus words with \(s\) bit changes give \(F\ge 2\binom{a-3}{s}\) at exactly \(n=ad+4(a-2)+s\). Since \(j=a>5\), the denominator improves strictly over the two-direction estimate on this same marked inventory. This example does not improve the numerical unrestricted rate already certified from the broader sphere census.

## Intrinsic cost for a flag donor with many axes on one rim

There is a geometric constraint if a flag donor uses \(q\) vertex-disjoint rim edges as transverse axes \(f_i\) of degrees \(h_i\). Write \(H=\sum_i h_i\) and let \(U\) count tetrahedra outside all these stars and the first-axis star. No endpoint of \(f_j\), \(j\ne i\), belongs to the link of \(f_i\): it would have to be adjacent on the induced cycle \(C\) to both ends of \(f_i\). Thus the transverse stars have disjoint tetrahedron interiors. Each meets the first star in exactly one tetrahedron, giving \(n=U+d+H-q\).

The \(2h_i\) boundary faces of the \(f_i\)-star each have one outside supporting tetrahedron. Neither another full transverse axis nor an extra transverse endpoint can lie in one of these faces, except the one end of \(f_i\). An outside tetrahedron containing \(e\) can support only the two faces consisting of \(e\) and one end of \(f_i\); indeed its remaining vertices form an edge of \(C\) and no other rim vertex belongs to the \(f_i\)-link. Every remaining outside support is counted in \(U\). For a fixed \(i\), a support contains only one end of \(f_i\), and at most two vertices of its induced link cycle (three mutually adjacent vertices of that cycle are impossible). Thus it supports at most one boundary face for \(i\). To support such a face it needs two vertices outside *all* transverse endpoints. This allows at most two different \(i\) per tetrahedron. Consequently \(U\ge H-q\).

On the first star, the two cone faces over each of the \(d-q\) unselected rim edges have outside supports in \(U\). An outside support cannot contain three rim vertices since the rim is induced. A transverse axis in a support would therefore itself have to be the selected sector of that cone face. Each support contains only one of \(a,b\) and at most two rim vertices, so these are \(2(d-q)\) different tetrahedra. Since \(2q\le d\), this also yields \(U\ge d\), whence
\[
                           n\le 3U .
\]
In particular a savings programme using intrinsic stars on a common rim and aiming to remove all but \(o(n)\) tetrahedra must change the induced-rim hypothesis or the layout of its axes.

The [native checker](verify_three_transverse_edge_stars.py) constructs all 16 binary donors at \(a=d=6\), builds a \(2\)-by-\(3\)-by-\(2\) stack of 639 tetrahedra, recovers the transverse seams with their full generalized face pairings, checks both local repair inverses and verifies sphere recognition with Regina.
