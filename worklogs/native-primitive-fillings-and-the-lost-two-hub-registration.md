# Primitive compressions fill the two-hub inputs at linear cost

Start with the \(g!\) rooted genus-\(g\) dessins in [the two-hub construction](factorial-dessins-with-many-identity-crossings-at-their-vertices.md#independent-hub-orders-at-black-and-white). There is a sequence of native face-table operations that starts with the first handlebody and finishes with a triangulated ball on \(37g+4\) tetrahedra. Doubling along its boundary gives \(S^3\) on \(74g+8\) tetrahedra. The moves change some of the original internal face pairings. A census through genus five tests whether the resulting ball still determines which permutation was used.

## Starting with the cut-open first handlebody

The first meridian \(\alpha_i\) goes through the four triangles \(+x_i,-A^{-1}y_i,+y_i,-x_i\). Its turns are the short white turn \(-A^{-1}y_i\) to \(+y_i\) and the short black turn \(-x_i\) to \(+x_i\). Its crossing edges, in order, are \(BW_{x_i},WF_{y_i},BW_{y_i},BF_{x_i}\). Different meridians have disjoint normal segments. Only the omitted singleton curve uses the long face turn.

Split each crossed triangle at its normal segment and triangulate the remaining quadrilateral. Cutting the surface along the \(g\) meridians gives a sphere with \(2g\) square holes. Cone each square to its own centre and cone the resulting entire sphere from \(P\). Pair corresponding triangles of the two cap squares for each \(i\). This gives an actual \(20g+2\)-tetrahedron handlebody with the working surface as its exterior boundary. The original \(B,W,F\) are single vertices before the spot identifications. In particular there is one physical \(PF\) direction and one initial \(PW\) direction. For every \(j=0,\ldots,g\), writing \(x_0=0\), there is an actual triangular \(PWF\) face at \(WF_{x_j}\). [Cut, cone and spot face table](verify_two_pool_coned_cut_handlebody.py)

Insert a doubled \(WF_{x_j}\) boundary bigon with third corner \(V_j\) at each such face. Separate the \(PW\) sectors by \(g\) zero-to-two moves. This uses \(4g+2\) tetrahedra, creates the physical edges \(V_{j-1}V_j\), and leaves one sector between the two flanks of each station \(j\). Its two faces \(PWF\) initially share \(PF\) and a private \(PW_j\), with distinct boundary \(WF\) edges. A separate sector contains the wrap from \(g\) to \(0\). [Preparation face table](verify_two_pool_native_guards.py)

## The native 2-handle and its returning directions

Let \(m_i\) be the original intersection of \(\alpha_i\) with \(BF_{x_i}\), and \(c_i\) the common centre of the two paired cap spots. The loop \(\beta_i\) consists of \(BF_{y_i}\) and the two parts of \(BF_{x_i}\), so its vertices are \(B,F,m_i\). It meets the first meridian \(\alpha_i\) once, and misses every other first meridian after smoothing at \(B,F\). In the original cut handlebody the sheets \(PBF_{y_i},PFm_i,PBm_i\) and the two distinct sheets \(Pm_ic_i\) form an annulus. One boundary is \(\beta_i\). Its other boundary consists of the two distinct edges from \(P\) to the two old spots at \(c_i\). The two \(Pm_i\) directions on the spot sides are distinct as well.

Open these five faces. Insert the product of the annulus with an interval, collapsing interval fibres over its inner boundary. The three triangles with two moving \(\beta_i\) corners contribute two tetrahedra each, and the two with one moving corner contribute one each. The resulting boundary annulus has three quadrilaterals. Attach a triangulated triangular prism on them, leaving its two triangular caps exposed. The complete 2-handle costs eleven tetrahedra. All earlier tetrahedra survive as parameter tetrahedra.

The two surviving flanks now end at distinct \(F\) daughters. On the \(W\) boundary link the arc between them passes through the four corners from \(WF_{x_{i-1}}\) to \(WF_{x_i}\). The only intervening station is \(y_i\) in the order \(K\). Each of those four old corners gives a single triangle at \(W\) in the specified normal subdivision. Two boundary layers shorten the link path to two edges. Book-closing on its middle direction merges both true front \(F\) vertices and their two flanking \(WF\) edges. Their two \(PF\) directions remain distinct.

The two saved triangles \(PWF\) now share both \(WF\) and \(PW_i\). Their two arcs in the link of \(W\) form a simple bigon. Split \(W\) along it, then flatten the new degree-two edge. This merges the two \(PF\) directions at zero net tetrahedra. It leaves one interior \(W\) daughter and one working boundary daughter. Equivalently the old \(WF\) edge can first be moved off the boundary by layering a flip and its inverse; those two tetrahedra shell away after the split and flatten. [Boundary link operation and following guard](verify_boundary_wall_fusion_with_future_guard.py)

The small \(B\) sector cut off at station \(i\) uses only its two incident old triangle corners. The other \(B\) sectors keep their common backing direction. The paired spots at \(m_j,c_j\) for \(j\ne i\) retain their two original sides. All remaining \(F\) slots recover their one physical \(PF\) after the wall move. The later \(W\) flanks have disjoint boundary pockets and retain their own \(PW_j\) on the boundary daughter. These are the data used by the next eleven-tetrahedron attachment. The program performs all \(g\) attachments on the same changing boundary, in numerical order. It checks validity, orientability, boundary genus and integral homology after each whole move. Its exact net cost is \(13g\) beyond the prepared handlebody.

A single primitive 2-handle cancels a handle of the first handlebody. Here the annulus of each later attachment runs to its own paired disk spots, whose small core crosses that meridian disk once. The first cuts on other spots leave the remaining cores and their disk pairings available. Alternatively the spot pairs give a free generator basis of the initial handlebody. Each attachment adds the normal relation of its own two-edge core; this core is joined to \(\beta_i\) by the material five-face annulus. Book closings and relative wall changes preserve the manifold. After all \(g\) attachments the group is trivial and the connected boundary is a sphere. Capping and applying Poincaré and PL Schoenflies gives the ball.

## What the output records

Name the two insertions in the final \(PF\) link from each wall fusion \(O_i,I_i\) according to whether its \(W\) corner is on the boundary or interior. Let \(Y_i\) be the old face containing \(PF\) and the midpoint of \(WF_{y_i}\). The material \(V_j\) witness is the face \(PFV_j\), and the numerical \(V\)-vertices still have their original path. The circular list, up to reversal and starting corner, is
\[
 V_0,O_1,V_1,\ldots,O_g,V_g,\quad
 I_{\pi(g)},Y_{\pi(g)},\ldots,I_{\pi(1)},Y_{\pi(1)} .
\]
Splitting \(PF\) at \(BF_{x_i},BF_{y_i}\) gives two cyclic intervals. Reopening both daughters on opposite flanks of the \(x_i\) end and joining them keeps the two long intervals in order. The little portions at \(x_i\) become adjacent at the old \(y_i\) slot. The rooted numerical path therefore names the outer seams. Both tetrahedra incident to the path edge \(V_{i-1}V_i\) meet the boundary \(W\), so that edge supplies no direct incidence with the interior \(W\) at \(I_i\).

For the census below each permutation was used exactly once. Regina's unlabelled isomorphism signature identifies the balls. Each distinct resulting signature was recognized as a ball, and its double as \(S^3\). The final column also flags the first prepared flank, keeps the local corner numbers and all the finite protocol roles used by the checker, and distinguishes \(I,O,Y,V\) facets and path edges by role. The integer \(i\) in the displayed diagnostic list is available to the program from the construction history. It is not part of that palette.

| Genus | Rooted inputs | Tetrahedra per ball | Ball signatures | Doubled \(S^3\) signatures | Rooted protocol codes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 41 | 1 | 1 | 1 |
| 2 | 2 | 78 | 1 | 1 | 1 |
| 3 | 6 | 115 | 1 | 1 | 1 |
| 4 | 24 | 152 | 1 | 1 | 1 |
| 5 | 120 | 189 | 1 | 1 | 1 |

Run \(\texttt{PYTHONPATH=/tmp/tetra-regina-runtime python3 worklogs/verify_two_pool_complete_native_filling.py --census 5}\) with Regina 7.4, or omit the environment prefix with the package already on the Python path. The joined verifier reads true face incidences and edge links after mutation. Distinguishing the two shores of an individual \(\alpha_i\) or adding a fixed finite palette to the common terminal cannot by itself encode factorially many assignments. A geometric connection from each numerical station to its interior seam would change the terminal material. [Complete verification and census](verify_two_pool_complete_native_filling.py)
