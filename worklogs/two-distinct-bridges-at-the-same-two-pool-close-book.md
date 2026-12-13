# Two distinct bridges at a two-pool boundary fold

A single primitive compression and boundary fold can supply two independent degree-two bridges between the resulting physical \(PF\) edges. Flattening the second bridge leaves the first as a material edge. In this construction the two incidences of that retained edge on the merged \(PF\) both stay in the numerical bank. It supplies a local two-bridge operation; the opposite-bank name required to recover the permutation remains missing. [Prepared two-pool handlebody](preparing-the-white-guards-in-the-two-pool-handlebody.md)

## Two actual pairs of guards

Use the coned cut handlebody and one of its primitive triangular-prism compressions, at site \(i\). In the four-edge boundary fan at \(W\), keep the fan coned to \(P\) while shortening it. With three consecutive directions \(A,J,B\) in this fan, its two tetrahedra over \(WAJ,WJB\) share \(PWJ\). Change these cones to the cones over the other two triangles of the quadrilateral. A native implementation layers on the boundary edge \(WJ\), which had degree two, and performs a 3-to-2 move on its now degree-three old copy. The two resulting tetrahedra are \(PWAB,PJAB\). This operation makes the new outer triangle \(WAB\) a literal cone base. Do this twice. The last middle edge is \(WD\), with exposed boundary triangles \(WDF^+,WDF^-\). Their adjacent tetrahedra are \(PWDF^+,PWDF^-\), sharing \(PWD\). Here \(F^+,F^-\) are the two front daughters after the primitive handle was attached.

Close the book along \(WD\). Its fold identifies \(WF^+,WF^-\) and also \(DF^+,DF^-\). There are now two pairs of guards with the two distinct \(PF\) edges. The \(W\)-pair shares the physical \(PW_i\) and \(WF\); the \(D\)-pair shares \(PD\) and \(DF\). Split \(W\) at the bigon of its two guards, leaving its new degree-two bridge in place. Split \(D\) at its own bigon. The two new bridges have the same pair of opposite \(PF\) edges, so flattening the \(D\)-bridge merges those axes. Only the two tetrahedra of the second bridge are removed. A split of the first bridge itself would instead put an intermediate \(PF\) edge between two successive bridges. [Native one-compression fixture](verify_two_bridges_at_a_two_pool_front.py)

## Location of the surviving edge

Before either split, the two cones supporting the book stand between the \(W\)- and \(D\)-guard faces at the two daughters. In each daughter the direction toward \(D\) is on the pocket side of the \(W\)-guard. After the \(W\)-split, one new tetrahedron straddles the two white daughters at each former \(W\)-guard. Flattening at \(D\) joins the two sectors of the intermediate region. On the merged axis this region reads, up to reversal,
\[
 V_{i-1},\quad W_{\mathrm{out}},\quad W_{\mathrm{in}},
 \quad D_{\mathrm{near}},\quad W_{\mathrm{in}},\quad
 W_{\mathrm{out}},\quad V_i .
\]
Indeed the first and last sectors are the original guards at the two numerical markers. The next two crossings of the \(W_{\mathrm{out}}W_{\mathrm{in}}\) edge are the surviving bridge tetrahedra. The cones that used to support the book give the two remaining sectors against the same \(D_{\mathrm{near}}\) direction after the \(D\)-flatten. The other daughter of \(D\) is in the displaced piece. In particular neither occurrence of the retained \(W\)-bridge provides a numerical name in that piece.

There is a planar constraint behind this outcome. In the link sphere of \(P\) before the flatten, a degree-two bridge with opposite \(PF\) directions \(f_+,f_-\) gives a simple arc between them, crossing the edge between the bridge's endpoints in its two incident link triangles. The primitive handle also supplies a material arc between the same directions from the \(PF^+F^-\) face. When the two bridge arcs and the material arc have mutually disjoint interiors, identifying the two directions by contracting one bridge arc leaves two simple loops with one common vertex in a sphere. Their pairs of ends cannot alternate there. A crossing of the two registrations would require extra incidence beyond such parallel arcs.

The verifier tries the cone-preserving physical moves and both native edge flattening predicates. It checks the merged edge, the handlebody boundary genus and integral homology, the degree of the retained edge, and both occurrences between the true numerical markers on the merged edge link. It recognizes the genus-one result as a ball. These are one-step tests on the specified family.
