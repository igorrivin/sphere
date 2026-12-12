# The rank cuts cancel the handles created by separate socket gluings

The [reflected six-triangle sockets](staggered-two-lane-ends-and-reflected-rail-ports.md) may be disjoint on the boundary of an input ball. A common connected symmetric gluing disk is unnecessary for the following operation. Join corresponding sockets in two balls. The intermediate manifold is a handlebody of genus \(h-1\) for \(h\) sockets. The requested rank cuts themselves give two balls under the following local hypotheses.

Write \(H_i=F_i\cup P_i\) for each socket, with \(F_i,P_i\) disks meeting along their common binding interval \(Q_i\). The reflection exchanges front and rear disks. For each requested rank choose its source donor, either input independently at each socket. Take \(P_i\) to be the terminal front disk of that donor and \(F_i\) its rear disk, hence the other donor's front. The extra choice of side costs at most one bit per socket.

In the chosen donor assume there is a closed embedded 3-ball \(K_i\) between \(P_i\) and the requested page disk \(P_i(x)\), both meeting along \(Q_i\). Its trace on the boundary of that donor is \(P_i\) and a lateral disk between the two remaining boundary arcs of the pages. Its frontier inside that donor is \(P_i(x)\), properly embedded with boundary on the donor boundary. In particular the interior of \(K_i\) lies outside all socket disks. Require that it meet \(H_i\) exactly in \(P_i\), that it miss every other socket and that the \(K_i\) in any one donor be pairwise disjoint. Marked structures inside these balls move with them in the cut.

In the two-lane chart of the previous note, a threshold in an untouched terminal stock satisfies the hypotheses explicitly. With \(Q=AUV\) take
\[
                 K(x)=(Q*[x,\ldots,z])\ \cup\ (AU z y_L).
\]
The first term is a ball and the extra tetrahedron attaches along \(AUz\). The terminal front consists of \(UVz,U z y_L,AUy_L\). The new page consists of \(AUx,UVx\). The lateral boundary consists of the triangles from the \(A\)- and \(V\)-cones on the stock's rail segment and the triangle \(A z y_L\). They give the required lateral disk. Disjoint private stocks have disjoint supports. When a merged stock includes older seams, certificates for cuts across those seams must again satisfy the stated local conditions.

In the intermediate handlebody cut along
\[
                         D_i(x)=F_i\cup_{Q_i} P_i(x).
\]
These disks are mutually disjoint. For each source donor, cutting along its chosen \(P_i(x)\) bites off the balls \(K_i\), leaving a ball. This follows successively from proper disk separation in a PL ball, or by the explicit terminal products above. Each \(K_i\) remains attached to the opposite donor by its original front disk \(P_i\). The two copies of \(F_i\) now lie on different shores. These are precisely the identifications left after the cuts. Hence each component is one trimmed donor ball with the other donor's transferred \(K_i\) glued on disjoint disks, so both components are balls. The preliminary handlebody description follows by joining the balls at one socket and adding one 1-handle for each further socket. Its genus incurs no filling or triangulation charge in this operation.

On the first shore, a cut in the first list retains the prefix of that list. A cut in the second list instead adds its terminal segment to the entire first list. With the second list read in reverse these are cuts at the two respective ranges of ranks in the concatenation. This allocation statement does not alone identify a private terminal product for the next operation or restore all marked paths.

In the six-face socket the reflection identifies the source's \(y_R\) with the other donor's \(z\). The transferred terminal rail next to the *source's* \(z\) and the edge from that point to the *other* donor's recording point are on the same shore: the former lies in \(K_i\) and the latter in the receiving donor. The opposite joint has one germ on each shore. Its rail germ remains in the receiving donor and its receipt germ remains outside \(K_i\) in the trimmed source donor. This extra cut is at a fixed spot on the boundary arc of the chosen rear disk, away from \(Q_i\). The cut at the requested station is the other possible rail crossing in the untouched stock. This prices only the displayed strands. An iterated construction must still reconnect all inherited strands, keep a suitable family of terminal balls and return a single donor with its new sockets.

The [native verification](verify_staggered_two_lane_book.py) also builds connected input balls with three separate two-lane sockets apiece. After the three reflected gluings the connected boundary has genus two. All 64 vectors of source and station choices give two Regina-recognized balls. The checker records the component of each ordinary site in both original donors and verifies the transfer rule at every slot.
