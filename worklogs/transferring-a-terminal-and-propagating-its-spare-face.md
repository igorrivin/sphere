# Transferring a terminal and propagating its spare face

Consider a [single-cone lookup](nested-indexed-markers-on-a-single-lookup-edge.md) whose final face \(XUB\) is an ear. Its new centre \(Z\) has one true edge to \(B\), with degree two. Suppose \(Z\) and \(B\) also have faces on a common true \(XH\), with \(X,H,U,Z,B\) distinct. The terminal can be transferred there at zero net tetrahedra, reuniting the two daughters of the original lookup edge \(XU\). A consecutive numerical station can then gain a face on the second daughter of \(XH\) at the cost of two tetrahedra, while the old material receipt \(ZB\) survives.

## The exchange

Insert a \(0\)-\(2\) pillow on the specified \(XH\) using the faces \(XHZ,XHB\). It adds a separate true edge with endpoints \(Z,B\). Remove the original degree-two \(ZB\) by a \(2\)-\(0\) move. Its two tetrahedra lie over the two banks of the terminal ear; their faces containing the two old \(XU\) sides are matched in pairs by this move, so the two sides become a single true edge again. This deletes the two-tetrahedron terminal patch and preserves the other new \(ZB\) edge. In applying the exchange the old edge must admit the \(2\)-\(0\) move; the untouched neighbouring bank faces give its inverse pillow chart in the fixtures below, and the verifier checks the native eligibility explicitly. The split of the spare \(XH\) into two true edges remains. All the other source and numerical vertices still represent their original material points.

Consequently the eight-tetrahedron four-face lookup plus its terminal exchange costs eight tetrahedra. The stationary fifth-face cap to a master costs two more. A prepared bank can contain other old \(XU\) edges from training; the exchange restores the particular edge used by the query.

## Moving a neighbour across the split

Write \(e_+,e_-\) for the two spare daughters. The pillow contains two tetrahedra \(XH_+ZB,XH_-ZB\), where the subscript on \(H\) indicates which true \(XH\) occurs. They share the physical face \(XZB\). Suppose the next numerical station \(C\) has a tetrahedron \(XH_+BC\) sharing the \(XH_+B\) face with the first pillow tetrahedron. The four distinct material vertices remain in each tetrahedron below.

1. Flip the face \(XH_+B\) by a \(2\)-\(3\) move. Its opposite vertices are \(Z,C\). One new tetrahedron is \(XZBC\); it has the same physical \(XZB\) face as the old pillow tetrahedron. The other bank of that face is still \(XH_-ZB\).
2. Flip \(XZB\) by a \(2\)-\(3\) move. Its opposite vertices are now \(C,H\). The result contains \(XH_-BC\) and therefore a face on \(e_-\) with tip \(C\). The original \(XH_+C\) also remains a face on \(e_+\).

Both flips use a prescribed genuine pair of tetrahedra with distinct opposite vertices. No face of the numerical clock containing \(U\) participates. Directly following the old \(ZB\) edge, its degree changes from two to three and back to two. It remains joined to the printed source through \(Z\).

To prepare the numerical arc on a spare which sees the marker bank, one can use a two-face sum at \(XHD_j,XD_jU\) when installing each new training donor. Match the same two faces in a square-polygon join whose third and fourth square vertices complete the path \(H,X,U\). This imports the donor's \(XH\)- and \(XU\)-faces for the numerical arc onto the two existing physical edges. The nested \(XU\) wings are on the two sides of the imported arc, with the corresponding \(XHD_j\) bank on each side. The short intermediate donor is \(C_4*C_3\).

In the [native verifier](verify_transferring_terminal_to_a_spare_rail.py) a six-marker coupled bank pays ten tetrahedra for the lookup, the transfer and the two successor flips together. The check compares the actual number of \(XH\) daughters incident to \(C\), verifies both physical edges of the old receipt and the consecutive numerical edge, and recognizes the resulting sphere. A second check uses a fixed \(YHZ\) master cap on the other rail. It transfers four distinct terminals immediately or after all four writes, for all 24 orders, and checks the faces for the remaining numerical sites. The two-flip result assumes that the successor tetrahedron is present at the chosen pillow; its cost is local to that pair of sites.
