# Copying a pair of facial slots to a bounded pivot

A local modification at one vertex dart of a one-vertex, one-face polygon schema can copy the two **facial** slots of its edge to a new rim whose two-pole pivot has short intervals on both sides. Thus proximity in the vertex rotation leaves room for an arbitrary permutation in the facial locations of the proposed receipt. The tetrahedral bridge preserving this receipt through the later operation on the copied edge remains to be supplied.

## A local six-dart replacement

Let the oriented vertex rotation contain \(x,d,C\), where \(d\) immediately follows \(x\) and \(C\) is the remaining circular interval. Keep the old mate involution \(m\) and add two pairs \(a,A\) and \(b,B\). Replace the consecutive string \(x,d\) by
\[
                        B,d,a,x,b,A.
\]
Written starting at \(a\), the new rotation is \(a,x,b,A,C,B,d\). Cutting \(a\) and contracting \(b\), or cutting \(b\) and contracting \(a\), returns \(x,d,C\) by the [two-pole pivot](a-linear-two-pole-resolution-of-every-polygon-schema.md). At the inserted stage \(a\) encloses just the old germ \(x\) and the new germ \(b\). One side of \(b\) encloses only \(d,a,x\).

If \(r\) is the oriented vertex successor, the facial successor is \(f=r m\). Write \(c_1,c_t\) for the first and last old members of \(C\). The sole changes to its old facial arrows are
\[
\begin{array}{rcl}
 m(x)\to d &\rightsquigarrow& m(x)\to b\to d,\\
 m(d)\to c_1 &\rightsquigarrow& m(d)\to a\to c_1,\\
 m(c_t)\to x &\rightsquigarrow& m(c_t)\to B\to A\to x.
\end{array}
\]
Thus the same single face stays single. The new \(b\) occurrence follows \(m(x)\), and its mate \(B\) precedes \(x\). This copies the two slots of any chosen old edge regardless of their facial separation. The genus rises by one.

## A permutation in the copied slots

Start the vertex rotation with consecutive triples \(u_i,v_i,U_i\) for \(1\le i\le k\), followed by \(w_1,\dots,w_k\). Pair \(u_i\) to \(U_i\) and \(v_i\) to \(w_{\pi(i)}\). Applying \(rm\), its facial order is
\[
  u_1,\ldots,u_k,\quad
  w_1,U_{\pi^{-1}(1)},v_{\pi^{-1}(1)},\ldots,
  w_k,U_{\pi^{-1}(k)},v_{\pi^{-1}(k)} .
\]
This is one face. At each disjoint pair \(x=u_i,d=v_i\) use the replacement above, with fresh pairs \(a_i,A_i\) and \(b_i,B_i\). The \(B_i\) occur in the first facial run in the order \(1,\ldots,k\), and the \(b_i\) in the second run in the order \(\pi^{-1}(1),\ldots,\pi^{-1}(k)\). The distinguished slots determine \(\pi\) up to the choices of a start, direction, and which run to read first. The inserted pairs can be removed in reverse order with the original generators untouched. Their two small vertex intervals occur in disjoint bounded blocks.

The [bare two-pole resolution](a-linear-two-pole-resolution-of-every-polygon-schema.md) regularizes all these schemas at linear cost, but the six-tetrahedron occurrence charts separate the two banks of every operated edge. A detour around the short lookup daughter of \(a_i\) to connect the two old \(b_i\) banks must also be checked when the old \(u_i\) is subsequently resolved. One \(u_i\) germ lies in that short interval. Access through its original polar face cannot itself certify an independent surviving receipt.
