# Marking a retired relay without changing its basal edge

In the [retired-pair construction](reading-paired-targets-after-retiring-a-source-island.md), a return through an earlier pair has material word \(v,t,W,t,v\). A selected return can instead use
\[
v,t,W,z,W,t,v
\]
with a new vertex \(z\). The two copies of \(tW\) in this word and the two in the ordinary word are the same physical edge. Installing the choice costs four tetrahedra. Taking the longer return in a cap costs four more. Either ordinary return remains available in the local chart before slitting. A complete example below makes the marked write and then uses an ordinary return on each side of it.

## The two physical directions at the head

Write \(L,R\) for the two physical \(Gt\) edges of the relay. Its two active \(GtW\) triangles use \(L,R\), a common \(GW\) and a common \(tW\). Directions here mean actual edges at \(G\). Several may meet the same material vertex.

Insert a \(0\!\to\!2\) pillow on the common \(GW\) between these two triangles. The new tetrahedra have corner names \(G,W,t_1,t_2\), with both occurrences of \(t\) representing the old material vertex. The pillow gives two physical \(GW\) edges \(p_0,p_1\). Its four outer triangles have direction pairs
\[
(L,p_0),\ (L,p_1),\ (R,p_0),\ (R,p_1).
\]
For each old triangle its two outer copies continue to use the same \(tW\) edge through the shared \(Wt_1t_2\) face. This preserves the original identification of the two \(tW\) edges.

The central \(t_1t_2\) is a degree-two loop. Stellarly subdivide it at \(z\), using its two local ends in each of the two incident tetrahedra. This adds two tetrahedra after the two in the pillow. Each original pillow tetrahedron supplies one interior \(GWz\) face. The two faces have directions \((p_0,Gz)\) and \((p_1,Gz)\). They share the true \(Gz\) and \(Wz\) through the subdivided \(Gt_1t_2\) and \(Wt_1t_2\) faces, respectively.

The resulting paths in the link of \(G\) include \(L,p_0,R\), \(L,p_1,R\) and \(L,p_0,Gz,p_1,R\). Prepending and appending the original \(Gvt\) triangles gives the two material words above. In the marked cap its centre is joined to \(z\). All moves preserve the ambient PL manifold. Since the original cap already traversed this relay, it already had a long centre and a separate short head. Adding two sides adds two tetrahedra on each of its two banks.

## Several marked positions

Apply the same two moves to an end column of the chart before using the relay. After \(d\) insertions the \(GW\) directions can be listed as \(p_0,\ldots,p_d\). Both \(L\) and \(R\) are joined to every \(p_i\) by a triangle on the original true \(tW\). The \(i\)-th marker joins \(p_{i-1}\) to \(p_i\) by the two triangles through \(Gz_i\). To see the induction, split the end direction on its \(L\)- and \(R\)-triangles. The old terminal marker face meets one daughter direction. The new two-triangle path connects that daughter to the other, extending the path of directions by one. All other marker faces retain their old incidences. The setup therefore costs exactly \(4d\) tetrahedra. This gives distinct possible marked returns before a cut. A sequence of writes has the additional requirement that each new slit have the chosen directions in its current sector.

## A complete two-sided test

The [native verifier](verify_retired_relay_diamonds.py) checks the three-marker chart and the eight-target history
\[
(3,7),\ (2,5),\ (1,4),\ (0,6).
\]
It adds one marker to the first relay. The return to target 5 uses the private tip. The later returns to 4 and 6 use ordinary words on its two sides. The verifier checks the actual outer rails, the distinct directions of each cap slit, the three physical edges for each final pair and its cyclic register on \(qu\).

For the retained core, the table uses coefficients in \(\mathbb F_2\). The protected cycle for a pair is its three-edge marked path closed by the two target edges to \(q\).

| History | Chronological tetrahedra | Core first Betti number | Rank of protected cycles in the core | Additional comparison triangles | Final first Betti number |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ordinary | 1988 | 0 | 0 | 0 | 0 |
| One private tip | 1996 | 2 | 0 | 8 | 0 |

The two new classes in this example are discharged by two four-face comparisons with retained spokes. To turn the marking into an asymptotic improvement, one still needs a placement and a repair that control the classes carried by the original matching as well as those introduced by its markers.
