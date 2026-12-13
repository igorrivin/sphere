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

## Installing the mark on demand and resetting both banks

The four-tetrahedron insertion needs only the two active \(GtW\) faces of the specified ordinary traversal. It can be performed immediately before that traversal. In the original simple path in the link of \(G\), the direction \(p=GW\) occurs once. Replacing its two incident path edges by
\[
L,p^-,Gz,p^+,R
\]
still gives a simple path. The only old direction duplicated by the insertion is \(p\), and \(z\) is new. The ordinary path exterior to this segment retains its old incidences.

Slit along the marked path. In each bank \(s\) its copy contains
\[
L_s,p^-_s,Gz_s,p^+_s,R_s.
\]
The two middle triangles through \(Gz_s\) share the physical edges \(Gz_s\) and \(Wz\). Their other sides are the distinct \(GW\) directions \(p^-_s,p^+_s\). They form an embedded two-triangle bigon with boundary endpoints \(G,W\) and interior vertex \(z\). [Folding such a bigon](verify_folding_an_embedded_bigon.py) merges the two boundary edges and costs eight tetrahedra. Fold one bank, then the other. The first fold splits the interior vertex of its disk. The second bigon uses the copy incident to its own two faces and still has the same two boundary endpoints. On each bank the two outer faces now give the ordinary path \(L_s,GW_s,R_s\). The interior of \(tW\) lies outside both disks.

Let \(H\) be the centre of the write. Its edge to the old \(z\) ends at one daughter \(z'\) after the folds. Every daughter remains joined to \(W\), a boundary vertex of both disks. Thus
\[
                       H\;z'\;W
\]
records the selected landmark after both ordinary passages have been restored. Using \(W\) as the landmark is important here. In the checked two-sided example the daughter incident to \(H\) has lost both its original edges to \(t\) after both folds. Later insertions and folds use fresh interior vertices. They preserve the previously recorded edges \(Hz'\) and \(z'W\), including when they use the same landmark \(W\) again. On any subsequent ordinary path for which the retired-relay construction is defined, this marking and restoration costs precisely \(4+4+2\cdot8=24\) additional chronological tetrahedra.

### Reading a word from a spare relay

The verifier first installs the landmark relays, then makes the data writes. With \(B\) landmarks including one spare and \(k\) data writes, put \(m=B+k\). Pair the descending low ranks \(m-1,\ldots,0\) in succession with high ranks \(m+x\) for
\[
               x=k,k+1,\ldots,m-1,\quad 0,1,\ldots,k-1.
\]
In the tested histories every data write visits each landmark once. Only its chosen landmark receives the diamond. The four-step word at the spare relay stays ordinary throughout. Its true \(t_0W_0\) edge gives a separate data register. Each crossing cuts the two \(Gt_0W_0\) faces on the outward and return legs. In the link of \(t_0W_0\) this inserts the data centre once on each leg. With successive targets in numerical order, their ordered list on one leg is reversed on the other. The verifier checks this circular order on the final physical edge.

Retain the star of this one edge. For a checked written symbol, one \(GH z'\) triangle then retains the reading edge \(Hz'\). Its two other edges are already present, as is \(z'W\). The table reports the actual ranks at these steps. The last column counts triangles in a repair by rooted comparisons with retained spokes. The three visits to one landmark test persistence through a whole block. The alternating word tests a return to a landmark after an intervening write elsewhere.

| Word | Core rank | After the spare register | After all readings | Repair faces for rank zero |
| --- | ---: | ---: | ---: | ---: |
| \(000\) | 2 | 4 | 4 | 12 |
| \(0101\) | 6 | 9 | 9 | 24 |

The unmarked \(0101\) history has core rank zero. The reset restores the passages and preserves the colour, while the marked core acquires homology of its own. For an asymptotic lower bound the needed estimate is on the cost of repairing that core across a growing alphabet.
