# Partial surgeries that preserve a factorial family of group orders

Fix a group width \(w\ge 2\). For each \(b\ge2\) there are \((b-1)!\) different rooted ordered chord records in triangulations of \(\#^b(S^1\times S^2)\) of size \(O_w(b)\). The triangulations display a system of \(b\) disjoint reducing spheres of linear total complexity together with the records. The construction uses one fixed reference matching for each \(b,w\) and cancels \(b(w-1)\) of the original \(bw\) handles. Width two suffices throughout for a constant independent of \(b\). [Drilled product and its geometric surgery criterion](drilling-horizontal-co-cores-and-filling-over-knotted-tangles.md)

Write \(m=bw\) and index \(m\) labels \(j=(g,k)\) by a group \(0\le g<b\) and offset \(0\le k<w\). Let \(t\) advance cyclically inside each group and call its last label \(a_g=(g,w-1)\) the anchor. Choose a cyclic order of the groups and let \(z\) permute their anchors in that order, fixing all other labels. Put \(p=zt^{-1}\). This is a single cycle. Starting at any anchor it runs through that group's labels in reverse order and then goes to the next anchor. Define \(\pi(0)=a_0\) and \(\pi(i+1)=p(\pi(i))\), with \(i\) taken modulo \(m\).

## Original rim and reference tangle

The original rooted rim first contains the consecutive pairs \(A_i^0,A_i^1\) in increasing \(i\). After them, in fixed *numerical* group order, put the following two subintervals for group \(g\):
\[
  l_g^\epsilon,\quad B_{(g,0)}^\epsilon,\ldots,B_{(g,w-1)}^\epsilon,\quad r_g^\epsilon
             \qquad(\epsilon=0,1\text{ in that order}).
\]
The guard \(l_g^\epsilon r_g^\epsilon\) belongs to both matchings. On the remaining sites the reference \(E\) uses \(A_i^0 A_i^1\) and \(B_j^0 B_j^1\). The recorded matching \(D\) instead pairs \(A_i^\epsilon\) with \(B_{\pi(i)}^\epsilon\). The reference tangle on the ordered rim has size \(O_w(b)\). Realize each adjacent \(A\) pair in its own boundary half-ball. Each \(B\) group, including both of its guards, has a fixed finite ball tangle on its own consecutive sites. These disjoint half-balls along the ordered rail fit in a ball of linear size by coning the unoccupied boundary regions after reserving the port disks. The \(D\cup E\) alternating cycles consist of \(m\) squares and \(2b\) common-guard pairs. Comparing the \(A^0\) and \(B^0\) sites in \(D\) recovers \(\pi\), hence the chosen group order. A marked rim, start, sense and a fixed palette for the roles suffice.

## Computing the unique face

Let \(\rho\) be original cyclic successor and \(d\) the involution of \(D\). In the face walk \(F=\rho d\) abbreviate the four ordinary darts belonging to label \(j\) by
\[
 X_j=B_j^0,\quad Y_j=B_j^1,\quad V_j=A_{\pi^{-1}(j)}^0,\quad
 U_j=A_{\pi^{-1}(j)}^1 .
\]
After suppressing the guard darts, the effective successor within either \(B\) group is \(t\). At the wrap the walk passes through \(r_g^\epsilon\), jumps to its \(l_g^\epsilon\) mate, and advances to the group's first \(B\) site. At the wrap of the \(A\) segment it passes through all \(l_g^\epsilon\) in their original order before returning to the first \(A\) site. This accounts for both darts of every guard.

The ordinary face letters form successive blocks
\[
               [V_{t^{-1}j},\, X_j,\, U_j,\, Y_{t j}].
\]
Indeed the mates of the first three darts lead to the next displayed dart under effective successor. From \(Y_{tj}\) the walk advances to \(V_{p(tj)}\), the first dart in the next block with label \(tpt(j)\). Now \(tpt=tz\). Thus every nonanchor block is followed by its \(t\)-successor and each anchor block by the first block of the next group in the chosen order. The displayed word visits every ordinary dart once, and reinserting the guard darts proves that \(D\) has one face. Its \(2m+2b\) chords have genus \(m+b\).

## The short surgeries

For each label \(j\), the square gives a sphere \(S_j\), formed from the two meridian disks for its two \(D\) chords and their connecting annulus. The mismatched filling before any extra surgeries has free group of rank \(m\) and the complete sphere system \((S_j)\). The two sides of any \(S_j\) meet respectively the ends at its \(A\) sites and those at its \(B\) sites.

For every nonanchor \(j\) use the helper for the \(D\) chord \(X_jV_j\). In face order its interval runs from \(X_j\) to \(V_j\) at the beginning of the next block. Choose the cut in a gap between complete groups so that all these intervals are linear intervals. They are disjoint. Their only ordinary interior letters are \(U_j,Y_{tj}\). The corresponding helper curve \(K_j\) therefore crosses precisely \(S_j,S_{tj}\), once each. Any guard occurrences contribute no switch spheres. The curve, full matching and sphere system have a simultaneous chart of size \(O_w(b)\). The original drilled chart carries the band disks, record and filling annuli. The shifted helpers have disjoint interiors on their spare page away from the record. Their closing arcs lie in disjoint intervals of the gap. Subdivide the cap panels where these closures meet the disk slices, then cone the resulting disk or prism pieces. Each slice incidence is charged at most once across the disjoint intervals, including the guard tips at the wraps.

Drill the \(K_j\). Within each group the first \(w-1\) sphere rows and the \(w-1\) curves have a triangular incidence submatrix: row \(j\) meets \(K_j\) and, except at the first offset, its predecessor's curve. Puncturing these rows kills all the drilled meridians successively, beginning at offset zero. The exterior therefore still has free group \(F_m\). In the basis dual to the spheres, each new longitude has one occurrence each of the letters for \(j,tj\) and no others. The selected longitudes eliminate all but one generator per group. Their fillings have linear cost in the simultaneous marked link chart and leave the full \(D\) record intact.

For the residual chart, in the gap take the subarc of \(K_j\) between its two crossings and tube \(S_j\) to \(S_{tj}\) along it, removing small disjoint disks at its ends. Use a thin tube surrounding the curve there and keep its wall disjoint from the curve. The surgeries for successive offsets use different crossing disks on their common sphere. The tubes from distinct intervals are disjoint. The chain of \(w\) spheres in each group is thereby replaced by one embedded sphere disjoint from every surgery curve. These new spheres survive longitude filling. The tubes and drilled neighbourhoods can be taken in nested local collars of the displayed arcs and crossings, at linear total cost.

Orient the original sphere normals from the \(A\) end to the \(B\) end of each recorded chord. At a face dart \(x\), the gap axis crosses from the side of \(x\) to the side of \(d(x)\), since its preceding and following sectors touch these respective old endpoints. Thus the crossings at \(U_j\) and \(Y_{tj}\) have opposite signs: the tubing aligns the \(A\)-to-\(B\) orientations throughout a group. The new sphere for a group represents the sum of its original spheres before filling and evaluates once on that group's surviving generator after filling. These \(b\) spheres are independent. Cutting and capping them yields a connected manifold whose fundamental group is a free factor of \(F_b\) with zero abelianization, hence trivial. By Poincaré it is \(S^3\); reversing the cuts gives the asserted connected sum. On each resulting pair of cap copies the old \(A\) ends are all on one side and the \(B\) ends all on the other. The intact factorial count above applies before these last cuts.

The [original-rim verifier](verify_guarded_group_surgery.py) walks the full \(\rho d\) table, checks the ordered letters in every nonanchor interval, counts the alternating cycles and recovers the distinct chronologies.
