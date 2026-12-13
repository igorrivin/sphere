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

## Guard surgeries at the ends of the chronology

At width two, every one of the \((b-1)!\) records above survives in
\(\#^{b-2}(S^1\times S^2)\) with \(O(b)\) tetrahedra and a complete
sphere system of linear total size. We take \(\#^0(S^1\times S^2)=S^3\).
More generally one can cancel a consecutive suffix of \(h\) groups on
the entire stock for \(O(b+h\log(h+1))\) tetrahedra. If its numerical
group names are decreasing, the cost is \(O(b)\), including for long
suffixes. For \(h\le b-1\) there are exactly \((b-1)!/h!\) rooted
orders satisfying the latter condition, by freely permuting the
relative order of the last \(h\) distinct names.

Write subscripts \(0,1\) for offsets within the group under discussion.
Inserting the actual guard darts gives its chronological block
\[
 V_1, r_g^0, X_0, U_0, Y_1, V_0, X_1, U_1, r_g^1, Y_0 .
\]
After the last group and before the first come all \(l_g^\epsilon\)
in numerical order, side zero before side one. This follows from the
face walk computed above. Each \(r_g^\epsilon,l_g^\epsilon\) pair
therefore supplies one real helper arc \(\beta\) in the cut-open chart.
For a suffix guard take side one and its forward interval from \(r_g^1\)
to \(l_g^1\). Its ordinary interior darts are exactly its own \(Y_0\)
and the eight darts of every later group. For a prefix guard take side
zero, going from \(l_g^0\) through the wrap to \(r_g^0\). This sees all
earlier groups and its own \(V_1\). The two individual own crossings
have opposite signs in the orientation from the source ends to the
target ends. The unsigned own incidence is one in either case.

These intervals are realized with the gap in the original surface.
Between ordinary consecutive groups \(g,h\), the face step from the
last \(Y_0\) in \(g\) to the first \(V_1\) in \(h\) uses the original
gap from the mate of \(Y_0\) to \(V_1\), between consecutive
source groups. Put \(J\) there whenever treating both a nonempty
prefix and a disjoint nonempty suffix, taking a group boundary
between them. For a suffix alone use the original gap before
\(A_0^0\), after the last numerical right guard. The linear face order
then starts at the first group of the full chronology. With this latter cut every suffix
interval is contained in the resulting linear list.

Within either end family, decreasing numerical order makes the
intervals nested. Use separate rectangles in \(J\times D^2\) for the
prefix and suffix. The rectangles are products of \(J\) with distinct
arcs in \(D^2\) starting at the same boundary point and otherwise
disjoint. Use a third such rectangle for the ordinary nonanchor
helpers. Their endpoints on the shared row are distinct. On each
rectangle the closing arcs are disjoint and can be chosen monotone
along \(J\). They cut the rectangle into polygons of total perimeter
\(O(b)\). The three rectangles and the outer boundary cut the handle
into ball sectors, which can be meshed by coning compatible boundary
triangulations. The corresponding shifted helper arcs on the horizontal
page are disjoint. This realizes any decreasing prefix and disjoint
decreasing suffix together. Taking the single first and single last
groups gives the all-order \(b-2\) assertion. In the fixed normalization
starting at group zero the first group is the least numerical name,
so this prefix consists of one group whenever it is decreasing.

For the unsigned intersection proof let \(H_g\) denote the nonanchor
surgery curve in group \(g\), and \(K_g\) its chosen guard curve. The
two old rows meet \(H_g\) once each. A suffix \(K_g\) meets row zero
once in its own group and misses row one there. Earlier selected
suffix curves are the only extra curves that can meet these rows. A
prefix \(K_g\) meets its own row one once and misses row zero there,
with extra intersections only from later selected prefix curves.
Unselected groups meet just their own \(H_g\). Drill the curves.
At the earliest selected suffix group, the punctured row one kills
the meridian of \(H_g\), and then row zero kills the meridian of
\(K_g\). Proceed forward through the suffix. For the prefix start
with its last group and proceed backwards, exchanging the two row
roles. An unselected group kills its single meridian directly.
All these statements use actual single intersections on the indicated
row after the already trivial meridians have been removed from its
boundary relation.

Thus the drilled exterior still has the original free group. After
longitude filling of the \(H_g\), there is one letter per group. Each
selected guard longitude contains its own group letter once, with
other letters only from preceding groups of its selected prefix or
following groups of its selected suffix. These longitudes eliminate
one letter per selected group. The tubed sphere described above for
each unselected group misses every guard curve. It survives and
evaluates once on its surviving group letter and zero on the others.
These spheres are therefore independent and form a complete reducing
system by the same connected-cut and free-factor argument. Only these
unselected witnesses have to be present in the final triangulation.
In their groups the two old sheets meet one short \(H_g\) closure
and no guard closure. Subdividing these incidences and installing
their tubes costs \(O(b)\) in total. The possibly many intersections
with *selected* old sheets were used only in the topological proof.
The marked rim and chord cores stay on their spare page throughout.

For an arbitrary suffix, start each guard closure at its chronological
\(r_g^1\) on one rectangle and run it monotonically forward to a
cross-section just after the last ordinary dart and before the first
left guard. In the rectangle insert each
new strand closest to the edge carrying the chronological starts,
and place the exits on the final transverse side in their resulting
order. The cut rectangle has total perimeter \(O(b+h)\) both before
and after including the arcs. Each strand has already crossed exactly
the same switch-sphere rows as in the suffix computation. The region
from that transverse side through the rest of the left-guard list
contains no switch-sphere slices. In a ball there, pair the \(h\)
exits with their specified \(l_g^1\) ends. Its boundary has \(O(b+h)\)
faces including the port disks. The [relative pairing-ball
construction](euler-pattern-pruning-by-unmarked-ball-replacements.md#a-relative-pairing-ball)
realizes every prescribed pairing by disjoint proper arcs at a total
cost \(O(b+h\log(h+1))\). The ball meets the first rectangle at the
exit ports, the horizontal helpers at the left-guard ports, and no
residual witness. The disjoint closed curves therefore have the same
incidence certificate even if these last arcs are knotted. In
particular the full stock permits \(h=\lfloor b/\log(b+1)\rfloor\)
additional guard surgeries at linear size. At this choice the saving
from the remaining cap pairings is of exponential order in \(b\).

## How many suffixes survive in the uncoloured sphere

The final cuts preserve every chord of every cancelled suffix group. Before tubing, each such chord meets just its own old disk. The only remaining tubes join the two old spheres inside one other chronological group along part of its short nonanchor helper. These tubes miss the chord archive at its spare horizontal level. The original order rail also misses all remaining spheres. After capping, the source and target intervals of that rail still give the numerical name at each of the last \(h\) chronological positions directly.

For \(0\le h\le b-1\), the first group is fixed to be zero. Every ordered choice of \(h\) distinct names from the other \(b-1\) occurs as the suffix of some full order. There are exactly \((b-1)!/(b-1-h)!\) such suffixes. When \(h=b\), all \((b-1)!\) full orders are read. These counts transfer to uncoloured spheres with a constant change in volume. Use finite roles for the oriented rooted rail, its sites and the chord paths, and take a fixed simplicial subdivision. Colour the maximal flags by their roles and distinguish the four neighbours of one root flag by their missing ranks. Rank propagation recovers the marked complex. The bounded facet subdivisions of Adiprasito–Lackenby–Souto–Yashfe encode the finite palette injectively on isomorphism classes. Distinct suffixes therefore give distinct uncoloured sphere triangulations. [Theorem 33](https://arxiv.org/pdf/2509.06275#page=23) · [Flag colouring for protected paths](expanding-matchings-and-recoverable-sphere-surgery.md#recovering-the-action-after-surgery)

For an absolute \(C\) and \(1\le h<b\),

\[
 \sum_{N\le C(b+h\log(h+1))}S_N\ \ge\ \frac{(b-1)!}{(b-1-h)!}.
\]

At \(h=\lfloor b/\log b\rfloor\) the logarithm of the right side is \((1-o(1))b\), and the size is \(O(b)\). At \(h=b\) the construction gives \((b-1)!\) distinct uncoloured spheres at size \(O(b\log b)\). A return tangle of cost \(O(b)\) at \(h\asymp b\log^* b/\log b\), with the same suffix inventory, would give \(\Omega(b\log^* b)\) in the logarithm at linear size. The construction above prices the return tangle at \(O(b\log^* b)\) at that choice of \(h\).

## A ball with registered ports for any subset of groups

There is a single ball disjoint from all \(b\) tubed spheres and from
the marked order and chords. For *each* group \(g\) its exterior contains
a proper arc between two distinct ports on that ball. The first port
occurs in chronological order, the second in numerical order. The arc
crosses the \(g\)-sphere exactly once and misses every other sphere.
The ball, all arcs, all tubed spheres and the record have a simultaneous
chart of \(O(b)\) tetrahedra. Thus any subset can be used at once,
with no condition on the positions of the unselected groups. This also
gives a linear chart for the witnesses at the selected groups if they
are needed during a further surgery.

Use the width-two face word above. In the disk opened along the co-cores,
the sector between consecutive face letters \(x,y\) is bounded on its far
side by the original rim interval from \(d(x)\) to \(y=\rho d(x)\).
The two spokes to co-core midpoints bound its sides. A short arc through
its interior reaches the old rim interval without crossing a spoke or
a co-core. This holds also at the transition between the chronological
blocks and the left-guard list. Choose \(J\) strictly inside the old
numerical interval \(B_{(0,0)}^0,B_{(0,1)}^0\). This keeps the following
sectors away from the cut in \(J\).

* At \(r_g^1\), pass forward in the cap rectangle across just \(Y_0\)
  and return to the horizontal page in the sector immediately after
  \(Y_0\). Its old rim interval starts at \(d(Y_0)=A_{\pi^{-1}(g,0)}^1\).
  It ends at the next chronological group's first source site, or at
  the first numerical guard if this is the last chronological group.
  These are the gaps at the ends of the source groups.
* At \(l_g^1\), use the sector immediately before it. The previous
  letter is \(l_g^0\), so the old rim interval is \(r_g^0,l_g^1\).
  This gap is inside numerical group \(g\). No switch-sphere sheet
  is crossed here.

Follow the side-one guard helper between these two short paths. A
parallel displacement of its proper arc moves its \(r\)-end forward
and its \(l\)-end backwards, as required. The arcs crossing \(Y_0\)
lie in disjoint short group intervals. All the chosen source and
numerical sectors are distinct, and each radial path uses a bounded
part of its own sector. The group tubing in the \(H_g\) surgery lies
between \(U_0\) and \(Y_1\) and can be kept away from these arcs.
Use one spare horizontal level for the new arcs and another for the
archived rim and co-cores. A thin regular neighbourhood of the
embedded interval \(\partial P\setminus\operatorname{int}J\) on the
new level is the desired ball. Keep its ends inside a small collar of
the root gap and away from all the spoke endpoints there. Trim the
radial paths at the boundary of this ball. The ball misses the old
switch disks since the spokes reach the original rim only in \(J\);
the filling annuli and the nonanchor tubes also miss it. The source
and numerical ports now lie along two ordered subintervals of one
physical rail, and they retain their registrations on its boundary.

There is a second version using the side-zero guard of every selected
group. From \(r_g^0\) go back over just \(V_1\) to the sector immediately
before it. This reaches the old rim gap ending at the group's first
source site. From \(l_g^0\) use the sector immediately after it, which
again leads to \(r_g^0,l_g^1\). In either version orient the arc from
its chronological port to its numerical port. It crosses the main
sphere in the same direction in both versions. From the chronological
port one traverses \(Y_0\) backwards in the first version and \(V_1\)
forwards in the second, and these darts have opposite forward signs.

For every selected subset \(I\), replace the ball with one carrying
any proper tangle pairing its chronological and numerical ports
according to the actual groups in \(I\). If the relative tangle
costs \(T\) tetrahedra, the resulting disjoint surgery curves, all
witness spheres and the retained chord archive cost \(O(b+T)\) in
total. The untangled preparation uses boundedly many refinements per
chosen sector and per short \(Y_0\) crossing. A collar of the port
rail costs \(O(b)\); specified sparse terminal disks can be registered
there in order. The \(I\)-curves now meet their own group sphere once
and no other. Longitude fillings leave the unselected spheres intact
and give \(\#^{b-|I|}(S^1\times S^2)\). Cutting and capping those spheres
preserves the selected groups' actual chords and their positions on
both ordered banks. The general relative pairing ball provides
\(T=O(b+|I|\log(|I|+1))\) for every restriction, including subsets
meeting many separate portions of the chronology.

The same exterior permits a connected-sum insertion. Use a punctured
\(\#^d(S^1\times S^2)\) carrying the required disjoint proper tangle
and its complete material reducing sphere system. If each used donor
arc crosses one distinct donor sphere once and misses the others,
each closed surgery curve crosses just its own main and donor
spheres once each. The [two-sphere tubing
construction](signed-forest-surgeries-with-the-rim-order-retained.md)
then leaves one tubed sphere for each such pair and every unused
sphere, all with linear cost in the combined charts. This incidence
statement includes the selected main witnesses themselves.

## Counting arbitrary partial bijections in uncoloured spheres

Fix \(0\le h\le b-1\) and omit the root on both banks. Choose any
\(h\) chronological positions, any \(h\) numerical groups, and a
bijection between the two sets. Complete this partial bijection by
matching zero to zero and the remaining positions to the remaining
names in increasing order. Apply the ball construction to just the
chosen groups. Mark both rooted rails, their sites and the selected
chord paths using a fixed palette. After the other spheres are cut
and capped, the rails recover both sets of ranks. The chord endpoints
then recover the bijection. The uncolouring argument above preserves
this reading at constant multiplicative cost. No ordering of the
unchosen chords is used by the inverse.

More generally, let \(\mathcal P_h\) be any set of permutations of
\(h\) letters each carried by a ball of at most \(t_h\) tetrahedra
with its two ordered banks registered on a boundary disk. The ranks
on each bank can be enlarged to any chosen \(h\)-subset of the
\(b-1\) available ranks. Use disjoint order-preserving strips in a
disk collar between each small bank and its enlarged bank. Cutting
along these strips gives disks of total perimeter \(O(b+t_h)\),
which can be triangulated at this cost. Here the small bank is
glued as a boundary disk carrying consecutive port intervals, with
the same boundary pattern on the two sides of that gluing.
The resulting size bound and count, with an absolute \(C\), are
\[
 \sum_{N\le C(b+t_h)}S_N\ \ge\
 \binom{b-1}{h}^{\!2}|\mathcal P_h|.
\]
Taking the general relative pairing ball for every permutation gives
\[
 \sum_{N\le C(b+h\log(h+1))}S_N\ \ge\
 \binom{b-1}{h}^{\!2}h!.
\]
The two free choices of subsets contribute at most \(2(b-1)\log 2\)
to the logarithm. A superexponential conclusion by this estimate
requires a tangle family with \(\log|\mathcal P_h|/(b+t_h)\)
unbounded.
