# Relative tangle cost reduces to a maximal-genus core

Let D be a pairing of 2l ordered sites on one marked circle, whose
orientable disk-and-band surface has genus h. Let b(D) be the minimum
size of a triangulated ball carrying the circle on its boundary and
the paired disjoint proper arcs as a finitely marked subcomplex.
Subdivisions are allowed; the circle order and every endpoint pairing
are fixed. Internal knotting and ribbon framings are not prescribed.

Choose a spanning tree of the dual cellular map of D, and delete the
corresponding chords. The retained diagram D0 has 2h chords, genus h,
and one boundary component. For EVERY such choice,

    b(D) is comparable to l+b(D0)                                  (1)

with absolute constants. In particular the constants do not depend on
the genus, on the number of deleted chords, or on the knot type of a
chosen tangle realizing D0.

## Completing the diagram while keeping every original strand

There is also a one-face **enlargement** that preserves the entire input, including every old chord endpoint. Suppose the orientable disk-and-band surface of \(D\) has \(f\) boundary circles. Exactly \(f-1\) additional chords suffice and are necessary if all old chords and their cyclic order are to be kept. The new chords can each enclose just one chosen old endpoint in its own small interval of the rim.

Cap the abstract boundary circles and take the cellular dual of the one-vertex ribbon map. Each old chord gives a dual edge between the two boundary circles alongside its band, possibly a loop. The dual is connected. Choose a spanning tree. At one end of each tree-edge band put two new endpoints immediately before and after the old endpoint, and pair those two new ends. This attaches a local untwisted band between the boundary walks that met the original band on its two sides. Whenever those walks are distinct, they merge. The sides at the other chosen endpoints keep their original boundary labels up to exactly this merger, since the endpoint intervals are disjoint. The edges of a tree therefore merge the original \(f\) boundary walks to one. Attaching any one orientable band reduces the number of boundary circles by at most one, proving minimality. If old endpoints eligible to receive a new pair have been prescribed, the same proof attains one face at that minimum precisely when their dual edges span a connected subgraph. For necessity at that minimum, every attachment must merge two walks, so a disconnected eligible graph leaves different components unmixed. Here eligibility refers specifically to additions enclosing a single eligible endpoint.

Write \(D^+\) for the enlarged diagram. A ball tangle realizing \(D\) gives one realizing \(D^+\) with \(O(b(D)+f)\) tetrahedra. Add a boundedly subdivided boundary collar and extend the old strands to its outer rim. At each selected endpoint a small disjoint boundary half-ball contains the extended old end and the two fresh rim sites. Insert a short proper arc between the fresh sites away from the old strand. There are only boundedly many cells per modified site after the collar has standardized its terminal port; all terminal port refinements together are linear in the old boundary incidences. Removing the added strand marks recovers the whole old pairing. One may root the enlarged rim in the same unused gap.

For a whole family of permutations this enlargement can be made in **one fixed set of positions on one bank**. Write the matching between two ordered blocks of \(n\) sites. Every dual edge has an endpoint in the first block, whatever the permutation. If \(H\) inputs have \(f-1\le k\), choose a dual spanning tree for each. Some one subset of the first block with at most \(k\) positions works on at least
\[
                     H\bigg/\sum_{j=0}^{k}\binom{n}{j}
\]
inputs. All use precisely the same local additions and retain distinct ordered old matchings. The denominator has logarithm \(o(n)\) when \(k=o(n)\). There is also a universal, permutation-independent choice at \(k=n\): add a little pair at **every** first-bank endpoint. In that case the intersection matrix over \(\mathbb F_2\), in old-pair and new-pair order, is \(\left(\begin{smallmatrix}A&I\\I&0\end{smallmatrix}\right)\), which is nonsingular for every old intersection matrix \(A\). This gives one boundary circle: the band cores closed across the disk form a basis, their pairing is the chord intersection matrix, and on a connected orientable surface the radical of the mod-two intersection form has dimension \(f-1\). [Genus and the chord intersection matrix](https://ghys.perso.math.cnrs.fr/bricabrac/promenade.pdf#page=249)

In particular an independently constructed stock of cheap permutation tangles can enter the [one-face product filling](drilling-horizontal-co-cores-and-filling-over-knotted-tangles.md) without paying to find new mates in the second bank or losing the original subgroup permutation. The price statement is relative to an existing ball tangle. It leaves open the sub-\(n\log n\) cost needed on a factorial stock.

## A shortest prefix that keeps the two ordered banks

Let the old rim read \(L_1,\ldots,L_n,R_1,\ldots,R_n\), with \(L_i\) paired to \(R_{\pi(i)}\). If this matching has \(f\) boundary walks, it has a one-face extension by exactly \(f-1\) new source-to-target strands. The new targets form a single prefix immediately before \(R_1\). They pair to the new sources in reverse order. Deleting that prefix and its mates gives the original permutation. Thus the extension preserves the source and target roles of every strand and uses the minimum possible number of additions.

Use the gap just before \(R_1\) as anchor. If \(d\) pairs the sites and \(\rho\) is their cyclic successor, a boundary walk follows \(\rho d\). Label each gap by the site immediately after it. Any walk that misses all \(L_i\) consists solely of \(R_1\), since a step from an \(R\) that lands on another \(R\) can land only on \(R_1\). Thus every walk except the anchor walk visits an \(L_i\). Choose one such source gap from each of those \(f-1\) walks. Adding a band from that gap to the anchor merges its walk with the anchor walk. Both pieces of the anchor gap are now on the merged walk, so the construction can continue from either piece. Insert the source sites in numerical order, placing each new target before the previous targets. Every step merges a fresh walk, with all old partners retained. The extra strands are nested on a boundary disk next to the rail. To mesh them, take a narrow strip along the bank and the anchor on the boundary of the input ball. Its outer copy in a collar carries the nested arcs in a disk with all old strand terminals on its perimeter. Cutting that disk along the arcs gives polygons of total perimeter \(O(n)\), aside from the original boundary subdivisions. A disk prism reconciles the old and new triangulations by coning its subdivided boundary. Push the arcs into the collar and extend the old distinct terminals in their disjoint end patches. The total mesh is \(O(b(\pi)+n)\), with only linear work on the boundary chart in addition to the old ball. On any set of inputs sharing the chosen source gaps, the entire rule for adding the new strands is fixed.

There is an exact distribution for the required prefix length. Write \(\left[{m\atop k}\right]\) for the unsigned Stirling number of the first kind. For uniform \(\pi\),
\[
 \Pr(f=k)=\frac{2}{(n+2)!}\left[{n+2\atop k}\right]
 \quad\text{if } k\equiv n+1\pmod 2,
\]
and it is zero otherwise. To check the bank convention, adjoin a site \(0\) in each bank, pair the two new sites, and use the two separate cyclic bank successors \(c=(0,1,\ldots,n)\). From an old site the alternating walk crosses the bank by its mate and takes the successor in the new bank. Skipping the two dummy sites recovers precisely the original successor across each of the two seams. Every cycle meets the old sites. The squared walk on the first bank has permutation \(c\tilde\pi^{-1}c\tilde\pi\), where \(\tilde\pi\) extends \(\pi\) by fixing \(0\). As \(\pi\) ranges over all \(n!\) inputs, \(\tilde\pi^{-1}c\tilde\pi\) ranges once over all \((n+1)\)-cycles, since no nonidentity power of \(c\) fixes \(0\). The formula now follows from [Zagier's cycle formula, Stanley, Corollary 3.4](https://math.mit.edu/~rstan/papers/cycles.pdf#page=9).

For the unrestricted permutation stock a fixed prefix of at most one site already keeps a polynomial fraction at every width. At even \(n\) the empty prefix accepts exactly \(2n!/(n+2)\) inputs. At odd \(n\) put one new paired sentinel immediately before \(L_1\) and \(R_1\). Skipping its two appearances in a face walk now closes the source bank back to \(L_1\) at its last site and likewise the target bank back to \(R_1\). Thus the new number of walks is the cycle count of \(c_n\pi^{-1}c_n\pi\), with \(c_n=(1,\ldots,n)\). Each conjugate occurs \(n\) times, so the same formula at cycle length \(n\) gives exactly \(2n!/(n+1)\) accepted inputs. In each parity the accepted diagrams have a single face and retain every old pair.

There is also a guarantee for a family selected by any other condition, including an upper bound on its triangulation cost. Suppose \(H\ge n!\exp(-An)\) of the original permutations satisfy this condition for a fixed \(A\ge0\). One fixed prefix construction with \(O_A(n/\log n)\) added sites on each bank works for at least \(H\exp(-O_A(n\log\log n/\log n))\) members. Indeed, if \(K\) is the cycle count of a uniform permutation of \(n+2\) symbols, the distribution above gives \(\mathbb E[x^f]\le2\mathbb E[x^K]=2\prod_{i=1}^{n+2}(1+(x-1)/i)\) for \(x\ge1\). Set \(x=\sqrt n\); the logarithm of this bound is \(O(\sqrt n\log n)\). For \(t=\lceil 2(A+2)n/\log n\rceil\), at most \(n!\exp(-(A+1)n)\) inputs have \(f>t\) for all sufficiently large \(n\). At least \(H/2\) members of the family therefore qualify. The possible source-gap sets number at most \(\sum_{j\le t}\binom nj=\exp(O_A(n\log\log n/\log n))\). Selecting the most frequent one proves the claim. For the full population the choice \(x=2\) gives \(\mathbb E[2^f]\le 2(n+3)\), so a fixed \(O(\log n)\)-site prefix retains \(n!\exp(-O(\log^2 n))\) inputs even when odd \(n\) requires a nonempty prefix.

The earlier construction that encloses each single source has a different advantage. Write its cyclic order as \((a_i^-,L_i,a_i^+)_{i=1}^n,(R_j)_{j=1}^n\), pairing \(a_i^-\) with \(a_i^+\). Following \(\rho d\) gives first \(a_1^-,\ldots,a_n^-\) and then, in order of \(j\), the triples \(R_j,a_{\pi^{-1}(j)}^+,L_{\pi^{-1}(j)}\). Thus on the dual rim every original band has a co-core enclosing just one site, and the entire dual matching is the same single-source enlargement for \(\pi^{-1}\), up to a cyclic shift and exchange of the original and added pairs. Both rims keep the permutation. This supplies disjoint short local arcs for complementary halves of the two diagrams. The prefix, dual order and cycle distribution were checked on all 46,233 permutations through eight sites. [Verification script](verify_one_face_permutation_prefix.py)

## Recoverable adjacent swaps at the original width

At even width \(n\) every permutation can also be made one-face in a single layer of disjoint adjacent source swaps, with the target order fixed. Pair source positions \(1,2;\ 3,4;\ldots;\ n-1,n\). Let \(A\) be the mod-two intersection matrix in the basis labelled by the original strands. Swapping the positions in one pair changes just their mutual intersection entry and its transpose. With a switch variable \(x_j\) for each pair, the Pfaffian of the resulting alternating matrix is a multilinear polynomial over \(\mathbb F_2\). Its full monomial \(x_1\cdots x_{n/2}\) has coefficient one: only the predetermined perfect matching can contribute that monomial to the Pfaffian expansion. Consequently the number of switch masks making the Pfaffian one is **odd**, since summing over the Boolean cube extracts that full coefficient. Exactly these masks give one face, by nonsingularity of the intersection pairing. This applies separately in every orbit of the disjoint swaps, irrespective of any rule used to select the input.

For any family of \(H\) permutations at even width, some single fixed mask therefore gives one-face outputs for at least \(H/2^{n/2}\) of its members. The inverse applies the same mask. Local two-strand charts at the selected consecutive source pairs implement the operation on a ball tangle with total cost \(O(b(\pi)+n)\): use disjoint end patches in a boundary collar, with a bounded two-strand interchange inside each. For odd \(n\), first adjoin an identity strand at the bank seam, then use the even-width rule. Thus every factorial-entropy stock can be brought to maximal genus with zero or one additional strand and \(O(n)\) loss in its logarithmic count, even when the original stock avoids all of the empty-prefix and fixed-sentinel successes above. The old permutation is recovered from the common mask and the output. The preceding shortest-prefix construction additionally preserves the relative order of the old ends.

There is a relative version for enlarging a fixed one-face seed. Keep its \(u\) strands and all their sites fixed. Add \(p\) pairs of consecutive source sites, with arbitrary distinct target mates, retaining the order of all the seed ends. The switches act only inside the new pairs of sources. The coefficient of the product of all \(p\) switch variables in the full Pfaffian is the Pfaffian restricted to the \(u\) untouched strands: after choosing all the switch entries, only a perfect matching on the seed remains to be summed. It equals one because the seed has one face, taking the empty Pfaffian as one. Thus every assignment of unordered target pairs to the new source pairs has an odd number of one-face orientations. In particular the empty seed gives all \(n!/2^{n/2}\) distinct assignments of target pairs to the numbered source pairs at width \(n=2p\), with zero exceptions. For a fixed seed and \(2p\) new targets the same argument gives \((2p)!/2^p\) different packet assignments while leaving the seed pointwise fixed. This count is before imposing a bound on the size of a sphere realizing those assignments.

## 1. Where the deleted chords actually lie

Cap the abstract ribbon surface of D in its characteristic face disks.
Contracting a dual spanning tree merges those face disks along a tree.
Equivalently, delete its primal chords. The resulting D0 has one face,
and the merged characteristic face is a disk. The deleted chords are
disjoint proper arcs in this disk, ending in the original vertex gaps
along its boundary. Thus their matching is noncrossing in the FACE
order of D0. That order need not be the original vertex-circle order;
it is computed from the retained pairing and that vertex-circle order.

Choose an endpoint-free boundary interval I of the face disk. Choose
a small hole and a seam from the hole to I inside the complementary
region adjacent to I. All the deleted arcs avoid this hole and seam.
They therefore lie in an annulus whose marked outer boundary is the
entire boundary walk of the D0 ribbon surface. This is the relative
annulus that will be used below; no disk filling is needed geometrically.

The interval can be reserved in advance on a core band's long side,
where no deleted-chord endpoint occurs. When h=0, reserve a gap in the
rooted circle between consecutive marked endpoints. The empty diagram
is handled by an ordinary marked disk.

## 2. Realize the core and attach the actual annular collar

Start with any registered ball tangle for D0 using t tetrahedra. Cap
its boundary by a second ball at O(t) cost, making S3. One hemisphere
disk bounded by the marked circle, together with thin orientable strips
around the proper arcs, is an embedded ribbon surface F0 realizing
the prescribed D0. A fixed derived refinement and chosen ribbon frames
cost O(t). The original vertex disk and every band attachment remain
marked. No assumption that boundary(F0) is an unknot is made.

Every embedded orientable PL surface has an outward annular extension
along its boundary, inside a sufficiently small regular neighbourhood.
Attach such an annular collar to F0. Its old boundary has the ACTUAL
face order of D0, including the actual vertex gaps and the two sides
of each band. Map the annulus from Section 1 to this collar, fixing
that boundary order. Install the missing arcs, and thicken them to
disjoint strips in the collar. Their feet lie in the prescribed gaps
of the ORIGINAL vertex disk. The old bands are untouched, and the
resulting disk-and-band surface realizes D with all original endpoint
assignments intact.

The knot type of boundary(F0) is irrelevant: an annular collar exists
for a knotted curve, and the construction never caps it by a disk.

## 3. Linear relative meshing, including all new rim sites

Before adding sites, insert a fresh product neighbourhood of the marked
surface chart. New sites are placed on a fresh copy of its vertex rim,
and the old and new rim charts are joined by polygonal product panels.
Over each old face the bottom chart and subdivided top chart bound a
ball; cone its boundary. The total is O(t+l). This avoids subdividing
every old tetrahedron incident to a high-degree rim edge once for each
new endpoint.

Cut the new annulus on the supplied seam. It becomes a rectangle with
the missing arcs as disjoint proper arcs. Their endpoints and the old
frontier have O(t+l) total complexity. Cut along them, triangulate the
resulting polygons, and use the supplied product collar to extend the
chart into the ambient triangulation. Each arc is charged a bounded
number of times. Total cost remains O(t+l), retaining the outside frame.

Finally remove a small closed regular neighbourhood of the ORIGINAL
vertex disk. It is a ball and its complementary closure in S3 is a
ball. The trimmed old and new band cores are proper disjoint arcs in
this complementary ball. Their endpoints occur in the original full
vertex-circle order of D. The explicitly marked disk and its fresh
product collar give a linear frontier chart, as in
[the ball-tangle transfer](two-bank-matching-hosts-without-a-ribbon-cap.md).
This proves b(D)<=C(t+l), and hence the upper bound in (1).

Conversely, forgetting the deleted arcs in any D tangle gives a D0
tangle in the inherited subsequence order, so b(D0)<=b(D) up to the
fixed conventions for subdivisions. There are 2l distinct physical
endpoint sites, forcing b(D)>=c l for an absolute c. Combining these
two bounds proves the other direction of (1).

## 4. Parallel copies share the core geometry

There is an additive batching version. Suppose D_1,...,D_r have the
SAME registered core D0, with arbitrary independent planar decorations,
and l_j chords in their respective full diagrams. Their consecutive
block matching on one rim has a realization of size

    O(b(D0)+sum_j l_j).                                            (2)

Here the core is paid once, not r times. In a fresh product neighbourhood
of F0, bridge its existing chart once to the coarse O(h)-size disk-and-
bands chart. Put r parallel copies of that coarse chart in the product,
at cost O(rh), and bridge the outer charts back once. These are actual
parallel ribbons, with the same registered core feet; their internal
order is the product order.

Give each copy its own annular collar decoration. Reserve one common
endpoint-free seam. Each noncrossing decoration can be placed off that
seam because the hole and seam can be chosen in the region adjacent to
the same reserved interval. After cutting at the seam, the slab between
consecutive annular charts is a rectangle times an interval. Coning
its boundary costs the sum of the two chart sizes. The total is
O(sum_j l_j), since l_j>=2h. No overlay of decorations at different
levels is required.

The new foot subdivisions on each copy's vertex rim are extended
through its coarse face prisms by the same sum-of-boundaries coning
construction. They need not be propagated to every parallel level.
Thus independently subdivided rims do not hide a common-refinement
cost or an extra factor of r.

Reserve a small gap on the vertex-disk rim as well. Join the parallel
vertex disks by narrow untwisted bands in that gap, avoiding every
core and decoration strip. A tree of disks joined by such bands is
one disk. Use two subintervals of the reserved gap at intermediate
copies. Its boundary lists the copies as consecutive blocks, with the
chosen root fixing their order; orient the connecting bands to give
the stated reading. Drilling a neighbourhood of this single disk gives
the one-ball, one-rim realization in (2). All additional stock is linear.

This batching statement shares IDENTICAL registered cores. It does not
permit an independent permutation of the core feet on each copy.

## 5. Entropy scope

For a fixed registered core, the number of l-chord decorations is
exp(O(l)): choose the positions of its retained feet in the full rim,
then choose the noncrossing matching in its known face order. Hence
the simultaneous-copy family has logarithmic count at most

    log(number of shared core choices)+O(sum_j l_j).

The batching is a genuine geometric saving when the same expensive
core is repeated, but those repeats do not independently reproduce
its entropy. Independent core permutations or independent core types
would require a new relative registration construction. Neither (1)
nor (2) supplies that extra operation.

The reduction concentrates the lower-bound task on maximal-genus
registered cores. It does not settle their minimal tangle cost, and
does not establish a superexponential sphere lower bound.

The words agent independently audited both the core transfer and the
batching. In particular the one-time coarse-chart transition, sum-cost
annular slabs, and tree of vertex disks in the reserved gap pass with
the actual endpoint orders retained.

## Independent words audit

The relative construction and batching costs pass. The annulus uses the
actual boundary of the embedded ribbon surface, so neither a disk cap
nor an unknot assumption is hidden. Coarsening inside a fresh product
collar is essential: it pays the original O(b(D0)) chart only once,
after which r levels cost O(rh). At each level, new rim-foot subdivisions
can also be extended across the adjacent coarse surface-face prisms by
coning their boundaries. Side rectangles are triangulated once with the
prescribed subdivisions on their two level rims; the cost is the sum
of those subdivisions, not a common overlay. This supplies the relative
interface used by the independently decorated annular slabs.

The reserved gap permits a chain of disjoint connecting bands, with
two private attachments on each intermediate disk. Its regular
neighbourhood is a disk, and the chosen orientations give consecutive
block order. The source pairing on each level is exactly the common
registered core pairing. The construction supplies no freedom to
reorder that pairing independently between levels.
