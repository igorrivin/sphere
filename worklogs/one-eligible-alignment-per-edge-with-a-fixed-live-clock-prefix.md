# Indefinite clock runs with erasures and ambiguous contacts

The [one-step clock](one-unit-of-clock-motion-for-factorially-many-contact-matchings.md) has an exact inverse for arbitrarily long fixed-width runs initialized with blanks. A sphere can also omit true contacts and supply spurious ones. The price depends on the *average number of proposed pairs per retained birth*. The proposals may come from a relation computed by the decoder, including one given by common membership in an unnumbered group.

## A pair of endpoints can be a candidate just once

Take two initial rows of at least \(w+1\) unmatched blanks each. In every round rotate the first right entry to the back, choose \(r\in\{1,\ldots,w\}\), and insert one fresh entry at index \(r\) in **both** rows, with indices starting at zero. The two new entries constitute a true pair. After \(T\) rounds the terminal observations are the two ordered rows of sites and any supplied cross-row relation \(F\). Blank sites need no individual names.

Call indices \(0,\ldots,w\) live. A left site outside the live prefix stays outside. On the right a site at zero rotates to an index at least \(w+1\) after insertion, and every old site at index \(j>w\) stays outside: after rotation its index is at least \(w\), and the new entry at \(r\le w\) pushes it one place back. While two existing sites remain live across an update, their indices change according to

\[
 i'=i+\mathbf 1_{r\le i},\qquad
 j'=j-1+\mathbf 1_{r\le j-1}.
\]

The right site here has \(j>0\). If \(i\ge j\), then \(i'-j'\ge i-j+1\). Thus an arbitrary left and right endpoint, even ones born in different rounds, can occupy the same *eligible* index \(1,\ldots,w\) at most once during the run. The terminal suffixes can keep growing without creating a later eligible meeting. With the exact true relation the newest pair is the unique equal-index pair, since every true pair met at its own birth. Delete that pair and rotate the right row back. Iteration recovers all \(T\) ranks. The exact terminal matching stock is consequently \(w^T\).

## An inverse using a candidate relation

Suppose at least \(k\ge1\) of the \(T\) true births belong to the proposed relation \(F\), and \(|F|\le E\). For each encoded history select exactly \(k\) such births. Supply a binary mask of the selected rounds, costing at most \(T\log 2\) nats. In reverse, at each unselected round supply its true gap in a fixed-width field of \(\lceil\log_2 w\rceil\) bits. At a selected round restrict \(F\) to surviving endpoints and compute the list of proposed edges with equal eligible indices. Its size \(c_t\) is known to the decoder before it reads the ordinal of the edge to delete. Use \(\lceil\log_2 c_t\rceil\) bits to specify that ordinal.

Along the true inverse each edge of the original \(F\) can occur on at most one candidate list, by the preceding lemma. In particular \(\sum_{t\text{ selected}}c_t\le E\). Concavity of the logarithm gives

\[
 \sum_{t\text{ selected}}\log c_t\le k\log(E/k).
\]

The mask and these fields give prefix-free descriptions for a given terminal relation because the decoder knows the number of rounds and the length of each next field. Padding or the binary tree bound therefore bounds the log fibre by

\[
               (T-k)\log w+k\log(E/k)+O(T).
\]

Suppose a fraction \(f\) of the \(w^T\) histories give spheres of size at most \(N\) from which the two orders and a qualifying relation are read, with at most \(A\) additional nats of advice given the sphere. Then

\[
       \log\sum_{v\le N} S_v
           \ \ge\ k\log(wk/E)+\log f-A-O(T).
\]

Finite simplex roles cost \(O(N)\) nats of advice, and starting and orienting two known terminal circles costs \(O(\log(T+w))\). There is no need to find a preferred matching inside \(F\) or to know the times of the witnesses. A relation with large degree at a few sites is admitted on the same terms. Its full list of \(E\) edges need not be present as individual simplices.

For example, if a common, possibly anonymous partition groups the terminal sites from each shore into cohorts of at most \(b\) on the right, propose every cross-pair in the same cohort. Then \(E\le b(T+w+1)\) for the minimal initial stock. If all true pairs share a cohort, \(T\gg w\), and the two cohort partitions with their common class identification are material, the retained logarithm before geometric costs is at least \(T\log(w/b)-O(T)\). For cohorts consisting of consecutive groups of \(b\) birth times, the blanks can be excluded and \(E\le bT\) holds exactly. Neither order inside a cohort nor relative chronology between cohorts is required. At sphere size \(O(T)\) and \(f\ge e^{-O(T)}\), any \(w/b\to\infty\) would suffice. Constructing the common cohorts in a sphere at that cost is an additional geometric requirement.

The [finite check](verify_fixed_prefix_clock_candidates.py) exhausts seeded runs at small widths. It tests the one-meeting property on *every* proposed cross-pair, the exact inverse and a decoder supplied only a cohort relation with dropped births and false pairs.

## Complete birth cohorts on independent shores or just the left shore

Take exactly \(w+1\) initial blanks. Partition the \(T\) births chronologically into \(H\) groups of known sizes \(b_1,\ldots,b_H\le b\), keeping blanks outside the partition. The two terminal numerical rows have fixed length \(T+w+1\). The observations in this paragraph have no further abstract bank-shape choices. If a fraction \(f\) of histories is under consideration, let \(J\) be the population of joint pairs of row partitions *including* the correspondence of their anonymous groups. Each such observation permits at most \(\prod_h b_h!\) actual matchings, since each matched pair stays within its group. The exact inverse gives

\[
 |J|\ge f w^T/\prod_h b_h!.
\]

Let \(M_L,M_R\) be the numbers of separate, independently anonymous partitions on the left and the right respectively in this population. For each pair of separate partitions there are at most \(H!\) identifications of their classes. Thus \(M_L M_R H!\ge |J|\), and at least one shore has at least \(\sqrt{|J|/H!}\) different partitions on its fixed abstract row. The two diagrams can be built independently. If both are read from two separately marked spheres, a connected sum with the joining sphere marked costs a bounded additional number of tetrahedra after choosing flags and replacing a small internal ball in each marked simplex by a fixed standard patch. Guessing the group correspondence needs at most \(\log(H!)\) nats and neither construction has to carry paths to the other.

In fact the *left shore by itself* has at least

\[
                      f w^T/(H!\prod_h b_h!)
\]

different anonymous birth partitions. Given one such partition, assign its groups to their chronological names in at most \(H!\) ways. Within each known group assign its actual consecutive birth names in at most \(b_h!\) ways. Now delete the latest name and read its current left index, which is exactly its insertion rank. The left row has no rotation. Repeat until only the original blanks are present. This recovers the word of ranks, including the order of all deleted sites, without any information from the right. For example \(T=w^2\), \(b=\lfloor w/q\rfloor\), and \(q\to\infty\) with \(q\log w=o(w)\) give \(H=\lceil T/b\rceil\) and \(\log(H!)=o(T)\). The last group may be shorter. With \(f\ge e^{-O(T)}\) the left-shore partition stock then has logarithm at least \(T\log q-O(T)\). Rooting and opening a physical numerical circle costs only a flag when it already carries the sites in order.

## A cut and cap construction preserving interleaved groups on the original rim

There is a genuine linear construction for a single shore if the groups can be distributed into a fixed number \(p\) of families such that within each family no two groups alternate on the rooted bank circle. In precise terms there are no four cyclically ordered occurrences \(a,b,a',b'\) with \(a,a'\) from one group and \(b,b'\) from another group of that family. A class may have arbitrarily many feet. Different families can alternate arbitrarily. All blanks are kept as distinct unused rim stations.

Form the [doubled fixed-knot contact ribbon, cut system and two bulk bank disks](reading-matched-knot-scars-from-their-suspended-cap-orbits.md). For this one-shore construction the other bank can be chosen freely. Put its contacts in consecutive class blocks and match each block to its source occurrences in their circular order, choosing compatible cyclic parametrizations at the paired scars. This substitutes a new dummy target matching for the purpose of exhibiting the specified single source partition. Use two contacts per real station as in the cut-system construction, and reserve unused marks on the source rim for blanks. All source scar incidences then lie at their own places on the original bulk bank rim after cutting.

For each of the \(p\) families construct one motion of the compressed planar surface. On the source bulk disk put the feet on a convex polygon in bank order. Consecutive visits of any one group may be connected into a tree by the successive sides of its convex hull, omitting the closing side. Use small inward push-offs of rim edges when two selected feet are neighbours on the polygon. No two such trees of the family cross, by the nonalternation assumption. Extend their leaves to the corresponding source cuffs through disjoint local fingers in the cuff collars. Disjoint neighbourhoods of these trees and cuffs are disks with holes, one hole per station of the group in its cyclic order. Their total mesh, together with the complementary bank disk, takes \(O(T+w)\) cells: the disjoint trees and the rim give a plane graph with linear total edge count and the subdivided complementary face walks have linear total length. Place the same motions in the consecutive target blocks. Rotate each group's holes by one place as in the [relative disk rotation](reading-matched-knot-scars-from-their-suspended-cap-orbits.md); for a singleton use the identity. These supported motions are simultaneous in the family and match on each paired cuff under the chosen dummy matching. All other cuffs are fixed.

Adapt the two bulk-disk triangulations separately for each family. Isotope the bank part of each tree to meet its cuff through a fixed small terminal interval, so two successive adapted charts differ only in the interiors of the two bulk disks and use the same ordered boundary triangulations. The product of a disk with an interval is a ball: cone its triangulated boundary, including the two adapted end disks and the constant-chart lateral rectangles. This changes the charts at linear cost with the prescribed boundary correspondence. The rest of the compressed planar surface uses its fixed collar and complementary charts; the interiors of individual cuff holes have yet to be capped. Composing the \(p\) motions uses \(O(p(T+w))\) tetrahedra. Their actions on the set of source scars have disjoint support across families, regardless of how their supports cross in different time slabs. The total permutation on the source cuffs is exactly one cycle per group.

Cap the cuffs and fill a section of the resulting capped sphere mapping torus along the once-around time slope as in the fixed-knot construction. The ambient closed manifold is \(S^3\). The marked orbits of the cap centres meet the original source bank at exactly the grouped stations. Bank, cuff, orbit and section roles are a fixed palette. The source rim, its unused blanks and the whole anonymous partition survive, including groups of equal size with arbitrarily interleaved occurrences between families. No necklace labels on the caps are required. An orientable numerical bank or supplied starting flag fixes its reading direction. This construction does not supply a cheap family decomposition for all the left-shore partition stock above. Indeed an upper count for partitions admitting \(p\) families is \(p^T4^T\) on \(T\) given real positions: assign a family at each position and use the Catalan bound for the noncrossing partition on each family's positions. Choosing the ungrouped blank positions adds at most \(2^{T+w+1}\).
