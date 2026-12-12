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
