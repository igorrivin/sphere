# Entropy of the weighted forest construction for monotone source order

Let the sources be processed in their numerical order and let \(\pi_i\) be the target rank at time \(i\), with both indices starting at zero. Suppose a forest of common cap runs is shortened and the remaining shared steps are charged according to their lengths. Let \(W(\pi)\) be the minimum total omitted run weight, measuring a weight in original transverse chords. There is an absolute constant \(C\) such that
\[
   \#\{\pi:\ |\pi|+W(\pi)\le V\}\ \le\ C^V.
\]
This bounds the number of permutation inputs at the volume estimate supplied by the forest. A sharper geometric volume estimate for the same permutations or a construction with additional recoverable data would require its own analysis. [Common cap runs](outerplanar-cap-meetings-from-the-two-registers.md) · [Sphere construction using a forest](linear-size-sphere-fillings-from-the-retained-connector-cells.md#discarding-long-shared-arcs-while-keeping-every-matching-edge)

## The weight on two target ranks

For each row \(i\), sort the strictly larger targets written after it,
\[
       P_i=\operatorname{sort}\{\pi_j:j>i,\ \pi_j>\pi_i\}.
\]
Its consecutive pairs \(xy\) are the edge units of colour \(i\). The weight \(w(x,y)\) is the number of colours supplying that edge. To prove this interpretation, follow the chord born between source \(i\) and target \(\pi_i\). Its successive descendant chords form a path from the source to the largest rank encountered since its birth, then down through the larger encountered ranks in order, ending at \(\pi_i\). A new target above the current maximum splits the source-side piece. A new target in the interior of the ranked path splits its unique containing interval. Smaller targets leave the path intact. These are exactly the intersections with the slit from the next source, because all future sources lie after source \(i\) and before the entire target block. The ends at the source and at \(\pi_i\) retain their empty labels. This leaves precisely the consecutive pairs in \(P_i\) with two occupied ends.

For \(x<y\), all occurrences use the bank at \(x\) facing larger ranks and the bank at \(y\) facing smaller ranks. Indeed each cut labels the new endpoint according to the side containing the other end of that chord. The relative order of old endpoints is preserved. Parallel chords between the same slots are consecutive at both ends since they bound a disk strip with no other boundary slots. Thus a positive \(w(x,y)\) is the weight of one run. Equivalently, writing \(t_x\) for the time of rank \(x\),
\[
    w(x,y)=\#\{i:\ \max_{x<z<y}t_z<i<\min(t_x,t_y),\ \pi_i<x\}
       \qquad(x<y),
\]
with empty maximum \(-1\). In particular, alternating arbitrary low targets with a decreasing list of new high targets leaves all low-to-low weights unchanged.

The same weights hold when every target is processed in increasing numerical order, for the same fixed source-to-target assignment and the same two ordered blocks of slots on the stock circle. A new target is larger than every old target, so its slit never subdivides a target-to-target segment. It cuts the source-side piece of the chord born at source \(i\) precisely when the incoming source has numerical rank greater than \(i\). Indeed the old target end of that piece lies below the incoming target, and exactly one of its two ends must lie between the incoming source and target. The visited later targets are therefore exactly the members of \(P_i\), already in increasing order. Every new cut prepends the incoming target to the target list along the chord, so the completed chord has exactly the same consecutive pairs with two occupied ends. This proves the counting theorem also for an increasing-target schedule. More generally, for the original two-block Gu construction the two schedules interchange only jobs with nonalternating original chords, and such swaps preserve the marked chronological object. [Commutation of disjoint chords](chronologies-of-one-permutation-on-the-connector-rim.md#interchanging-two-disjoint-chords)

## Deleting a row and projecting a forest

For a forest \(T\) in the weighted graph, let \(a_i(T)\) be the number of pairs in \(P_i\) missing from \(T\). Its total bill is \(\sum_i a_i(T)\). Delete one row with target \(g\), keeping all remaining ranks temporarily unstandardized. There is a forest \(T'\) for the shorter permutation with
\[
      a'_i(T')\le a_i(T) \quad\text{for every retained row }i.
\]

For a retained colour, each consecutive pair \(xy\) in its shorter list is realized in the old list by \(xy\) itself, or by the two edges \(xg,gy\) when \(g\) intervenes. Include in \(T'\) every pair for which at least one colour's whole realizing path lies in \(T\). The resulting simple graph is a forest. To see this, first keep the old direct edges of \(T\) away from \(g\). On removing \(g\) from \(T\), its distinct neighbours lie in distinct components. A candidate pair \(x<g<y\) realized through \(g\) joins two such neighbours. At a witnessing time \(i\), \(x\) and \(y\) are respectively the nearest surviving old ranks on the left and right of \(g\), excluding \(g\) and the row at time \(i\). Any intervening rank would exceed \(\pi_i\) and hence would occur in the same list if still alive. The surviving set shrinks with time, so \(x\) can only move left and \(y\) can only move right. Each change of pair introduces at least one endpoint that has never appeared earlier. The graph of distinct transit pairs is therefore a forest on the neighbours, including after restriction to pairs whose two old edges lie in \(T\). It remains a forest after identifying each neighbour with its own distinct component of \(T-g\). This proves the claim about \(T'\).

For any one retained colour, realizing paths for its different pairs have disjoint edge sets within that colour's path. Each shorter pair absent from \(T'\) has an old omitted edge on its realization. Charging one such edge per absent pair proves the coordinatewise inequality. Iterating gives the same conclusion for any pattern selected from the permutation. In particular, inserting arbitrarily positioned guard rows preserves or increases the minimum total bill. The proof also applies to each of several disjoint sets of rows with separate projected forests, keeping the charges in their own colours.

## A forbidden pattern detected by two colours

Fix \(k\ge0\) and put \(m=2k+1\). Above ranks \(0,1\), form \(m\) consecutive triples \((b_j,b_j+1,b_j+2)\) with \(b_j=2+3j\). Take the following write order.

1. Write rank \(0\), then the middle rank of every triple in order.
2. Write rank \(1\), then the two outside ranks of every triple in order, left before right.

Colour \(0\) supplies both short edges of every triple. Colour \(1\) supplies its outside pair. These three edges form a triangle, and different triples have disjoint vertex sets. Every forest consequently misses at least \(m\) units from those two colours combined. At least one of the two colours has more than \(k\) missed units. The pattern has length \(6k+5\). By the projection lemma, every permutation admitting a forest with at most \(k\) misses in each colour avoids this specific pattern.

Fox's Theorem 3 bounds the Stanley–Wilf limit of any length-\(\ell\) pattern by \(2^{c\ell}\) for an absolute \(c\). The avoidance counts at finite size \(r\) are bounded by the \(r\)-th power of that limit, by supermultiplicativity. Thus at most \(2^{c(6k+5)r}\) permutations on \(r\) rows admit a forest with at most \(k\) misses in each colour. [Jacob Fox, *Stanley–Wilf limits are typically exponential*, Theorem 3 and the introduction](https://arxiv.org/pdf/1310.8378)

## Charging the permutation to its total bill

Choose a minimizing forest and abbreviate \(a_i=a_i(T)\). Record the nonnegative values \(a_i\) in source order and then in target order. Unary encodings use \(2(|\pi|+W)\) bits altogether, plus an encoding of \(|\pi|\) costing at most \(|\pi|+1\) bits. For every \(k\) appearing in the lists, retain only the rows with \(a_i=k\). Their induced permutation has a forest with at most \(k\) misses per retained colour by projection. If there are \(n_k\) such rows, encode their relative permutation by its rank among the avoiders of the displayed pattern, using at most \(c(6k+5)n_k+1\) bits. The two lists specify the positions and target ranks of this latter permutation for every \(k\), so the description recovers \(\pi\). Its aggregate length is \(O(\sum_k(k+1)n_k)=O(|\pi|+W)\). Counting all descriptions of length at most that bound proves the stated estimate.

The checker compares the time formula and bank signs to the original boundary-chord update for both increasing schedules. It constructs the projected forest after each possible single deletion from two independently ordered greedy forests, checks every colour's inequality, and verifies the units of the two designated witnesses in the forbidden patterns. [Verification script](verify_monotone_cap_run_weights.py)

The same volume estimate has an exponential input count for schedules that grow a contiguous interval of target ranks, with arbitrary choices of the next end and source. [Projection to the two increasing schedules](growing-one-target-interval-and-projecting-its-cap-forest.md)
