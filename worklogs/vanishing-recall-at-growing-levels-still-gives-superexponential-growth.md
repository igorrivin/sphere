# Only a vanishing fraction of the epoch's marks need survive its reset

In the [growing-level count](resetting-page-marks-only-at-growing-levels.md), it suffices to identify an arbitrarily selected fraction of the joins from the closing epoch. The fraction can tend to zero. The returned positions can also include false positives, and the successful readings may all come from the easiest fragments. The missing positions can be guessed just once at the growing boundary where their marking states are needed in the inverse.

Use the volume, inverse and cut hypotheses of that count, with the following modification. Write one private join mark at each ordinary input hole. Assign a mark at a cut endpoint to one daughter, so that every such occurrence still needs to be restored exactly once at its epoch boundary. Additional roles, sentinel sites or duplicates are allowed if their restoration costs \(O(1)\) inverse bits per ordinary mark or hole in aggregate. Include them in the geometric budget. Keep the former ordinary joins as candidates while their epoch is current, exactly as in the original count.

Fix a full depth \(J\) ending with a growing level, and put \(K=2^J\) for the number of original seeds. After undoing the later operations, consider all growing resets of epoch \(s\) together. Assume that their outputs and the usual inverse hints give the station pools for their input lists, of at most \(C_0K\) positions in total. Only existing, actually addressable station positions count. Pool order can be obtained by concatenating the ordered nodes, holes and stocks in those nodes. Suppose the geometry returns a set or list of \(O(M_s)\) candidate positions across the pools, of which at least \(q_s M_s\) distinct positions were true marks. Here
\[
 M_s=\frac{K}{2}\,a_s2^{-s}
\]
is the total number of ordinary marks of this epoch. To check the equality, a level-\(j\) input has \(h_j=2^{j-s}\) holes, and the whole tree has \(2^{J-j-1}\) such mergers. Their product is independent of \(j\). At a reset allow an inverse supplied with the *full* original set to restore the two marked inputs at the previous geometric and hint costs. This last assumption includes restoring the working-chart incidences, beyond just naming the stations.

Write \(w_s=1/((s+2)(\log(s+3))^2)\) and \(a_s=\lceil 2^s w_s\rceil\). Identify the true members of the returned candidates by a binary mask at a cost of \(O(M_s)\) bits. If \(u\) marks remain, the inverse can specify their unordered positions by one subset index. Its length in nats is at most
\[
 \log {\lfloor C_0K\rfloor\choose u}+O(1)
 \ \le\ (1-q_s)M_s\log(1/w_s)+O(M_s),
 \qquad 0\le u\le (1-q_s)M_s .
\]
Indeed \(K/M_s\le 2/w_s\); use \(u\log(eC_0K/u)\) and the boundedness of \(t\log(1/t)\) on \([0,1]\). The additive constant is uniform also at \(q_s=1\). An arbitrary number of different choices of which marks survive adds no further inverse charge.

The candidate count and recall may also be bounded **in expectation** under the cut-history distribution, keeping the uniform volume, pool and restoration bounds. For each outcome the mask price is linear in that outcome's candidate count. The subset price is at most \(u\log(1/w_s)+O(M_s)\) without any restriction on \(u\le M_s\). Taking expectations gives the same inverse-entropy estimate as soon as \(\mathbb E u\le(1-q_s)M_s\) and the expected candidate count is \(O(M_s)\).

Before this additional hint is subtracted, the ordinary levels of epoch \(s\) contribute at least \(M_s(\log(1/w_s)-O(1))\) in expected conditional entropy. The leading coefficient is one: the [logarithmic lower-tail estimate and candidate-index upper bound](resetting-page-marks-only-at-growing-levels.md) give \(s\log 2-O(1)-\log(C(1+a_s))\) per ordinary hole. Subtract the subset hint only at the reverse reset. The total volume, previous growing-level inverse charges and \(\sum_s O(M_s)\) all remain \(O(K)\). The resulting log-count per seed through epoch \(S-1\) is at least
\[
    \frac12\sum_{s<S} q_s w_s\log(1/w_s)-O(1).
\]
Size pigeonholing and erasing the finite roles cost \(O(K)\) in total. Consequently divergence of this displayed sum suffices for a superexponential sphere count under the stated geometric hypotheses.

For instance take \(q_s=1/\log\log(s+e^e)\). The sum grows on the order of \(\log\log\log S\), since its tail terms are comparable to \(1/(s\log s\log\log s)\). With \(J=\Theta(2^S/(S(\log S)^2))\), this gives \(\log S_N=\Omega(N\log\log\log\log\log N)\) at a sequence of sizes. This offers room for a geometry that reads only concentrated, cheaply accessible portions of the archive. A measured recall fraction on isolated charts does not by itself establish the whole-history reset and restoration hypotheses.

## How many tetrahedra can each recovered mark cost?

On the displayed schedule and with the displayed recall, a recovered mark may cost up to
\[
                   O\!\left(\frac{\log(s+2)}{\log\log(s+e^e)}\right)
\]
additional tetrahedra. Assume for a uniform volume bound that the total number of paid-for marks in the epoch is at most \(Cq_s M_s\) in every history, in addition to the previous geometric costs. The new normalized volume in the tail is bounded by a constant times \(\sum_s 1/(s\log s(\log\log s)^2)<\infty\). The same price in inverse bits is summable in expectation. The expected information left after naming the lost marks still grows like \(\log\log\log S\) per seed. Thus the five-log conclusion tolerates an unbounded physical expense per recovered mark.

There is a schedule-independent threshold for a construction with full recall. Suppose a growing reset and all its associated repairs cost \(O((1+c_s)(M+h))\) per donor in cells and inverse bits, with the earlier ordinary operations and inverse guarantees. Here \(M\) is its current mark count, \(h\) its input width, and \(c_s=o(\log(s+2))\) need not be bounded. One can choose the schedule so that the sphere count still grows superexponentially, without a specific iterated-log rate.

Choose disjoint blocks of epochs \([m_j,2m_j)\), with \(m_j\ge e^{j^2}\) sufficiently large that \(\max_{m_j\le s<2m_j} c_s\le \log(m_j)/j^2\). In each such block take \(w_s=1/(m_j\log m_j)\) and \(a_s=\lceil 2^s w_s\rceil\). Take no ordinary levels outside the blocks, retaining every growing level. Both \(\sum_s a_s2^{-s}\) and \(\sum_s(1+c_s)(1+a_s)2^{-s}\) converge: the bulk terms are at most constant multiples of \(1/\log m_j+1/j^2\) per block and the rounding terms are summable. The site-loss, mean, second-moment and logarithmic lower-tail arguments require only this bounded total normalized site loss. For one arbitrary flag per hole at growing levels, the normalized cost is summable too: the sum of \(2^{-s}\sum_{i\le s}(1+a_i)\) is at most twice \(\sum_i (1+a_i)2^{-i}\).

Inside a block, \(a_s\) is large and the surplus per ordinary hole after guessing its former join is at least \(\log(1/w_s)-O(1)\), by the same logarithmic lower-tail and candidate bound. Summing over its \(m_j\) epochs gives a positive constant of log-count per seed in each sufficiently large block, since \(m_jw_s\log(1/w_s)\ge1\). Any additional losses already bounded by the convergent reset charges sum to a constant per seed over *all* blocks. The number of completed blocks tends to infinity while volume per seed remains bounded. Size pigeonholing now gives an unbounded log-count per tetrahedron, and the [recoverable sphere-word construction](two-pillows-for-flagged-sphere-words.md) propagates that conclusion to the growth limit.
