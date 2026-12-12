# A bounded stock sustains arbitrarily many short-transfer levels

The [short terminal transfer](many-rounds-of-transfers-from-a-short-terminal-band.md) can keep **every mutable stock between zero and \(B\)** for a whole run, with a uniform marginal at every level. One can therefore initialize an expensive structure at each original seed once, then run arbitrarily many ordinary levels at the same width. Deterministically truncating only the first donor is replaced by a two-sided acceptance rule.

Choose integers \(1\le w\le B\). Give each seed one slot with a fixed protected core, a fresh private far endpoint, and \(X\) mutable sites counted from its active end, with \(X\) uniform on \(\{0,\ldots,B\}\). The core may have constant size. Choose its chart by a public rule given the reserve size, or supply suitable seed types. Assume the chosen seed and any preprocessing have size at most \(g(B)\). Use independent input donors at each merger. For a pair of corresponding slots with reserves \(X,Y\), independently draw \(Z\) uniformly on \(\{0,\ldots,w\}\) and set
\[
 k=\begin{cases}
 Z & \text{if } X\ge Z\text{ and }Y+Z\le B,\\
 0 & \text{otherwise}.
 \end{cases}
\]
Transfer the last \(k\) mutable sites of the first stock to the second. A zero transfer uses its neutral end convention. The resulting reserves are \(X-k,Y+k\). Toss **one** independent fair bit for the whole merger to exchange the numbers of the two output shores in every slot. Recording that bit once is permitted. For the conditional entropy count use the actual \(k\), not the rejected proposal. Both stocks always remain in the prescribed range. The two protected far endpoints are never transferred.

## Exact stationarity

Suppose corresponding input reserves are independent uniform on the square \(\{0,\ldots,B\}^2\). Let \(P_-\) be the first-to-second transfer kernel before any swap, and \(R\) the interchange of coordinates. The kernel \((P_-+RP_-R)/2\) is symmetric. Indeed for any accepted nonzero displacement \((-z,z)\) its reverse \((z,-z)\) is accepted from the destination with the identical proposal probability; all rejected proposals give self-loops. The uniform measure \(\pi\) on the square is consequently stationary under this symmetric kernel, even though the square decomposes into separate fixed-sum classes. Since \(\pi R=\pi\),
\[
     (\pi P_-+\pi P_-R)/2
       = (\pi P_-+\pi RP_-R)/2
       = \pi .
\]
The left side is exactly the law of the two numbered daughters. In particular each individual numbered daughter has a uniform reserve. At the next level the two full donors are independent, so corresponding input reserves again have the required product law. This induction uses no independence between different slots in one donor, and the shared fair bit can correlate those slots. Auxiliary finite hints that change the move or the numbering based on the two current reserves would require their own stationarity check.

As a finite check, enumerating every integer triple \((X,Y,Z)\) and both outcomes of the fair bit for \((B,w)=(1,1),(4,1),(8,2),(21,7),(48,12)\) gave precisely \(2(w+1)\) preimages per ordered output pair, including pairs at either boundary.

The event \(X\ge w,\ Y\le B-w\) has probability
\[
                    \left(1-\frac{w}{B+1}\right)^2.
\]
Conditional on the inputs on this event, all \(w+1\) ranks occur uniformly. On other inputs the actual rank entropy is nonnegative. Conditional on the complete donors, use independent proposals over the holes and add their entropies. With \(B=4w\), the expected cut information is at least \((9/16)\log(w+1)\) per input hole for **every level**, regardless of the length of the run. One may instead take \(B/w\) tending to infinity to make the leading coefficient approach one. For instance \(B\ge 2w\log(w+1)\) gives at least \(\log(w+1)-1\) nats per operation. This last choice also accommodates a lossy inverse saving only a diverging factor from the unrestricted old-rank index.

## Geometric budget and material losses

Run \(a\) levels, with \(K=2^a\) independent seed occurrences. Each level includes \(K/2\) paired input holes across its merger occurrences. Assume the combined geometric overhead is \(O(Ka(1+c(w)))\) in addition to \(K g(B)\), and complete sphere output and inverse charges are as in the [short-transfer criterion](many-rounds-of-transfers-from-a-short-terminal-band.md). With a material old join and bounded per-hole hints, subtracting these hints spends \(O(Ka)\) bits. The per-merger flag allowance sums to \(O(K\log(2+g(B)+a(1+c(w))))\) under the corresponding node-size bound; fixed final roles spend \(O(N)\) at size \(N\). Input reserve randomness can be dropped in the lower bound on history entropy. Taking \(a\) much larger than \(g(B)\) at each chosen width permits arbitrary finite initialization cost. If \(c(w)=o(\log w)\) this gives divergent logarithmic count per tetrahedron under the geometric hypotheses. For the weaker inverse with at most \((C(w+1)/f(w))^h\) candidates at width \(h\), the larger choice of \(B\) above leaves \(\log f(w)-O(1)\) nats per hole before the remaining costs. This is a counting and initialization result; it does not construct inexpensive repeated access to the moving sites.

The update must preserve the two numerical reserves exactly. If chart operations consume at most a fixed number of mutable sites in each daughter, one sufficient implementation supplies exactly enough new useful sites at its active end to make up that loss. Their order, roles and old sites must remain recoverable at the permitted inverse cost. In a free cone \(u*D\) whose rail ends in \(b\) with pole \(p\), attaching one tetrahedron \(u p b b'\) along the boundary triangle \(upb\) extends the base by the triangle \(pbb'\). The new end face is \(upb'\); declare the former neutral \(b\) useful and \(b'\) neutral. Repetition adds one useful station and one tetrahedron per step. This elementary padding is available where the end is indeed free and subsequent window and archive roles allow that designation; it cannot on its own restore materials erased by a cut. Without replacement a fixed positive loss at each level is incompatible with a bounded stock in an arbitrarily long run.

For a single inherited ordered access tree that follows one root-to-leaf path and attaches its old sectors to fresh roots, the choices themselves have a code of length linear in the total path cost plus startup and the number of operations. Hence this particular tree pays at least a logarithmic mean cost for these stationary ranks. The [ordered-tree argument](ordered-access-tree-scripts-across-independent-donor-mergers.md) makes explicit which restriction a material shortcut must escape.
