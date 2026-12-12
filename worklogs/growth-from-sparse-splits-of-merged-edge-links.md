# A growth criterion for repeated merges of many edge links

A sparse choice of sites can be inexpensive enough to repeat at infinitely many sizes. The following criterion specifies how rarely to increase the number of sites per active link, allows irregular link sizes, and includes the information needed to undo the operations. Its topological hypothesis is a simultaneous operation on whole marked sphere triangulations. Individual operations on separate chains do not supply the required inverse.

Suppose a seed sphere has one ordered active fragment with \(m_0\) useful sites. Allow any sufficiently large fixed \(m_0\). At level \(j\) every donor in the construction has the same number \(h_j\) of numbered fragments; their individual lengths can depend on all earlier choices. Merge two donors by concatenating the useful lists in each pair of corresponding fragments. There are two types of levels.

* At an ordinary level split **every** concatenated list into two daughters and keep them both. For a list of \(l\) useful sites, all integer prefix lengths in \([\lceil l/4\rceil,\lfloor3l/4\rfloor]\) must be available for \(l\ge4\), with the complementary suffix in the other daughter. For small lists allow a nearest-half split. At most a fixed \(C\) useful sites per fragment may be lost in the operation, including the selected station itself. Number the daughters in a known order. For the estimates below one may alternatively interchange the two daughter slots by a public independent fair bit; storing all such bits costs only \(O(h_j)\).
* At a growing level keep the concatenated list whole. At most \(C\) useful sites may be lost in each concatenation.

Assume the net tetrahedron count is at most the sum of the two input counts plus \(C(h_j+1)\) at either type of level. The output is an actual sphere. Given that output, allow \(O(h_j+\log(2+n))\) bits of supplementary information in a merger of size \(n\) to recover **both ordered inputs and every chosen cut rank**, including any necessary active-fragment data. It suffices, for example, to have a bounded number of flags per whole merger and bounded extra choices per fragment. This assumption rules out independently guessing one of \(l\) old interfaces on every newly cut list. Finite simplex-role markings on the final sphere contribute at most \(O(N)\) extra inverse bits in final size \(N\).

Under these hypotheses sphere triangulations satisfy \(\log S_N=\Omega(N\log\log\log N)\) for every sufficiently large size, using the established exact-length sphere words for padding.

## Schedule and cost

In epoch \(s=0,1,\ldots\), take
\[
        a_s=\left\lceil\frac{2^s}{(s+1)^2}\right\rceil
\]
ordinary levels and then one growing level. A depth-\(j\) donor contains \(2^j\) original seeds. In epoch \(s\) there are exactly \(2^{-s}\) active fragments per seed, because ordinary levels double the fragment count and growing levels hold it fixed. The total number of fragment operations per seed, summed over all levels, is at most a fixed multiple of \(\sum_s(a_s+1)2^{-s}<\infty\). Hence a depth-\(J\) output has at most \(C_0 2^J\) tetrahedra. Inverting all mergers using the allowed hints costs at most \(O(2^J)\) bits. In fact the fragment charges just summed are finite per seed, and the flag charges sum to at most a constant times \(\sum_{j\ge1}j2^{-j}\) per seed. Prefix-free coding of bounded hints, including their lengths if needed, has the same bound.

## Unequal fragment lengths

Use independent equally distributed donors at each merge, starting from a fixed seed. At each ordinary node choose independently and uniformly among the permitted middle-half cuts at every fragment, *conditional on the inputs*. If the two central choices of an odd small list are allowed, randomize symmetrically; bounded rounding errors can instead be counted in the site-loss constant. A fixed numbered daughter has expected useful length between the mean parent length and that length minus a fixed constant. At a growing level its mean lies between twice the previous mean and that number minus a constant. The bounds hold in every fixed slot since the two child donors have the same law. If loss rules depend on earlier data they can change the means by at most that same constant in each step. Scaling by \(2^s\) throughout epoch \(s\), the losses per original seed are bounded by \(C'\sum_s(a_s+1)2^{-s}\). Choose \(m_0\) larger than twice this fixed sum. All numbered slots in epoch \(s\) now have mean between \(c 2^s\) and \(C_1 2^s\), for fixed positive constants.

There is a uniform second-moment bound \(\mathbb E X^2\le C_2 4^s\) for a slot length \(X\) in that epoch. Indeed, for a merged length \(l\), the uniform middle-half integer cut is symmetric, has mean \(l/2\), and differs from that mean by at most \(l/4\). Either daughter before losses has conditional second moment at most \(5l^2/16\). At small \(l\), or if cuts discard a bounded endpoint, use an additional absolute constant. For independent corresponding input slots \(X,Y\), writing \(M\) for the larger second moment in the current level,
\[
          \mathbb E(X+Y)^2\le 2M+2C_1^2 4^s .
\]
At an ordinary level the new bound divided by \(4^s\) is at most \((5/8)M/4^s+O(1)\). At a growing level the normalization becomes \(4^{s+1}\), and the corresponding contraction factor is \(1/2\). Induction proves the bound. The same argument handles an optional independent swap of daughter names. Thus each corresponding merged pair has probability at least a fixed positive constant of having length \(\ge c'2^s\), by the second-moment inequality. This argument does not require concentration at one integer or independence between different slots.

## Entropy of the actual cut choices

At an ordinary level in epoch \(s\), the expected conditional logarithm of the number of admissible cuts for each concatenated fragment is \(\Omega(s)\) for large \(s\). Use the chain rule on the entire history, including both independent donor histories. The resulting entropy per seed through epoch \(S-1\) is bounded below by a fixed positive constant times
\[
           \sum_{s<S} a_s 2^{-s} s = \Omega(\log S).
\]
The fixed factors of two from pairwise merging affect only this constant. The inverse hint bound subtracts \(O(1)\) per seed, so the final unmarked sphere types have entropy \(\Omega(2^J\log S)\). One output size \(N\le C_0 2^J\) achieves this lower bound up to \(O(J)\) nats by pigeonhole over the sizes. Here \(J=\sum_{s<S}(a_s+1)=\Theta(2^S/S^2)\), giving \(\log S=\Theta(\log\log J)\). These sizes must tend to infinity; at them the count is \(\exp(\Omega(N\log\log\log N))\). The [all-size growth limit](../sphere-growth-alternatives.md) now gives a superexponential lower bound in its growth-rate sense.

The quantitative rate extends to every sufficiently large target size \(N\). Use depth \(J=\lfloor\frac12\log_2N\rfloor\), including any incomplete final epoch. Its completed epochs still give the above entropy lower bound, since their number is of order \(\log J\). At some \(n\le C_0\sqrt N\) the stock therefore has \(\log S_n/(n+4)\ge c\log\log\log N\). The [recoverable flagged sphere word](two-pillows-for-flagged-sphere-words.md) takes one frozen flag per type and charges \(n+4\) tetrahedra per letter. Use \(\lfloor(N-20)/(n+4)\rfloor\) independently chosen such letters, then fixed filler letters of costs 5 and 6 for the remaining volume. All integers at least 20 admit this filler. The known prefix recovers the data, and forgetting the final flag costs at most \(24N\). This gives the asserted all-size rate.

The remaining geometry is material. One needs to merge all corresponding fragments with total overhead proportional to their number, keep both daughter reservoirs after an arbitrary middle-half cut, and recover the common old donor separation with the stated hint price. The formula for the number of cuts in one isolated edge link does not imply these three simultaneous properties.

## A diverging reduction of the old-join ambiguity suffices

The [simultaneous page construction](simultaneous-book-page-cuts-and-the-old-join.md) prices the geometric splits and exposes a weaker sufficient inverse. Suppose that after undoing the newest split the reader can list the possible old join vectors, with at most
\[
     \prod_i \frac{C(1+l_i)}{f(1+l_i)}
\]
possibilities at an ordinary merger of joined lengths \(l_i\). Here \(1\le f(x)\le x\) is nondecreasing. Multiplying this bound by \(\exp(O(h_j))\) and allowing \(O(\log(2+n))\) further hint bits have no effect. The bound can hold jointly without assigning an independent candidate set to each fragment. At a growing level permit **all** possible old joins, up to \(\prod_i(1+l_i)\). Keep the original linear-in-width geometric hypothesis. These assumptions imply superexponential growth for *any* \(f(x)\to\infty\), however slowly. If \(f(x)\ge x^\epsilon\) for some fixed \(\epsilon>0\), they give the preceding triple-log estimate with the original schedule.

Indeed at a single ordinary merger the uniformly chosen new cuts contribute, in conditional entropy, at least \(\sum_i\log(1+l_i)-O(h_j)\). After recovering the newest split and the lengths, an index among the candidate vectors costs at most the logarithm of their number plus a constant. By the entropy chain rule the remaining gain at the merger is at least \(\sum_i\mathbb E\log f(1+l_i)-O(h_j+\log(2+n))\). A growing merger has no new ranks. Its full inverse charge per seed is \(O(2^{-s}(1+s))\) in epoch \(s\), by the mean length bound, Jensen's inequality for the logarithm, and the fixed factor of two for paired inputs. The sum of these charges converges. The per-merger flag charges are summable as before.

For the general schedule choose a growing sequence of epochs \(s_j\) such that \(\log f(1+2^{s_j/2})\ge j^2\) and \(2^{s_j}\ge j^4\). Use \(\lceil 2^{s_j}/j^2\rceil\) ordinary levels in those epochs and none elsewhere, always retaining one growing level per epoch. The normalized geometric charge and bounded site losses are summable since \(\sum_j j^{-2}<\infty\). Choose the fixed seed length larger than twice the resulting constant loss bound. The same second-moment induction then gives a fixed positive probability that a joined length is at least \(c2^s\), uniformly in the slot. This exceeds \(2^{s/2}\) for all sufficiently large epochs. Each selected epoch therefore adds a positive constant of expected net entropy per seed, up to summable overhead. After arbitrarily many epochs the log-count divided by volume is unbounded. Size pigeonholing and the all-size growth limit apply as above. For \(f(x)=x^\epsilon\) the saving is \(\Omega(s)\) per slot at ordinary levels, as in the original schedule.

For example, a material observation that reduces the old-join candidates in a length-\(l\) list by just a factor of \(\log^* l\) is already sufficient on this sparse schedule, provided it has the stated total geometric cost. The present native mark records selected page locations, but repeated uses can leave multiple generations among those locations. No diverging reduction for the whole hierarchy follows from the single-round mark count.
