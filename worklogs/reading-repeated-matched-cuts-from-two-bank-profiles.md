# Mark many successive common cuts in a pair of ordered bank trees

There is a full inverse for a growing number of actual cuts with bounded *mean additional inscription* per cut. The two current output balls together supply the list of possible cut addresses. For \(B\) prepared addresses per row, one can run \(\lfloor\sqrt B\rfloor\) successive levels, make \(P\) independent proposals in total, and keep at least \(B^P 2^{-O(P)}\) different histories with \(O(P)\) tetrahedra of surgery and inscription beyond the starting charts and their final closure. The starting charts still require \(\Theta(B)\) tetrahedra per row.

### What one pair of outputs tells the inverse

Give each row one ordered bank tree with \(B\ge2\) bottom parents. Use a root with \(B\) children, each a bottom parent with two bare leaves of rail length two. This is the depth-two [matched-cut construction](keeping-one-bottom-seam-when-two-cut-paths-are-fused.md). The two arities can differ since its facet pairing only uses agreement of the selected address. The oriented outer terminal reads the order. A pristine parent has two children. To mark coordinate \(u\) which is pristine in both donors, cut the first leaf of their \(u\)-th parent after its first edge, cross-glue the suffixes, and retain the new bare seam in each output. Exactly four tetrahedra are added across the pair. The \(u\)-th parent in each output now has three leaves of lengths \(1,1,2\). Each other parent is carried whole to one side or the other. Each row therefore carries a subset \(A\subseteq[B]\) readable by its child counts.

If the two donor subsets are \(A,D\), a successful operation produces output subsets whose **intersection is exactly**
\[
                         (A\cap D)\ \cup\ \{u\}.
\]
Indeed the exchange preserves the unordered pair of bits at every other coordinate. Given the two output flags, their orientation and the ordinal of \(u\) in that intersection, the two new seams are determined. At \(u\) they lie between the two one-edge banks. The crossed-disk inverse returns both complete donor tables. If a proposal is rejected, both tables are left intact. One bit records that case. Later inverses restore the old tables, so the rule applies at every depth.

### Bound the inscriptions for an entire run

Set \(a=\lfloor\sqrt B\rfloor\), \(K=2^a\), and initialize \(K\) rows. At level \(h=0,\ldots,a-1\), pair row addresses differing in bit \(h\), with all other bits equal. Each pair proposes an independent uniform \(u\in[B]\), accepts if both parents are pristine, and swaps the two output row numbers with an independent fair bit, also on rejection. The pairings and time order are public. The two input rows to any meeting depend on disjoint initial subtrees and disjoint past randomness. Other rows at that level may be dependent. There are \(P=Ka/2\) meetings.

For each particular coordinate \(x\), the occupation probability in every row after \(h\) levels is the same \(p_h\). The fair swap, conservation across the pair away from an accepted proposal at \(x\), and independence of that meeting's inputs give
\[
       p_0=0,\qquad p_{h+1}=p_h+(1-p_h)^2/B,\qquad p_h\le h/B .
\]
In particular the expected number of old coordinates marked in both donors at a meeting is \(Bp_h^2\le1\). The sum of the address-index lengths over accepted meetings has expectation \(O(P)\). At a success its index needs at most \(\lceil\log_2(1+|A\cap D|)\rceil\) bits. At a rejection it needs none. Dropping the success indicator gives the bound by Jensen's inequality. The probability of rejection is at most \(2p_h\), so the expected number of rejected proposals times \(\log_2 B\) is also \(O(P)\).

Add the two charges, then keep the half of the random schedules below twice their total mean, allowing equality. Some single vector of the fair swap bits retains at least half the proposal arrays at this cutoff. Fix it, or physically write its \(P\) bits. At most \(B^{\#\text{rejections}}=2^{O(P)}\) of the retained proposal arrays give any one history of actual decisions. This bound holds for each fixed history because its rejection positions are known. We have thus kept at least \(B^P2^{-O(P)}\) actual histories on which *both* the inscription size and the four-tetrahedron additions are \(O(P)\) in total.

The [terminal sphere word](one-final-socket-directory-for-a-forest-of-balls.md) physically stores the final oriented and numbered rows and the reverse-order bit string. At each inverse step the two current tables determine the successful index field width. The flag, order and swap data cost \(O(P+K\log(2+KB+P))\) tetrahedra besides the ordinary linear-cost caps and row roles. Here \(K\log(2+KB+P)=O(P)\) as \(B\) grows. The resulting closed spheres use \(O(KB+P)\) tetrahedra in total. Their flagged output recovers every accepted numerical address in the retained histories. Size pigeonholing and forgetting the last flag lose at most a polynomial in this volume.

This construction buys many registrations after a shared preparation within each row. At \(a=\lfloor\sqrt B\rfloor\), the recovered \(P\log B-O(P)\) bits are \(o(KB)\). The preparation is a real cost. The next [construction using only the older marks as sites](anonymous-sister-edges-read-growing-lists-without-initial-stocks.md) removes it at the level of the ordered lists and isolates the additional incidence required of a sphere.

The [profile verifier](verify_growing_bank_markings.py) checks the common-mark identity and the exact single-site occupation recurrence through four rounds for each width from two through five.
