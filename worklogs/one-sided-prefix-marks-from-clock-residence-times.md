# One-sided prefix marks from the time a clock site stays live

A single ordered bank of the [fixed-width clock](one-eligible-alignment-per-edge-with-a-fixed-live-clock-prefix.md) carries at least \(T\log(w/b)\) nats of different records when one retains only the birth block of each site, in blocks of \(b\) successive writes. Those blocks can be inscribed in an actual flagged sphere with \(O(T[1+\log(1+w/b)])\) additional tetrahedra, independent of the duration of the run relative to the width. A long-lived site may cross very many blocks. The bound prices their total residence time and needs no reset, cutoff, probabilistic assumption or second bank.

## An exit clock already present in the final site order

Start the two banks with exactly \(W=w+1\) blank sites each. Number the \(T\) writes starting at one, with \(1\le b\le w\le T\). Use the first \(w\) common gap ordinals, as in the fixed-width operation. On the left the entry at index zero never changes. At each write the former last live entry leaves the first \(W\) sites, and is prepended to the frozen suffix. Thus in the final row the suffix, read forwards, gives the consecutive emission times \(T,T-1,\ldots,1\), including the times when blanks were emitted. Assign each of the first \(W\) positions the terminal time \(T\). Each final position now has a known time, requiring no labels.

Let \(s\) be the birth time of a true site and \(e_s\) the time assigned to its final position. The site was in the live prefix after every write \(a\) with \(s\le a<e_s\). Interchanging the two sums gives
\[
             \sum_s(e_s-s)\le WT.
\]
No bound on the individual delays was used. Put \(c(a)=\lfloor(a-1)/b\rfloor\). For the real site at terminal time \(e_s\) write the nonnegative integer \(d_s=c(e_s)-c(s)\). Its mean is at most \(1+W/b\).

Choose a power of two \(A=2^{\lceil\log_2(1+W/b)\rceil}\). Encode \(d_s\) by its quotient on division by \(A\) in unary with a terminator and its remainder in exactly \(\log_2 A\) bits. The sum of all unary quotients is at most \(T\), so the total number of bits for the true endpoints is at most
\[
            T\big(2+\lceil\log_2(1+W/b)\rceil\big).
\]
The reader subtracts the decoded value from its own \(c(e_s)\). One bit per bank position can identify the blanks. The row length and the integers \(b,w,T\) have self-delimiting headers of logarithmic size, even if they vary across the stock. Reading a single stream in terminal order suffices.

For a given output of birth blocks, including the blank positions, it suffices to choose the order of the births in each block to determine the whole original clock history. Assign the corresponding times to the final left sites and remove them newest first. At each removal the index of the removed site is the actual insertion rank. There is no rotation to undo on this shore. If the block lengths are \(b_j\le b\), the number of histories giving this same record is at most \(\prod_j b_j!\le b^T\). There are \(w^T\) histories, so the log count of records is at least \(T\log(w/b)\). This inverse uses named chronological blocks, and charges the complete inscription of their names through the delay code.

The resulting binary string can be installed beside the cut sphere as a [flagged sphere word](one-final-socket-directory-for-a-forest-of-balls.md#a-reversible-terminal-construction). Use that sphere as the first letter and put the bit string after it. Equivalently the string itself specifies the entire numbered list of terminal sites and birth blocks from its header. If the physical bank is required, use the retained ordered cap bank with the same indexing; take its parameter sites in terminal order and charge its linear-size finite roles in the sphere word. Blanks can be inserted as extra marked positions in that list, or distinguished by the stored mask. The terminal matching restricted to true sites is a member of the fixed-knot matching stock. The list and its indexing can also be attached to a sphere carrying just the ordered true sites, with the extra blank positions supplied only in the inverse. The one flag costs at most \(24N\) possible readings at size \(N\). The construction produces ordinary spheres with a readout. Attaching the string is a numerical inscription; it does not construct new strands between matched ends.


## Putting each prefix beside its own cut scar

The individual fields can also be read at their physical bank stations. In the linear-sized capped bank prepare a private tetrahedral ball beside each real station, with its four boundary corners ordered. For example, take one incident tetrahedron flag per station and use disjoint small interior copies in the corresponding flag tetrahedra of a derived subdivision. Join the designated bank incidence to its copy by a marked short segment inside that flag chart. Refining a bounded template once in each incident parameter flag preserves the original rim and costs a bounded multiple of the starting mesh. The marked segments and oriented mouths determine the site-to-chamber correspondence without any site numbers.

At a chamber, pack its prefix bits into base-four digits, padding a final odd bit by zero. The unary terminator and known remainder width distinguish padding. Subdivide the chamber tetrahedron stellarly once, creating four ordered children. For each digit select the child opposite that numbered old corner and subdivide it stellarly; use the new centre in that corner position for the next ordered child. This leaves the four boundary faces and their gluing maps intact. A field of \(l\) bits adds **exactly** \(3(1+\lceil l/2\rceil)\) tetrahedra in this chamber. If the fields use \(B\) bits altogether, the amount beyond the prepared bank is at most \(3B/2+9T/2\). The same operation on one extra chamber can hold the translate index.

Starting with the four ordered boundary corners, the first interior centre is the unique interior vertex joined by edges to all four. Every later centre lies in one child missing an original corner and has no edge back to that corner. Of the four children just one is further subdivided whenever there are digits left. Repeating the test within that child reads the digits in order. Thus the interiors carry no marks. In a dense original bank of size \(O(T)\), even if the decoder needs finite role marks on all the old charts and their mouths, only \(O(T)\) flag incidences in the finished triangulation need any role at all. At output size \(V\) there are at most \(\exp(O(T\log(2+V/T)))\) such decorations, by choosing those incidences and their finite roles. At \(V=O(T\log^*T)\) this loss has logarithm \(o(T\log^*T)\). The [native chamber verifier](verify_prefix_marks_in_private_tetrahedra.py) recovers all 341 digit sequences through length four from the induced ball face tables and their ordered boundaries, and recognizes a sphere carrying an 81-digit chamber.

## A list for every original fixed-knot matching

The same marks give a worst-case list for **every** permutation of the original \(T\) contacts. Set \(w=T\). Run \(T\) writes on the \(T+1\) blanks of each bank. There are precisely \(T^T\) different ordered partially matched records by the live-prefix inverse. Erase all blanks from both shores. One ordinary matching can extend to at most \(\binom{2T+1}{T}^2\) of these records: choose the occupied positions on each shore and the given permutation then determines every edge. Consequently the resulting catalogue \(C\subseteq S_T\) satisfies \(|C|\ge T!\exp(-O(T))\). Fix one producing history for each member. Every one of these permutations may be used in the [original knot-cover construction](positive-genus-sphere-covers-of-one-fixed-hyperbolic-knot.md#counting-the-discrete-choices).

Fix a list of at most \(\lceil(T!/|C|)(1+\log(T!))\rceil\) left translates of \(C\) covering \(S_T\). Such a list exists: independent uniform translates leave an expected number at most \(T!\exp(-m|C|/T!)<1\) uncovered. The catalogue and the translate list may be determined by finite enumeration at each width; their running time is not a tetrahedron cost. For an original matching use the first translate that contains it. Append its index, using \(O(T)\) bits, and the one-sided birth-block inscription for the chosen catalogue member.

Given the output, enumerate the at most \(\prod_j b_j!\) chronological refinements of the left blocks. Each valid refinement gives all ranks, hence the full right bank and the corresponding ordinary matching after erasure. Apply the stored translate. The list contains the original input, for every matching, and its size is at most \(\prod_j b_j!\). This costs \(O(T[1+\log(1+T/b)])\) extra tetrahedra, on top of the capped sphere and the bank indexing. In particular for \(b=\max(1,\lfloor T/e^{\log^*T}\rfloor)\) the reduction in worst-case ambiguity is at least
\[
   \log(T!)-\log\!\left(\prod_j b_j!\right)
        \ \ge\ T\log(T/b)-T\ \ge\ T\log^*T-T
\]
at \(O(T\log^*T)\) additional tetrahedra. The translate corrects the numerical catalogue assignment. A geometric prediction made on the original unpermuted contact sites would have to specify how it relates to the chosen clock representation.

## The scale of the remaining geometric saving

For instance take \(w=\lfloor\sqrt T\rfloor\), \(L=\log^*T\), and \(b=\max(1,\lfloor w/e^L\rfloor)\). The left marks retain at least \(TL\) nats for all sufficiently large \(T\), with \(O(TL)\) extra tetrahedra. The raw record count thus has the desired iterated logarithm; the present archive spends that same factor in volume.

There is a quantitatively weaker physical request than installing every true block. Suppose a sphere of \(O(T)\) tetrahedra already supplies, for each real left station, an integer prediction \(p_s\) for its chronological block, and that the mean absolute error is at most \(D\). Include at most \(O(T)\) bits for any roles, roots and the blank mask. On each site apply the same code to the signed residual \(c(s)-p_s\), with one sign bit and a power-of-two divisor at least \(1+D\) and less than \(2(1+D)\). This adds at most \(T[\log_2(1+D)+O(1)]\) bits and hence that order of tetrahedra. A bound \(\log(1+D)=o(\log(w/b))\) uniform on a fraction \(\exp(-O(T))\) of all histories is sufficient for a divergent sphere-count rate. At the iterated-log parameters a bounded mean block error suffices for the whole \(\Omega(T\log^*T)\) count at size \(O(T)\). Error may concentrate on arbitrarily wrong stations. In fact the same proof permits different predicted error scales per publicly known group, summing the corresponding code lengths. A physical bank predictor at the stated accuracy is the additional input to this last implication.


For a lower bound the correction need never be attached to the sphere. For any one predicted vector, the same prefix fields enumerate all possible true block vectors within the stated total error, with at most \([C(1+D)]^T\) completions for an absolute \(C\). Each block vector accounts for at most \(\prod_j b_j!\le b^T\) histories. Thus if the predictions are read from actual size-\(O(T)\) spheres on a fraction \(f\ge\exp(-O(T))\) of the histories, including at most \(O(T)\) bits of roles, then
\[
      \log\sum_{v\le C'T}S_v
          \ \ge\ T\log\frac{w}{b(1+D)}-O(T).
\]
This gives a simpler target in units of **writes**. Take \(b=1\). The known exit-time predictor has mean absolute error at most \(w+1\). An \(O(T)\)-tetrahedron predictor with mean error at most \(w/F(T)\), for *any* \(F(T)\to\infty\) with \(F(T)\le w\), gives \(T\log F(T)-O(T)\) in the log sphere count. Taking \(F(T)=\exp(c\log^*T)\) for a fixed \(c>0\) gives the iterated-log margin. No site has to receive an exactly correct date. A mean bound over a uniform input and a uniform site suffices if all the inputs have the stated size bound: Markov gives half the histories with at most twice that error, changing the logarithmic estimate by \(O(T)\). The estimate applies at the clock's actual numbered stations; both bank indexing and any auxiliary geometric prediction must be paid for.

The [verifier](verify_clock_residence_prefix_marks.py) reads only the terminal positions, the blank mask and the concatenated quotient/remainder fields. It checks the residence identity, the prescribed length bound, complete block readout and fibre counts on exhaustive runs. It also tests long runs with highly unequal delays. At four and five contacts, it builds translate covers and checks the original permutation in the returned list in all 24 and all 120 cases respectively.

## Logarithmic accuracy without confidence labels

Take \(b=1\). Let the sphere predict an integer date \(p_s\) at the actual final left position of every true site. The subscript denotes its birth in the proof. The reader sees the prediction at a bank position and does not know that birth. Allow predictions outside the date range and repeated predictions. Define the accuracy in bits by

\[
 g_s=\max\!\left\{0,\left\lfloor\log_2\frac{w}{1+|s-p_s|}\right\rfloor\right\},\qquad
 A=\frac1T\sum_{s=1}^T g_s .
\]

Any \(A\to\infty\) on an \(e^{-O(T)}\) fraction of the histories suffices at geometric size \(O(T)\). This condition permits arbitrarily wrong predictions on the majority of the bank. It needs no confidence labels at the stations.

To bound the fibre, first supply the blank mask and a second mask specifying which nonblank final positions have \(g_s\ge1\). They cost \(O(T)\) bits since \(w\le T\). Read the selected positions in their numerical terminal order. At each one transmit \(g=g_s\) in a self-delimiting positive-integer code of \(2\lfloor\log_2 g\rfloor+1\) bits: write \(\lfloor\log_2 g\rfloor\) zeroes followed by the usual binary representation of \(g\). Its signed residual is an integer in \([-R,R]\) with \(R=\lfloor w/2^g\rfloor-1\). Indeed \(2^g(1+|s-p_s|)\le w\). Encode its ordinal in this interval using \(\lceil\log_2(2R+1)\rceil\le\log_2 w-g+2\) bits, using zero bits for a singleton. Thus every selected position has an exact date. Codes producing duplicate dates or dates outside \(1,\ldots,T\) are invalid. Equal predictions at different positions cause no problem.

The remaining dates are now known as a set. For each in descending order supply the actual insertion rank, in a field of \(\lceil\log_2 w\rceil\) bits. Going backwards, delete the prescribed surviving site at a dated birth and delete the site at the supplied current rank at every other birth. Track the terminal positions after each deletion. A dated site already removed, a dated site outside the eligible ranks, or removal of a blank makes the code invalid. The true code passes all these checks. The two masks determine the number of residual fields, each residual length follows its positive-integer header, and the number of final rank fields follows from the masks. The descriptors for a fixed bank and predictor are consequently prefix-free. Unselected sites, however far their predictions miss, have no residual field.

The full description given that sphere has length in bits at most

\[
 T\log_2 w-\sum_s g_s
       +2\sum_s\log_2(1+g_s)+O(T)
 \ \le\ T\big[\log_2 w-A+2\log_2(1+A)+O(1)\big].
\]

On a family with mean accuracy at least \(a\to\infty\), the saving is at least \(T[a-2\log_2(1+a)-O(1)]\) bits, since \(x-2\log_2(1+x)\) increases for all sufficiently large \(x\). Finite simplex roles and a rooted bank may be included in the \(O(T)\) term. Subtracting this description from the full stock of \(T\log_2 w\) bits and charging for the chosen fraction gives the sphere count. For instance, exact predictions on a proportion \(\rho\) give \(A\ge\rho\lfloor\log_2 w\rfloor\), irrespective of all other errors and without telling the reader which predictions were exact.

An average over random histories suffices as well if every history has the required sphere size. If \(\mathbb E A=a>0\), then \(0\le A\le\log_2 w\) implies \(\Pr[A\ge a/2]\ge a/(2\log_2 w)\). Passing to these histories costs only \(\log_2(2\log_2 w/a)\) bits in total. The geometric requirement in this version is a material predictor with unbounded average truncated logarithmic accuracy at the actual numbered stations.


The cumulative estimates above transfer to any prescribed larger size with a polynomial loss. For each sphere of size \(v\le C'T\), fix a flag and form a [two-letter flagged sphere word](two-pillows-for-flagged-sphere-words.md) with a fixed filler of size \(N-v-8\). Such fillers exist at every size at least seven: the boundary of a four-simplex has size five, a two-tetrahedron face pillow adds two and a stellar tetrahedron subdivision adds three. The two-letter inverse recovers the first input. Thus for \(N\ge\lceil C'T\rceil+15\), the log exact-size count loses at most \(\log(24N)\) relative to the log cumulative count. An iterated-log forecast estimate at linear volume for every sufficiently large \(T\) would therefore give the exact-size lower bound at every sufficiently large \(N\).
