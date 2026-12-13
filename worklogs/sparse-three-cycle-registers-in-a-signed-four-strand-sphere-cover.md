# A signed four-strand link with many sphere covers and identity capped return

There is a pure four-strand braid \(\gamma\), independent of the parameters, with the following property. Let \(k\) be a sufficiently large odd integer and \(n\) an odd multiple of 31 with \(n>4(31k+7)\). The link \(\widehat{\gamma^{n/31}}\) has at least
\[
 \exp\{k\log k-O(k\sqrt{\log k})\}
\]
inequivalent branched covers of degree \(3n\) with total space \(S^3\) and full symmetric monodromy. The four sheet permutations agree across the family except at one meridian. Relative to the identity matching of its left and right banks, that meridian changes on exactly \(3k\) bank positions inside one interval of length \(31k\). The bank permutation has \(k\) three-cycles and \(n-3k\) fixed points. The lifted open book has identity monodromy after its page boundary circles are filled. One may keep the same asymptotic count at one common page genus \(g=(1/2-o(1))k\).

## The matching

Choose \(D\subset\mathbb Z/k\) without a nonconstant three-term progression and with \(|D|\ge k\exp(-C\sqrt{\log k})\). For example embed a Behrend set from \([1,\lfloor k/4\rfloor]\). In the cyclic bipartite graph on two banks of size \(k\), allow the edge \(i\to j\) if \(j-i\in D\). Its adjacency matrix divided by \(|D|\) is doubly stochastic. The van der Waerden permanent bound supplies at least \(k!(|D|/k)^k\) perfect matchings \(\sigma\). [Progression-free set bound](https://arxiv.org/abs/0801.4310)

In the two \(n\)-banks of the four-strand clock use positions \(A_i=31i,\ B_i=31i+7,\ C_i=31i+2\), \(0\le i<k\). The permutation \(\pi\) of bank positions has cycles
\[
 (A_i,\ B_{\sigma(i)},\ C_i)
\]
and fixes every other position. Its outside meridian \(X\) pairs \(L_x\) with \(R_{\pi(x)}\). The difference set common to all inputs is
\[
 S=\{0,-2\}\ \cup\
 \{31a+7,-31a-5: |a|<k,\ a\bmod k\in D\}\pmod n.
\]
The four residues \(0,-2,7,-5\) are progression-free modulo 31. Thus a three-term progression in \(S\) lies in one residue. Its representatives lie in \([-(31k+7),31k+7]\), so its progression equation holds over the integers. In either varying residue the corresponding three parameters \(a\) are equal modulo \(k\) by the choice of \(D\). Each such class has at most two representatives in \(1-k,\ldots,k-1\), ruling out a nonconstant integer progression. This proves the required induced-matching condition on \(S\).

The clock has central positions \(L_x=2x,\ R_y=2y+1\), a central cycle \(C\) adding one, the partial reflection \(A_0\) with difference in \(S\), private leaves attached to the \(L_x\) by \(Z\), and fourth meridian \(H=A_0 C\). Each matching gives the ordered tuple \((Z,X,A_0,H)\). A simultaneous relabelling commutes with \(C\), hence acts by a translation \(h\) on its central support. The ends of an \(A_0\)-edge sum to one modulo \(2n\), so \(2h=0\bmod 2n\). The private leaves distinguish parity. Since \(n\) is odd, \(h=0\), and the private leaves are then fixed as well. Distinct \(\sigma\) therefore give inequivalent covers over the specified target. The single-block monodromy classification gives \(S_{3n}\). [Clock and branch permutations](induced-matchings-in-a-five-strand-sphere-cover-clock.md) · [Single-block classification](full-symmetric-monodromy-in-four-strand-sphere-covers.md)

## Opposite signs at consecutive clock readings

Write \(T(I)\) for the boundary full twist about a consecutive interval of branch values. Take the usual gate \(W=T(Z,X,A_0)^6 T(X,A_0)^{-4}\), the clock \(\Phi=T(A_0,H)\), and the 31-step word
\[
  \gamma=\prod_{r=0}^{30} W^{\epsilon_r}\Phi^2,\qquad
  \epsilon_{20}=-1,\quad \epsilon_r=1\quad(r\ne20).
\]
The product is read in chronological order. At phase \(s\) the induced matching tests \(x+y=2s\bmod n\). The gate fixes the current tuple, lifts to a right twist on each active band, and lifts trivially on its inactive disk components once ramification marks are forgotten. Its inverse lifts to the corresponding left twists and preserves the same tuple. The final clock motion has boundary-relative trivial lift on the unmarked clock disks. The slit to \(X\) is fixed throughout the clock motion. Each active twist curve crosses the co-core of its own band once and misses every other co-core, so cutting along the other bands gives a return arc in the initial disk. In chronological order this is one signed Hopf stabilization on every band. Either sign preserves the underlying closed three-manifold, starting from the disk open book of \(S^3\). The time meridian still lifts to the time meridian at each binding. [Lift and slit calculation](induced-matchings-in-a-five-strand-sphere-cover-clock.md) · [Signed stabilization](https://msp.org/agt/2014/14-5/agt-v14-n5-p14-s.pdf#page=23)

The two potentially long pairs of cycle \(i\) have endpoint sums \(A_i+B_{\sigma(i)}\) and \(C_i+B_{\sigma(i)}\), differing by two. Their phases are \(s,s+1\), with residues \(19,20\bmod31\), in that order without wrap. This equality pairs entire batches, including collisions of phases for different \(i\). The third band \(C_i\to A_i\) and all baseline bands have local returns.

To see what capping does, use the cyclic order \(L_x,R_x,L_{x+1},R_{x+1}\) of band feet, ignoring the calibration detours which contain no such feet. Each twist curve is its band core closed by a proper arc in the initial disk. The core's isotopy class is determined by its two feet since the disk has no remaining marked interior points. An adjacent pair of feet creates a local boundary circle. Filling that circle identifies the result with the old surface relative to the rest of its ribbon chart. First undo the adjacent baseline bands this way. Now the short band from \(L_{C_i}\) to \(R_{A_i}\) has adjacent feet, since the only intermediate pair was the baseline at \(A_i+1\). Its local twist likewise dies on filling.

At this stage each former three-cycle has just the two long bands. Their feet are adjacent at both ends and ordered oppositely: near the first end they occur as \(L_{A_i},R_{C_i}\), and at the other end as \(L_{B_{\sigma(i)}},R_{B_{\sigma(i)}}\). Thus they are two parallel ribbons obtained by puncturing one band. Their two core curves together with the new rim bound a pair of pants: take parallel copies of a joining arc in the disk and run each back along its own ribbon. All other band feet miss both intervening boundary intervals. Filling the new rim makes their twist curves isotopic. The deletion of the new rims for different \(i\) is simultaneous because they are boundary circles of the doubled bands, independent of the choices of joining arcs. At a first long phase all active long twists commute, as do the corresponding second-phase twists. After the fills the latter batch is exactly the inverse of the former. Thus they cancel in chronological order, giving identity even relative to the boundary of the reduced disk with \(k\) single bands. Capping its remaining circles gives the asserted closed-page identity. [Local paired-ribbon model](a-single-puncture-braid-for-all-matching-band-cancellations.md)

## Genus, entropy and source size

The reduced disk has cyclic list of feet \((a_0,b_0,\ldots,a_{k-1},b_{k-1})\) with involution \(a_i\leftrightarrow b_{\sigma(i)}\). The face permutation “cross a ribbon, then advance one foot” acts by \(t\sigma\) on the \(a\)'s and by \(\sigma^{-1}\) on the \(b\)'s, where \(t(i)=i+1\bmod k\). Writing \(c\) for cycle count gives
\[
 2g=1+k-c(t\sigma)-c(\sigma).
\]
For uniform \(\tau\in S_k\) and \(u=\sqrt{k}\), the elementary cycle enumerator gives \(\mathbb E u^{c(\tau)}=\prod_{j=1}^k(1+(u-1)/j)\le\exp(O(\sqrt{k}\log k))\). Markov bounds the number of permutations with \(c(\sigma)\) or \(c(t\sigma)\) larger than \(A k/\sqrt{\log k}\) by \(2k!\exp(-\tfrac A2 k\sqrt{\log k}+O(\sqrt{k}\log k))\). The admissible family has at least \(k!\exp(-C k\sqrt{\log k})\) members. Choosing \(A>2C\) discards a vanishing fraction. Pigeonholing the remaining genus costs at most a factor \(k\).

In the marked source construction the \(O(n)\) baseline and short returns cross only a bounded number of triangles apiece in a rim collar. The two long returns per cycle have both feet in the same interval of \(O(k)\) slots. A balanced disk mesh joins them in \(O(\log(2+k))\) triangles per return. Signs have the same local mesh cost. The linear-size marked reference page retains the four sheet permutations. This gives \(O(n+k\log(2+k))\) tetrahedra, including its marks. At \(k\sim n\log^*n/\log n\) the log count is \((1-o(1))n\log^*n\) and all variable return costs lie in one sublinear interval. The present mesh still pays \(O(n\log^*n)\) tetrahedra there. A construction retaining this matching at cost \(O(n)\) would transfer the degree-count gain to the sphere count, since a fixed finite palette of subcomplex marks costs only an exponential factor when forgotten. [Marked twist mesh](induced-matchings-in-a-five-strand-sphere-cover-clock.md)

## Two surviving boundary circles at exactly prescribed genus

With \(K=3k\) stations and \(n>4(31^2 k+162)\), every allowed input \(\sigma\) admits a second construction in which the reduced page has exactly two boundary circles and genus \((3k-1)/2\). It has the same signed four-strand target at this \(n\) and the same count in \(k\). No selection by genus is needed.

Order the stations lexicographically as \((i,r)\), \(0\le i<k\), \(0\le r<3\), and write \(T\) for successor in this cyclic order. Define
\[
\theta(i,0)=(\sigma(i),1),\qquad
\theta(i,1)=(i+1\bmod k,2),\qquad
\theta(i,2)=(\sigma^{-1}(i),0).
\]
Both \(\theta\) and \(T\theta\) are single cycles. Starting at role zero, \(\theta^3\) acts on the address by \(\sigma^{-1}t\sigma\), while \((T\theta)^3\) acts by \(t^2\); the latter is transitive for odd \(k\). The two face permutations give the claimed boundary count and genus.

To realize this rotation order and keep the induced-matching test, put \(u_0=0,u_1=1,u_2=5\), and let \(h_{i,r}=31i+u_r\). Use physical coordinates \(A=31h,\ B=31h+7,\ C=31h+2\) for each station. The three-cycle based at station \(v\) is \((A_v,B_{\theta v},C_v)\). All first-level address differences \(h_{\theta v}-h_v\) belong to
\[
 E=\{35,\ 35-31k\}\cup
      \{31a+1,\ -31a-5: |a|<k,\ a\bmod k\in D\}.
\]
The residues \(1,4,-5\) are progression-free modulo 31. The earlier two-representative argument proves \(E\) progression-free as integers. The final jump set is \(\{0,-2\}\cup\{31e+7,-31e-5:e\in E\}\bmod n\). Its four residues again separate the classes, and the specified bound on \(n\) prevents wrap in the progression equation. The symmetry, signs and capping proofs now apply with \(\theta\) in place of the first station permutation. The family has \(9k\) changed bank positions.

Even before reducing the page the bank permutation has a fixed boundary profile. Write \(U(x)=x+1\bmod n\). Besides the \(K\) two-cycles \(C_v\leftrightarrow A_v+1\) of \(U\pi\), each \(B_j\) travels to \(B_{\theta^{-1}j}\) in five steps through \(A_{\theta^{-1}j}+3,\ldots,A_{\theta^{-1}j}+6\). These give one cycle of length \(5K\). From \(A_v\), the permutation jumps to \(B_{\theta v}+1\) and traverses the remaining baseline to \(A_{T\theta v}\). Those positions form the single remaining cycle, of length \(n-7K\). Together with the specified three-cycles and fixed points of \(\pi\), this determines the lengths of both face permutations on the full central ribbon chart.

The [integer replay](verify_signed_three_cycle_clock.py) exhausts the admissible permutations for four small alphabets, testing the modular progressions, support, phase batches, the Euler genus from the full and reduced ribbon permutations, and both complete face-cycle counts of the two-boundary construction.

## What the inverse layer can pay for

In the three-role construction, the middle-role arms connect consecutive macroaddresses at bounded physical distance, except for the one wrap across the localized interval. For the two variable roles there is a particularly cheap set of returns: the arm from macroaddress \(i\) to \(\sigma(i)\) has a reverse arm from \(\sigma(i)\) to \(i\). The two ends of each return land in fixed-size neighborhoods of those macroaddresses. More generally allow any closed sequence of these variable arms using only connectors inside the individual macroaddress neighborhoods, with any number of passages per arm.

On abelianizing, the residual rank in the \(2k\) variable arm coordinates is exactly \(k-c(\sigma)\) if all such closed-walk relations are imposed. Indeed these words are cycles of the graph whose vertices are the \(k\) macroaddresses and whose edges are one forward and one reverse copy of every edge \(i\to\sigma(i)\). The edge incidence map has rank \(k-c(\sigma)\), and closed walks span its entire integral kernel, by a spanning forest in each component. Explicit generators for the kernel are the \(k\) forward-backward pairs and the forward circuit around every orbit of \(\sigma\). They use a total of \(3k\) arm passages. This statement is about the integral cycle space of the restricted routing graph; realising the whole generating set by simultaneous surgery could impose further geometric conditions. Travel between different macroaddress neighborhoods outside the variable arms permits different relations.

Permutations with residual rank at most \(r=o(k)\) are a much smaller stock. Indeed the number at rank \(j\) is the coefficient of \(z^j\) in \(\prod_{a=1}^{k-1}(1+az)\), at most \(\binom{k}{2}^j/j!\). This follows by inserting a letter either as its own cycle or after an older letter. Thus a subfamily with \(r=o(k)\) has log count \(o(k\log k)\). The near-full-entropy stock has rank \(k-o(k)\) outside a vanishing fraction by the preceding cycle enumerator.

There is also a quantitative limit that allows inter-neighborhood travel and older arms. Fix an initially known graph of bounded local degree with \(O(n)\) named sites and a bounded number of arm ports per site. Suppose each unknown arm can be traced from one known port to its other port along the graph and previously revealed arms, with at most \(\Delta=O(1)\) possible directions per step. Allow \(s\) seed arms whose endpoints are supplied outright. For \(O(k)\) active named ports the number of matchings admitting such traces of total length \(L\) is at most
\[
 \exp(O(k+L+s\log n)).
\]
For the encoding, specify the seeds and index the other instruction strings by their starting ports in the fixed station order. One flag per active port selects the starts, and a stop symbol separates walks. Lanes at a site have their fixed local port numbers, including slots for arms whose partners are still unknown. In decoding, start all walks; a walk blocks exactly when it would traverse an unknown partner. Whenever it reaches its stop, the discovered endpoint reveals that arm in both directions. For valid data some walk always finishes, by induction on the existence of a witnessing earlier-arm order. The order itself costs zero bits. For an initially chosen marked planar chart with \(\exp(O(n))\) possible descriptions and \(O(n)\) cells, include its description as well. This argument requires an explicitly navigable bounded-degree chart and traces through previously determined arms. A coupled system of simultaneous surgery curves need not provide such traces.

Consequently, when \(n\) is polynomial in \(k\) and \(n=o(k\log k)\), the inverse layer together with \(o(k)\) arbitrary seeds and \(o(k\log k)\) bounded-degree trace length cannot recover the full entropy stock. This distinguishes two concrete savings an alternative surgery could use: simultaneous relations beyond such earlier-arm traces, or a volume estimate that charges less than their expanded total length.

## The two rim orders and the exact spatial matching cost

Put \(x_i=(i,1),\ z_i=(i,0),\ y_i=(\sigma(i),2)\). The first rim runs through consecutive triples \((y_i,z_i,x_{\sigma(i)})\) with \(\sigma(i)\) increasing by one. The second runs through \((z_i,y_i,x_i)\) with \(i\) increasing by two. This follows by applying \(\theta\) and \(T\theta\) directly. Both rims thus give fixed orders to the \(x_i\) alone, while the adjacent \(y_i,z_i\) pair carries the permutation between the two resulting bank lists.

Let \(b(\sigma)\) be the minimum size of a triangulated ball containing \(k\) disjoint proper edge paths between two marked disjoint disks on its boundary, with the terminals in order along a marked arc in each disk and pairing \(i\mapsto\sigma(i)\). Knotting is allowed. Include the terminal charts in the size. Let \(v(\sigma)\) be the minimum size of a triangulated sphere containing the full abstract **marked reference surface** of the two-boundary construction: its initial disk with its rooted oriented rim and fixed clock chart, and all its oriented bands with their incidence in the prescribed slots. Use finite subcomplex marks, allowing a bounded subdivision. For these data
\[
                        v(\sigma)\asymp n+b(\sigma).
\]
This equivalence concerns an embedded reference surface. Requiring the specific signed open book and its branched projection would be extra data on the upper-bound direction.

For the extraction take the first long band in each role-zero cycle, running from \(L_{A_{(i,0)}}\) to \(R_{B_{(\sigma(i),1)}}\). Their two lists of feet have the natural address orders on the reference disk rim. Trim these ribbons to core arcs outside a small regular neighborhood of the disk. That neighborhood is a ball and its complement in \(S^3\) is a ball by PL Schoenflies. A derived neighborhood and the middle tracks in the disjoint ribbons have total size \(O(v(\sigma))\): each tetrahedron contributes a bounded number of subdivided cells. Rooting the disk rim fixes a gap before both lists. On the boundary of its neighborhood take two parallels of the rim opened at this gap, one on the upper disk and one on the lower disk. Narrow strip neighborhoods of these open arcs are disjoint bank disks. In a boundary collar move each departure terminal to the upper parallel and each arrival terminal to the lower parallel at its own rim coordinate. The terminal leads occupy disjoint meridional strips. This costs a bounded number of cells per rim slot, including when the two types alternate. The complementary ball now contains the ordered \(\sigma\)-tangle. The extraction only needs the rooted disk, the two recognizable lists and these selected ribbons. Any additional page or open-book marks may be kept.

Conversely, construct an ordered tangle for the entire bank permutation \(\pi\) with \(O(n+b(\sigma))\) cells. The first long pairs and their reversed second long pairs in each of the three station roles amount to two copies each of the \(\sigma,\sigma^{-1}\), and cyclic-shift tangles. All third pairs and baseline pairs preserve the associated list orders. A reversed copy of the supplied ball realizes \(\sigma^{-1}\) by exchanging its banks. A cyclic shift is supplied by two increasing lists, one a singleton. To implement all these classes, place the constant number of tangle balls in separate parallel channels between the input and output banks. In the collar to those channels use one transverse slab per physical slot. In each slab deliver its single terminal to its assigned channel by a short path; these paths are disjoint and each crosses only a bounded number of channel levels. On the channel ends the assigned subsequences have their original increasing orders. Marked disk prisms identify each with its tangle bank. This uses \(O(n)\) interface cells, including empty slots. The procedure handles interleaved roles at both ends.

At the boundary of the resulting ball apply the two-parallel collar in reverse to put the feet into the full prescribed cyclic order. In the other ball of a sphere install the reference disk with that rim, adding the fixed \(O(n)\)-cell clock chart by coning on its two sides. Thicken the proper strands to disjoint ribbons outside this disk, using regular-neighborhood cells along each strand and choosing the orientable attachment at its feet. One local half turn if needed costs bounded size per strand. This gives the marked surface of the required size; its disk and bands already require \(\Omega(n)\) incidences. The same extraction and direct ribbon embedding apply to the first, single-layer construction by omitting the two extra roles. [Ordered tangle and sphere-extension conventions](hamiltonian-dipole-surfaces-as-boundaries-of-theta-neighbourhoods.md)
