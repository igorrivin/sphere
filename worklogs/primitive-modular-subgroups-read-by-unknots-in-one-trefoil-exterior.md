# Primitive modular subgroups read by unknots in one trefoil exterior

Fix a right-handed trefoil \(T\). In the quotient of its group by the centre, write

\[
 \operatorname{PSL}_2(\mathbb Z)=\langle s,v\mid s^2=v^3=1\rangle,
 \qquad L=sv,\qquad R=sv^{-1}.
\]

For \(d\ge3\) count the distinct primitive hyperbolic cyclic subgroup classes with a representative of the form

\[
                 W=L R^{a_1} L R^{a_2}\cdots L R^{a_d},
             \qquad 1\le a_i\le A .
\]

Identify conjugate subgroups and the outer automorphisms of the modular group. Count a class only when there is a triangulated \(S^3\) of size at most \(t\) carrying the trefoil and **one unknot** \(J\) disjoint from it as edge subcomplexes, such that \(J\)'s actual free homotopy class in the trefoil exterior generates that subgroup in the central quotient. Call the count \(M_d(t,A)\). The integer \(d\) counts the runs of \(R\). There are \(2d\) alternating runs in the positive \(L,R\) word.

For an absolute constant \(C\) and **every** function \(f(d)\to\infty\),

\[
 \limsup_n S_n^{1/n}=\infty
 \quad\Longleftrightarrow\quad
 \lim_{d\to\infty} M_d(Cd,\lfloor f(d)\rfloor)^{1/d}=\infty .
\]

For fixed \(A\) the unconditional bound is \(M_d(t,A)\le A^d\) at every volume. Here the slowly growing range bounds *individual* exponents in an intrinsically ordered period. The construction prices an unknotted representative of the class. A canonical periodic geodesic lift on the Lorenz template has a separate embedding type and would require its own volume estimate.

## Reading arbitrary tangle blocks against two bridge meridians

Use the usual two-bridge diagram of the right-handed trefoil. Its two generating bridge meridians \(a,b\) have presentation \(\langle a,b\mid aba=bab\rangle\). Choose their accesses from the bridge sphere in the usual Wirtinger basing. With \(s=aba\), \(v=ab\) modulo the centre \((ab)^3\), the identities are \(a=v^{-1}s\) and \(b=s v^2\) in the quotient. Equivalently one can choose the order-three generator and common conjugation so the two **oppositely oriented** bridge meridians project to \(L\) and \(R\). Explicitly, conjugating \(a\) and \(b^{-1}\) simultaneously by \(s\) gives \(s v^{-1},s v\), respectively; exchange \(v,v^{-1}\) if necessary. These are the standard two positive parabolics. [Trefoil group and the modular quotient](https://arxiv.org/abs/2211.05957) · [Free-product normal forms and positive modular words](one-free-group-word-on-a-two-component-unlink.md#the-matching-in-one-periodic-continued-fraction)

Take \(h\) supplied two-bank tangles on \(k\) strands, of sizes \(t_1,\ldots,t_h\), with arbitrary internal knotting. Set \(d=hk+r+2\), \(0\le r<k\), and allow one identity block of length \(r\). Form a numerical sequence starting with \(1,2\). In each full block write the ranks of the partners in chronological input order plus two, so its digits run once each through \(3,\ldots,k+2\). In the partial block append \(3,\ldots,r+2\). We realize these as the exponents of the word above in \(O(d+\sum t_b)\) tetrahedra, with absolute constants.

Take disjoint balls at the two chosen trefoil bridges, cutting one unknotted properly embedded arc in each. Keep a ball for the routing geometry between their near banks, disjoint from the trefoil. These three regions and their connections can be chosen in a neighbourhood of the original two Wirtinger accesses. The part of the trefoil outside the two bridge balls stays in a fixed chart. The basing within the intervening ball is unique up to homotopy, since it is disjoint from the trefoil and simply connected.

At the first bridge take \(d\) disjoint small transverse meridian disks, one at each of \(d\) ordered sites along a straight axial interval. At the second bridge one needs, in each block of width \(k\), \(k\) disjoint rim circles with winding numbers \(3,\ldots,k+2\) about the same arc. Use the [sorted linear register with private bank access](a-single-linking-functional-for-the-star-rails.md#a-direct-on-log-n-sphere-baseline-for-every-scalar-vector) of size \(O(k)\) with maximum \(k+2\). It consists of nested circles in a meridional section and a \((k+2,1)\) torus unknot linking the circles by the desired numbers. Their spanning disks can be pushed to successive depths on the side opposite their front accesses, making them mutually disjoint while keeping their boundary collars. [Disk and framing construction](permutation-ports-in-one-alexander-polynomial.md#installing-the-satellite-knots-with-their-preferred-framings)

Convert each register axis to a **proper arc** in its ball. On a remote short return edge of the axis use the [exterior escape](quadratic-unordered-linking-numbers-for-permutation-ports.md#two-sorted-registers-outside-the-tangle-ball). Carve a thin finger from the outer boundary to a small ball containing that short axis segment, off the rim disks and their bank. The remainder is a ball. The two new ends lie in boundary ports, and closing its arc across the finger restores the original unknot. A proper arc with unknot closure by a trivial outside arc is unknotted, by the usual long-knot correspondence (or cutting a spanning disk along the separating sphere). The extra escape and frontier together cost \(O(k)\). Linkings measured using this closure are exactly the abelianization of the proper-arc complement, an infinite cyclic group. Join the successive local bridge arcs end to end along disk patches with one endpoint apiece; a string of trivial one-strand tangles is trivial. The side banks remain accessible in block order. Use the same constant-size construction for header digits \(1,2\), and the length-\(r\) version for the partial block. Thus replacing the old second bridge preserves its relative knot type and its based meridian.

On the input side of the routing ball take a disk with \(2d\) consecutive attachment intervals. At odd intervals attach by a short band the corresponding first-bridge meridian disk. At even intervals attach by a band the corresponding second-bridge rim disk, running the band first along the supplied permutation strand. The header and the partial block use straight assignments. A concrete input chart is a narrow \(d\)-station strip, with alternating feet on its front edge. Send one foot of each pair through the adjacent first-bridge bank and the other to the input port of that row. These local tracks can use two sides of a collar, with a bounded chart per station. Place the various tangle balls side by side and attach their consecutive port blocks at the far bank. This costs the sum of their chart sizes and \(O(d)\) additional cells. Bank disks with different triangulations can be synchronized along their marked diameter and exchanged through the two half-disk prisms by coning their boundary charts. Inside the permutation boxes disjoint derived tubes around the strands carry the actual narrow bands at linear total cost. These are the same relative estimates as for the [two-bank linking construction](quadratic-unordered-linking-numbers-for-permutation-ports.md#close-the-strands-and-forget-the-indexing).

Every attached disk has its own band to the central disk. The bands are mutually disjoint and approach all rim disks on their free side. Their union with the disks is embedded and is a disk, by boundary connected sum. Its boundary \(J\) is therefore an unknot. The disk interiors can intersect the trefoil and need not be meshed. The boundary uses only rim collars and the band edges in the prescribed budget.

Orient the meridian disks and the rim disks so their two bridge meridian signs are opposite; the narrow bands can match these choices by a local half turn at a foot. Following the central disk boundary reads its attached disk boundaries in attachment order, up to common reversal and cyclic starting point. For a right-bank rim of numerical winding \(j\), its based excursion inside that bridge ball represents \(b^{-j}\), because the group of the trivial arc complement is cyclic. All whiskers inside that bridge merely conjugate powers by other elements of the same cyclic group. The paths across any knotted permutation box lie entirely in the empty routing ball and induce no extra conjugators. The word on the actual two based meridians is thus \(\prod a b^{-a_i}\), up to a common conjugation and orientation. This proves the realization with the asserted volume.

## The subgroup remembers the direction and all block positions

A positive modular word in \(L,R\) has one reduced \(s v^{\pm1}\) syllable pair per positive letter. Conjugacy of its cyclically reduced form gives only cyclic shifts of these pairs when one starts with \(s\). Inverting the generator of a cyclic subgroup reverses the binary word and exchanges the two signs, up to a cyclic shift. An automorphism of \(C_2*C_3\) acts on conjugacy classes either trivially or by \(v\mapsto v^{-1}\). For the last assertion the generators of the two factors fix vertices in the Bass–Serre tree. Their images again generate the group and fix vertices of their two respective types. Those vertices must be adjacent: the translates of the segment joining them under the two vertex groups form their free-product tree with that segment as fundamental domain, since no nonidentity endpoint stabilizer fixes its initial edge. A segment longer than one would give more than one edge orbit, while the full group acts minimally with one edge orbit. After simultaneous conjugation the two vertex groups are therefore the original factors, with only the order-three generator ambiguous.

In the resulting binary necklace one letter has exclusively singleton runs and the other has a run of length at least two. Thus the numerical runs are intrinsic even after exchanging the two letters. Their length sequence is determined up to rotation and reversal. The header \(1,2\) is unique, with both numbers absent from all payloads. When there is a payload, only one direction has the 2 immediately after the 1. This fixes the first position and direction, so all the input permutations are recovered. The binary necklace cannot be a proper power since its numerical run of length one occurs just once. It contains both positive parabolics, which gives a hyperbolic matrix (the product of one of each already has trace at least three, and further positive factors cannot decrease trace).

## Using any slowly diverging exponent bound

For \(k=29n+1\), the [injective sphere-to-permutation construction](free-permutation-tangles-with-three-crossings-per-strand.md) supplies \(S_n\) distinct choices, each in an actual \(O(n)\)-tetrahedron tangle ball. At every \(d\ge k+2\) the block construction therefore gives

\[
           M_d(Cd,k+2)\ \ge\ S_n^{\lfloor(d-2)/k\rfloor}
\]

for one absolute \(C\). For each fixed \(n\), eventually \(\lfloor f(d)\rfloor\ge k+2\), so the lower limit of the \(d\)-th root is at least \(S_n^{1/(29n+1)}\). This proves the stated implication from superexponential sphere growth. In the converse direction a \(t\)-tetrahedron sphere supports at most \(3^{6t}\) choices of an edge probe, edge trefoil and unused edges. Each marked pair gives one subgroup class after the indicated quotients. Summing over \(t\le Cd\) gives an exponential bound whenever the sphere rate is finite.

## The full growth test with zero linking and invisible nilpotent images

The same dichotomy holds if the reader must have **linking number zero with the trefoil**. In this version allow both sorts of run to carry a digit: the words have \(d\) pairs \(L^{p_i}R^{q_i}\), with all \(p_i,q_i\in[1,A]\). The count at bounded \(A\) is at most \(A^{2d}\). Let \(b=\lfloor d/2\rfloor\), \(h=\lfloor b/k\rfloor\), and \(r=b-hk\). In the first half use \(b\) pairs \(L R^{u_i}\) as above, without the header. Every \(u_i\ge3\). In the second half use \(b\) pairs \(L^{v_i}R\), where the list of \(v_i\) is the same multiset as the \(u_i\), in increasing order **within each block**. If \(d\) is odd append one pair \(LR\). Each full block still allows its own sphere input. For every arity \(d\ge2k\) this gives at least

\[
             \frac14 S_n^{\lfloor d/(2k)\rfloor}
\]

primitive subgroup classes of zero-linking unknot representatives in size \(C'd\), at run bound \(A=k+2\). The constants are uniform. Thus at every diverging digit bound the \(d\)-th roots of these counts tend to infinity provided the sphere rate is infinite; an exponential sphere bound again bounds these counts exponentially.

For the second half use the sorted register on the **first** bridge instead of the second, giving the local loops \(a^{v_i}\). Use single negative meridians on the second bridge, giving \(b^{-1}\). None of these reference blocks needs a permutation tangle. Both bridges stay boundary sums of trivial one-strand tangles. The central disk carries the feet for both halves in the displayed order, so its boundary remains an unknot with total volume \(O(d+\sum t_i)\). In the abelianization the two positively oriented trefoil meridians are equal. The variable and reference halves have opposite total exponent sums, and the optional pair has sum zero. Hence the reader actually lies in the kernel of the linking homomorphism in the trefoil group. Equivalently, it lifts closed to the infinite cyclic cover of the trefoil exterior; this kernel is the free group of its once-punctured torus fibre.

To decode, discard singleton runs from the cyclic list of lengths but retain the letter on each remaining run and its length. The long \(R\)-runs form one nonempty interval and the long \(L\)-runs form the other, in the original orientation and alphabet. There is exactly one switch from each letter to the other in this cyclic list. This proves primitivity and fixes a starting switch for either choice of variable letter and reading direction. There are at most four such choices. The variable interval then gives all the \(u_i\) in their precise order. The calculation is unaffected by the optional pair of singleton runs.

For the trefoil group \(G\), every abelianization-zero element dies in **all** nilpotent quotients. Indeed \(\gamma_2G/\gamma_3G\) is a quotient of \(\bigwedge^2 G^{\rm ab}=0\), by commutator bilinearity in a class-two group; hence \(\gamma_2G=\gamma_3G=\gamma_jG\) for all \(j\ge2\). The distinct modular subgroup classes in this variant therefore survive a cancellation that removes every nilpotent image of the reader from the original knot group.

## Simultaneously trivial on all sheets of all small covers

There is also a uniform strengthened version of the zero-linking theorem. For a fixed \(f(d)\to\infty\), put

\[
 s_d=\max\!\left(1,\left\lfloor\min\left(d,\frac{\log_2\max(1,f(d))}{8}\right)\right\rfloor\right),
 \qquad P_d=\operatorname{lcm}(1,\ldots,s_d).
\]

Require the actual reader in \(G\) to induce the identity in **every** \(G\)-action on at most \(s_d\) sheets, and its modular image to be in the principal congruence subgroup of level \(P_d\). The growth equivalence still holds at an absolute linear volume and the same run bound \(f(d)\). In particular the number of sphere triangulations would already be superexponential if such subgroup classes were superexponential. Conversely any superexponential sphere growth appears in this restricted family. Here trivial sheet action means the reader lifts closed from each sheet, including for nonregular connected covers.

To multiply all windings in arbitrarily many blocks at linear cost, form the two bridge registers first as **closed** axes. For each bridge, put its separate block selectors in split balls and take the ordinary connected sum of their unknot axes in block order along return arcs on the side opposite the rim banks. The groups of constant meridian stations can be supplied by a single sorted register with repeated weight one, with a disk per selected site. For the other local selectors the sorted register of maximum \(k+2\) uses the visible \((k+2,1)\) torus unknot. Reserve the two escapes for each connected sum on its return portion; the requisite return sections have size linear in that selector, with bounded additional charts at a neck. The resulting closed axis is an unknot with all block banks along its front. Each old rim retains exactly its old winding, since the other axes were in split balls.

One can give the aggregate axis its zero framing in \(O(d)\) cells. On each local torus axis the torus parallel and a meridian have a chart of linear size, and the torus framing differs from zero by the maximum weight of the selector. Correct by that many unit meridian twists on a fixed torus chart. Summed over the selectors the correction costs \(O(d)\). The zero parallels join by the untwisted necks to a zero parallel of the connected sum. A derived tube of the resulting embedded axis and its framed boundary section again has linear size. Cut its boundary chart along the meridian and the zero longitude and use a disk-prism interpolation to a fixed square chart. These are exactly the local framing and tube operations of the [winding cable construction](quadratic-unordered-linking-numbers-for-permutation-ports.md#two-sorted-registers-outside-the-tangle-ball).

In each *one* zero-framed joint tube install the [unknotted winding pattern with a short attaching port](binary-gap-linking-registers-via-torus-patterns.md#a-short-unknotted-pattern-with-arbitrary-winding) of winding \(P_d\). The dyadic pattern uses \(O(1+\log P_d)\) cells for every positive integer and comes with its actual peripheral parametrization. As the receiving tube is the standard zero-framed neighbourhood of an unknot, the installed pattern is an unknot in the ambient sphere. It represents \(P_d\) times the old axis in the complement of every rim. Specify the pattern's short port on the tube at the reserved free return section, using a constant disk patch in the torus collar. Its short exposed arc and access there give the escape for reopening this last unknot. The total cost is \(O(d+\log P_d)\). Open its short segment into a trivial proper arc only after installing the joint pattern, and put the two resulting bridge balls in the same trefoil diagram as before. The central disk and bands stay outside the narrow axis tubes, and their rim disks can still be chosen off the return region. Their peripheral windings in the respective trivial arc complements are now multiplied by \(P_d\). The reader remains an unknot with linking zero and its actual word in \(G\) is

\[
                         \prod_{i=1}^{d} a^{P_d p_i} b^{-P_d q_i},
\]

with \((p_i,q_i)\) the positive run lengths of the preceding zero-linking construction. Every permutation of at most \(s_d\) elements has order dividing \(P_d\). Thus every factor acts trivially on every such sheet set. The two modular parabolics to the power \(P_d\) are also identity modulo \(P_d\).

The elementary estimate \(\operatorname{lcm}(1,\ldots,s)\le 2^{4s}\) gives \(\log_2 P_d\le4d\) and \(P_d\le\sqrt{f(d)}\) for all sufficiently large \(d\). One proof iterates \(\mathrm{lcm}(1,\ldots,2a)\mid\mathrm{lcm}(1,\ldots,a)\binom{2a}{a}\) on powers of two and then rounds \(s\) upwards. Thus the total mesh cost is still \(O(d+\sum t_i)\). For each fixed \(k\), eventually \(P_d(k+2)\le f(d)\). Dividing all cyclic run lengths by \(P_d\) restores the preceding primitive decoder. A period of the expanded binary word would have to permute its maximal runs, and hence induce a period of the original run list. The quantitative lower bound \(S_n^{\lfloor d/(2k)\rfloor}/4\) therefore persists with this extra sheet condition.

For example, take \(f(d)=2^{8d}\), so \(s_d=d\). Even unconditionally, at width \(k=2\) the two identity-or-transposition tangle choices give at least \(2^{\lfloor d/4\rfloor}/4\) distinct primitive modular subgroup readings in size \(O(d)\). Every one is represented by a zero-linking unknot, and every permutation action of the trefoil group on at most \(d\) sheets is blind to its endpoint permutation. The growth equivalence uses all widths \(k\), while this explicit exponential inventory already has the linear finite-cover cutoff.

The [finite verifier](verify_trefoil_modular_register.py) checks the bridge-meridian matrices, both cyclic inverses, the two possible parity cases for the number of run pairs, and primitivity after the common winding factor on 928 ordered block tuples.
