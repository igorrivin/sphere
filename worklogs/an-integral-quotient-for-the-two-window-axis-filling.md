# Homology of the two-window axis filling

Take the one-step four-strand matching clock with one discrepancy edge from the \(X\) junction to the braid axis. Use the slope \(tD^2\), where \(t\) is the time meridian and \(D=ZXC\) is the page rim. Suppose that the junction links are spheres. The following computation addresses the resulting **closed** manifold. For the original reference-reflection gate it gives
\[
                          b_1(M;\mathbb Q)\ \ge\ \lceil H/2\rceil-1 .
\]
In particular this two-window stock has no rational homology spheres for \(H>2\), including every dense permutation library satisfying the hypotheses below. Different, non-reflection gates admit a more precise test involving the distinct entries they select.

## The ungated cover

Write \(n=15H\), \(T(u)=u+1\bmod H\), and \(\tau(j)=j+1\bmod n\). Take \(P,TP\) full cycles on the \(H\) coarse sites and put \(Q=T^{-1}P^{-1}\), also a full cycle. At \(j=15u+i\) let \(\chi\) preserve \(i\) and act on \(u\) by \(P\) in lanes \(0,1,2\), by \(Q\) in lanes \(6,7,8\), and by the identity elsewhere. The matching sends \(L_j\) to \(R_{\pi(j)}\), where \(\pi=\tau\chi\). Time acts by \(\tau\) on all three sheet banks. Products of permutations act rightmost first. [Clock geometry and the local gate calculation](induced-matchings-in-a-five-strand-sphere-cover-clock.md)

First omit the selective gate, retaining the turn of the clock colours. The complement presentation has the four page meridians and \(t\). For each of the three meridians other than \(X\), identify its time conjugate with its transported meridian. The missing \(X\) conjugacy relation instead defines the new branch-edge meridian \(tXt^{-1}X^{-1}\) since the ungated turn fixes \(X\). This presentation follows by cutting at the seam: in a transverse page the new edge is a slit from the \(X\) puncture to the outer boundary, so the other three free generators and only those three cross the seam unchanged up to the clock transport. In the sheet cover impose each closed elevation of the four original meridians, the discrepancy meridian and the axis meridian \(tD^2\). These are precisely the disk attachments along the branch edges. Capping the spherical vertex links adds no first-homology relations.

The filled cover of the baseline page with the three nonmatching colours is a disk. Contract it when computing homology, so all baseline paths between sheets have weight zero. The three time-conjugacy relations then give the same time value \(t\) at all sheets: the baseline graph is connected and its clock twist uses only its own paths. The only remaining page variables are the \(n\) weights \(x_j\) on the oriented matching traversals \(L_j\to R_{\pi(j)}\). A reverse traversal has weight \(-x_j\), and the matching meridian at a fixed leaf has weight zero. Each \(x_j\) closes to a genuine loop through the baseline disk.

Use any integers \(v_u\) with \(\sum_u v_u=0\). Define a character with \(t=0\) by assigning
\[
 x_{15u+i}=
 \begin{cases}
        v_u & i=0,1,2,\\
        -v_{P^{-1}u} & i=6,7,8,\\
        0 & \text{otherwise}.
 \end{cases}
\]
A discrepancy circuit compares incoming and outgoing matching traversals with opposite signs. Within a run it compares identical weights. At a transition between an identity run and a full-cycle run, a full alternating orbit visits every coarse site on both sides, so the difference of the sums is zero. These account for the elevations on both banks and the fixed leaves.

On the left and leaf banks the axis permutation \(tD^2\) acts on indices by \(\tau\pi^{-1}=\tau\chi^{-1}\tau^{-1}\). Each step crosses precisely one \(X\) backwards at index \(\pi^{-1}(j)\). After conjugating the indices by \(\tau^{-1}\), an orbit sees all the weights in one cycle of \(\chi\). They sum to zero.

On the right bank each axis step changes \(j\) to \(\tau(\pi\tau)^2(j)\) and crosses two matching bands forwards. The lane advances by five. Start at lane \(i\in\{0,1,2,3,4\}\) and take three steps. The six matching traversals use lanes
\[
                 i+1,\ i+3,\ i+6,\ i+8,\ i+11,\ i+13 \pmod{15}.
\]
There is one coarse increment \(T\) at the physical wrap. Substituting the given \(P,Q\) actions yields this table.

| Starting lane \(i\) | Coarse return on \(u\) | Total character weight |
|---|---|---|
| 0 | \((TP)^{-1}u\) | \(-v_{(TP)^{-1}u}\) |
| 1 | \(u\) | \(0\) |
| 2 | \(u\) | \(0\) |
| 3 | \(u\) | \(0\) |
| 4 | \(Pu\) | \(v_u\) |

For example lane zero meets \(P,Q,Q\) before the wrap, giving \(TQ^2P=(TP)^{-1}\), and the first two weights cancel. Lane four meets \(Q\), crosses the wrap, then meets \(P,P\), giving \(P^2TQ=P\); the first two weights again cancel. In lane one the product is \(TQP=1\); in lanes two and three it is \(PTQ=1\). The two nonidentity returns are full cycles, so each final orbit also sums to zero. This checks every axis elevation.

The characters are independent because a single \(P\)-lane band loop reads each chosen \(v_u\). Equivalently, replace \(v_u\) by the class of the \(u\)th coordinate vector in \(\mathbb Z^H/\langle\sum_u e_u\rangle\). This defines a surjection from integral homology onto that free abelian group.

In fact the ungated rational rank is **exactly \(H-1\)**. In rational homology the two left/leaf axis systems force \(x_j=t\) on the identity lanes. On a variable lane their equations give \(\sum x_j=Ht\), summing over the coarse index. Within each window the undeformed seam identifies the three rows, pointwise; denote their values by \(p_u,q_u\) respectively. The right-bank elevation starting in lane one returns after three time steps and four identity matching traversals in addition to its \(P,Q\) traversals. Thus
\[
                       p_u+q_{Pu}+7t=0 .
\]
Summing gives \(9Ht=0\), whence \(t=0\) over \(\mathbb Q\). Now \(q_{Pu}=-p_u\) and \(\sum p_u=0\), leaving at most the already established \(H-1\) dimensions.

## Restoring the gates

For the selective clock gate each active matching edge gives a unit Dehn twist on a curve crossing its own matching band once, returning through the baseline disk. Its ungated character is therefore its displayed \(x_j\) up to overall sign. The other local components have trivial unmarked relative return. Restoring the twists is Dehn surgery on these curves away from the seam. For any collection of disjoint time levels with this same local surgery description, imposing zero on the displayed values makes the characters extend over all fillings: both a drilled meridian and any framing of its longitude then evaluate to zero. Surjectivity persists after moving test loops off the drilled curves.

Say that coarse input \(u\) is hit if a selected common edge reads \(P(u)\) in a \(P\) lane or reads \(Q(Pu)\) in a \(Q\) lane. Repeated hits of the same input impose just one condition on this quotient. If \(s\) different inputs are hit, the remaining quotient is free abelian of rank \(\max(0,H-s-1)\). Identity-lane selections have zero effect on it.

In the original phase-zero reference reflection every common edge satisfies \(j+\pi(j)=0\bmod 15H\). Since \(\pi\) advances the lane by one, this forces the unique lane \(i=7\). At the coarse site \(z\) its condition becomes \(z+Q(z)=-1\bmod H\). With \(u=P^{-1}z\), this is \(P(u)=-u\). A full \(H\)-cycle, \(H>2\), cannot agree with a reflection on both ends of a two-cycle, or at any fixed point. Hence \(s\le\lfloor H/2\rfloor\), proving the stated bound. An arbitrary translated single reference reflection likewise selects only one lane, with a reflected coarse condition if that lane is variable.

The necessary \(s\ge H-1\) also restricts more general reference charts. Suppose each chart supplies a noncrossing matching on the intrinsically cyclically ordered central sites, and each of its active strips identifies the corresponding actual \(X\) edge in that common order. For any fixed number of charts there are only \(C^H\) such records, including a bit per strip indicating activity, since \(n=15H\) and noncrossing partial matchings have exponential count. A hit directly reads \(P(u)\) in a \(P\) lane, or reads \(Q(z)\) in a \(Q\) lane and hence \(P(TQ(z))=z\). With at most one missing input, bijectivity recovers the entire permutation. Thus at most exponentially many coarse inputs can pass this homology test under these chart and surgery hypotheses. This last assertion does not bound operations whose attaching curves use other bank coordinates or traverse more than one independent matching band.
