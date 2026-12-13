# Concentrating the one-step mismatch of factorial sphere covers on two or three dihedral pieces

The phase comparison in the braid clock can fail on a vanishing fraction of the sheets while its entire nontrivial mismatch consists of only **two** alternating cycles. A second construction simultaneously makes both bank permutations full cycles, using **three** alternating cycles for the mismatch. In this construction one added transposition joins the two lifts of the braid axis into a single fibred knot. In both families the actual many-step branched covers have source \(S^3\).

Here is a common scale for the estimates. Let \(H\) be the number of sites in one lane, \(b\) the number of lanes, and \(n=bH\); the clock has degree \(3n\). The logarithmic count in the second construction is at least \(H\log H-O(H\sqrt{\log H}+\log n)\) for infinitely many \(H\). Take \(b=4t+1\) of order \(\log H/\log^* H\). This gives \(\Omega(n\log^* n)\) in the logarithm with every nontrivial comparison contained in \(O(n\log^*n/\log n)\) sheets. The cycle bound concerns the comparison at the matching meridian before the optional binding stabilization. The latter adds a bounded number of exceptional sheet entries in the extra meridian. The original large braid power and the compressed one-step branch graph have different source-topology statements. [Clock and Hopf stabilizations](induced-matchings-in-a-five-strand-sphere-cover-clock.md) · [One-step branch graph and its homology](parallel-lanes-and-one-step-defect-fillings.md)

## The permutation library

Use the single-block construction of [full-cycle lifts from equal products](full-cycle-lifts-from-equal-permutation-products.md). It provides infinitely many odd \(M\), with an odd divisor \(h\ge9\) tending to infinity, an allowed jump set \(D\subset\mathbb Z/M\), and a family of at least
\[
                 \exp\!\left(M\log M-O(M\sqrt{\log M})\right)
\]
permutations \(P\) of \(\mathbb Z/M\). Every \(P\) is a full cycle, \(P(x)-x\in D\), every element of \(D\) is \(1\bmod h\), and \(D\) has no nonconstant three-term arithmetic progression modulo \(M\). The auxiliary condition that \(x\mapsto P(x)+1\) is a full cycle is available but unnecessary here. All sheet counts and error terms below concern *unlabelled covering actions*: in the clock tuple, the two clock colours (or the product of the split clock colours) recover the long central cycle, and the calibration determines the private leaves. Conjugation therefore costs at most \(2n\) possible central translations. The construction reads \(P\) from the ordered bank matching.

For matchings \(X:L_j\leftrightarrow R_{\pi(j)}\) and \(X'=UXU^{-1}\), let \(U\) advance both banks and their calibration leaves by one. Write \(\tau(j)=j+1\bmod n\). The relative bank permutation is
\[
                         K=(\tau\pi\tau^{-1})\pi^{-1}.
\]
Each length-\(l\) cycle of \(K\) gives one alternating orbit on \(2l\) central sheets of \(X,X'\), with each involution having \(l\) transpositions. Their product has two disjoint \(l\)-cycles on that orbit. The permutation triple \(X,X',(XX')^{-1}\) has a spherical link: its total ramification deficit on the orbit is \(l+l+2l-2=4l-2\), so its connected degree-\(2l\) link has Euler characteristic two. Coning this link gives a ball. Its monodromy on that orbit is the regular action of the dihedral group of order \(2l\), from the two reflections around the alternating polygon. In particular \(l=1\) is an ordinary continuation of a matching strand; only \(l>1\) is a nontrivial junction. [General three-point completion](parallel-lanes-and-one-step-defect-fillings.md)

## Two exceptional orbits over the original clock word

Take \(H=2M\). On \(\mathbb Z/H\) put \(\sigma(2x)=2P(x)\) and \(\sigma(2x+1)=2x+1\). Cable this matching by \(\pi(bu+i)=b\sigma(u)+i\), \(0\le i<b\). Its physical jumps belong to \(2bE\), with \(E=D\cup\{0\}\) modulo \(M\). This union is progression-free: the two residues \(0,1\bmod h\) permit no nonconstant three-term progression between residue classes, and the zero class in \(E\) is a singleton.

The bank size \(n=2bM\) is even. Use one reference strip \(L_{-br}R_{br}\) for each \(r\in E\) represented in \([0,M)\). They are all in the same reflection. Each possible edge out of \(x\) with displacement \(2br\) is tested in the unique phase \(s=x+br\bmod n\). A crossed edge in one phase would imply \(r+r'\equiv2r''\bmod 2M\), hence the same equation modulo \(M\), forcing equality. Thus the reference strips and their translates give the native disk, path and annulus clock as in the [even-period construction](even-periods-for-the-four-strand-sphere-covers.md), with the same fixed four-strand step repeated \(n\) times. The central disk and calibration leaves form a disk before the matching bands are attached. Every band receives its single Hopf twist, so the filled source is \(S^3\).

After advancing the banks by one, only lane zero can differ. There the coarse shift takes the \(P\) row to the formerly inactive odd sites. Consequently \(K\) acts as \(P^{-1}\) on its even sites and \(P\) on its odd sites, and fixes the other lanes. Exactly two nontrivial dihedral orbits occur, each on \(2M\) sheets. The third half-edge of the trivalent junction has precisely four nontrivial cycles, each of length \(M\). The logarithmic count is at least \(M\log M-O(M\sqrt{\log M}+\log n)\).

## A library controlling three different returns

We can arrange that \(P,T_H^2P,T_H^{-2}P\) are all full \(H\)-cycles, while retaining the same leading count. Here \(T_H\) is addition by one on the coarse bank. This removes the need to change the comparison gate with time in the construction below.

Use a large odd \(L\) divisible by \(101\) and coprime to \(13\cdot15\cdot17\). Take \(h=6j+7\) of order \(\sqrt{\log L}\), \(j\ge1\), and set \(H=hL\). As in the permutation library, let \(\mathcal A\) be permutations on \(L\) slots with displacements in an integer-progression-free set \(S\subset(0,L/5)\) of positive even numbers congruent to \(10\bmod101\). A translated and dilated Behrend set gives \(|S|\ge L\exp(-O(\sqrt{\log L}))\), and the permanent bound gives \(|\mathcal A|\ge(|S|/\mathrm e)^L\). Put \(B=L!\).

A word \(R\) has \(3j\) letters in \(\mathcal A\). Restrict to words whose products on the three position classes modulo three, traversed in their original order, are equal. These classes are independent words of equal length \(j\). If \(a_g\) counts those with product \(g\), their combined equal-product count is \(\sum_g a_g^3\ge|\mathcal A|^{3j}/B^2\). Keep pairs \(R,Q\) of such words with three quantities equal across the pair: the common class product, the whole forward product, and the whole reverse-order product, without inverting the letters. By Cauchy–Schwarz the count is at least \(|\mathcal A|^{6j}/B^7\).

On sites \(hx+i\), \(0\le i<h\), advance the role \(i\) by one and apply a permutation \(g_i\) to \(x\). On the interval \(2\le i\le h-6\) use
\[
               R_1,\ldots,R_{3j},Q_{3j}^{-1},\ldots,Q_1^{-1}.
\]
On the six other nonwrap roles use \(T_L^2\), and on the wrap role use \(T_L^3\). The ordered bank permutation \(P\) recovers all the letters. Its allowed jump set is
\[
               D=\{1+ha,1-ha:a\in S\}\cup\{1+2h\}\pmod H .
\]
It lies in \(1\bmod h\) and is progression-free: subtract one and divide by \(h\), then use the three residues \(10,-10,2\bmod101\) and the progression-free condition within each residue.

For \(T_H^rP\) with \(r=0,-2,2\), the role stride is respectively \(1,-1,3\). All three strides tour the roles in a single orbit. Each additional wrap of the fine coordinate contributes \(T_L\) or \(T_L^{-1}\), with total signed number \(r\); for \(r=2\) these extra carries are at \(h-3,h-2\), and for \(r=-2\) they are at \(0,h-1\). All are outside the variable interval. On the forward and reverse passages its contributions cancel by the two whole-word equalities. For stride three every increasing passage through the interval visits exactly one full position class there; its \(R\)-portion is followed by the inverse of a \(Q\)-portion in reverse order. Reflection of the positions permutes the three classes, whose products were made equal. Thus these passages also contribute the identity. The only remaining factors are translations, with return \(T_L^{15+r}\). The three exponents \(15,13,17\) are coprime to \(L\), proving all three full-cycle conditions. Since \(6j=h-7\), the count above is at least \(\exp(H\log H-O(H\sqrt{\log H}))\). Finally \(H\) is odd and coprime to three.

## Two full bank cycles with a three-orbit mismatch, over the original fixed braid

Take \(b=4t+1\), \(t\ge1\), and \(n=bH\). In the fine order \(bu+i\) define \(\pi\) by advancing lane \(i\) to \(i+1\bmod b\) and applying the following map \(g_i\) to \(u\):
\[
 g_i=
 \begin{cases}
    P         & 0\le i<2t,\\
    P^{-1}    & 2t\le i<4t,\\
    T_H^3     & i=4t .
 \end{cases}
\]
Equivalently \(\pi=\tau\chi\), where the lane-preserving \(\chi\) has rows \(P,P^{-1},T_H^2\) in those three runs. One full passage of \(\pi\) returns by \(T_H^3\) since the first two runs cancel. For \(\tau\pi\) start in the wrap lane. It advances by two lanes. After the wrap, the visited nonwrap lanes are the odd ones in increasing order, then the even ones in increasing order. Each such list contains exactly \(t\) rows \(P\) and \(t\) rows \(P^{-1}\), so each list has identity product. The extra carry from \(\tau\) occurs at the end of the first list. The return is \(T_H^4\). Both actions have one cycle since \(H\) is coprime to twelve and \(b\) is odd. This also gives one cycle for \(\pi\tau\) by conjugation.

The commutator \(K\) is conjugate by \(\tau\) to \((\tau\chi\tau^{-1})\chi^{-1}\). The latter is identity except on lanes \(0,2t,4t\), on which it acts as \(T_H^2P^{-1},P^2,P^{-1}T_H^{-2}\), respectively. The first is conjugate to the inverse of \(T_H^{-2}P\); the last is the inverse of \(T_H^2P\). Each is a full cycle by the library above, as is \(P^2\) since \(H\) is odd. Thus exactly \(6H\) sheet entries of \(X\) differ and exactly three nontrivial dihedral orbits occur, regardless of \(b\).

All physical jumps belong to \(1+b(D\cup(-D)\cup\{2\})\bmod n\). This set is progression-free: after subtracting one and dividing by \(b\), the three classes \(1,-1,2\bmod h\) have no nonconstant progression for \(h\ge13\); within each class use \(D,-D\), or the singleton. The bank size \(n\) is odd. The original four-strand reflection test therefore compares each matching edge exactly once and the annular gate gives a Hopf stabilization on its band. The many-step source is \(S^3\) over the closure of **the same fixed braid \(\beta_4\) to the power \(n\)**.

The boundary formula gives exactly \(\#\operatorname{cyc}(\pi)+\#\operatorname{cyc}(\pi\tau)=2\) page-boundary components. Every matching edge joins them. Adjoining one selected matching transposition with the [single joining stabilization](one-fibred-lift-of-the-axis-for-all-four-strand-matchings.md) makes the whole lifted binding a single fibred knot, at unchanged degree. It adds one fixed braid gate, independently of \(P\). Under one bank translation the new transposition and its translate differ on at most four entries. In the Hurwitz-changed coordinates for the previous meridians their simultaneous inverse coordinate change recovers the original discrepancy.

The auxiliary linking matrix can itself be realized in a closed sphere with \(O(n+H\log H)\) tetrahedra. In the ordered permutation port, transpose to lane-major order and cable one \(H\)-site port for \(P\) across its \(2t\) identical rows. Do the same with its inverse for the other run, use the cyclic shift in the wrap, rotate the lane outputs and transpose back. These operations cost \(O(n)\) in addition to the two ordinary \(O(H\log H)\) ports. The remaining clock permutations are noncrossing reflection subsets, products with the central rotation, the calibration, and the optional single matching edge. The [closed numerical probe construction](full-cycle-lifts-from-equal-permutation-products.md#a-closed-sphere-carrying-every-probe-entry-at-cost-independent-of-the-number-of-roles-per-site) supplies the sphere and preserves all directed permutations up to simultaneous sheet renaming. At the iterated-log scale the term \(H\log H\) still has the same order as the logarithm of the count. Joining the local dihedral balls leaves the fixed-graph filling problem. [Local solid tori and residual surface](the-surface-between-two-dihedral-matching-corrections.md)

[Artin replay, full-cycle library, boundary and discrepancy calculations](verify_sparse_dihedral_sphere_clocks.py)
