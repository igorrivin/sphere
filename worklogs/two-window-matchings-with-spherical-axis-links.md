# Two independent matching registers close over one fixed graph with spherical vertex links

Infinitely many \(H\) admit \(\exp(H\log H-O(H\sqrt{\log H}))\) inequivalent covers of one fixed graph in \(S^3\), of degree \(45H\), whose total spaces are closed orientable three-manifolds. For the same inputs the full \(15H\)-step four-strand clock has total space \(S^3\). The one-step construction uses the original four branch values, one edge from the matching strand to the axis, and the same filling slope for every input. Every link of a vertex upstairs is a sphere. All tetrahedron counts in the one-step construction are linear in \(H\). The calculation below separates this local sphere conclusion from the global homology of the resulting manifolds.

## Two windows and the two full-cycle factors

Let \(H\ge3\) be odd and let \(T\) translate \(\mathbb Z/H\) by one. Choose an \(H\)-cycle \(P\) such that \(TP\) is also an \(H\)-cycle. Put \(Q=T^{-1}P^{-1}\); it is conjugate to \((TP)^{-1}\) and \(TQP=1\). Set \(n=15H\). In \(x=15u+i\), let \(\chi\) apply \(P\) to the coarse coordinate \(u\) for \(i=0,1,2\), \(Q\) for \(i=6,7,8\), and the identity in the other nine lanes. Let \(U\) shift the fine index by one on each of the three sheet roles. The matching is the bank permutation \(\pi=U\chi\).

For the unshortened sphere statement, choose \(P\) from the full-cycle family with allowed displacements \(\mathcal D\subset\mathbb Z/H\) in its prescribed role register. Every displacement is \(1\bmod h\) for an odd divisor \(h\ge13\) of \(H\), and \(\mathcal D\) has no nonconstant arithmetic progression of length three. The \(Q\)-displacements lie in \(-1-\mathcal D\). Thus
\[
              S=1+15\big(\{0\}\cup\mathcal D\cup(-1-\mathcal D)\big)
                      \ \subset\mathbb Z/n
\]
is progression-free: the residues \(0,1,-2\bmod h\) admit only constant three-term progressions, and each fibre is progression-free. Translation and the embedding \(u\mapsto15u\) preserve this property. All fine matching edges have differences in \(S\). The ordinary four-strand sphere theorem applies with the full reference strip for \(S\); its permanent stock here comes from the chosen coarse family of \(P\)'s. [Full-cycle stock and displacement register](full-cycle-lifts-from-equal-permutation-products.md) · [Four-strand sphere completion and Hopf proof](induced-matchings-in-a-five-strand-sphere-cover-clock.md)

For the one-step construction, start with exactly those same meridians \((Z,X,A_0,F)\), with \(X(L_x)=R_{\pi(x)}\) and \(F=A_0C\). One braid step fixes \(Z,X\) and changes \(A_0,F\) to their \(U\)-conjugates. In the seam page join the \(X\) branch point by its based radial slit to the axis. The cut punctured disk has generators \(Z,A_0,F\), on which the two ends agree via \(U\). This gives a connected exterior covering by the mapping-torus gluing; \(C\) and \(Z\) already connect all sheets. The joining-edge meridian compares \(X\) to \(UXU^{-1}\), up to conjugation and inversion. At its \(X\)-end each alternating orbit of the two involutions gives a spherical vertex link by the trivalent-vertex calculation. The identity calibration leaves are regular there. [Slit gluing and matching vertex calculation](parallel-lanes-and-one-step-defect-fillings.md#closing-the-mismatch-with-two-trivalent-vertices)

The other end meets the punctured peripheral torus of the axis. Set \(D=ZXA_0F=ZXC\). Fill with meridian slope time plus twice the rim. The core meets the joining edge in one vertex; on its link sphere the three meridians have permutations \(\theta=UD^2,\eta^{-1},(\theta\eta^{-1})^{-1}\), where \(\eta=D^{-1}\theta D\). This follows by cutting the peripheral torus at the marked point along the slope: its two meridian circles are transported into each other along the transverse rim, and the third circle goes around the puncture. The ordered generators \((UD^2,D)\) are obtained from (time, rim) by a punctured-torus change of basis. The downstairs filling on the unknotted axis has meridian coefficient one and is \(S^3\). The link of each lifted vertex is computed next.

## Both sides of the repaired axis

Writing leaf for the calibration partner of a left sheet, the rim acts by
\[
      L_x\longmapsto \mathrm{leaf}_{\pi^{-1}(x)},\qquad
      \mathrm{leaf}_x\longmapsto L_x,\qquad
      R_x\longmapsto R_{\pi(x+1)} .
\]
On both left and leaf roles \(\theta=U\pi^{-1}=U\chi^{-1}U^{-1}\) preserves each lane. On the leaves \(\eta=\theta\). On the left \(\eta=\pi\theta\pi^{-1}\). Wherever a window starts or ends this compares a full cycle with the identity: the two windows are separated by identity rows on both sides. Within a constant window the restrictions agree, since conjugation by its own row leaves that row unchanged. At the cyclic wrap only one of the compared rows can be nonidentity. A component with a change has two full mutually inverse branch cycles and one identity permutation, hence is a sphere. At an unchanged component the two opposite permutations cancel and give the same conclusion.

On \(R\), \(D=U\chi U\) advances the lane by two and \(\theta=U^2\chi U^2\chi U\) advances it by five. The five residues \(r\bmod5\) label orbits of lanes. One turn of a residue consists of three \(\theta\)-steps, sampling \(\chi\) at \(r+\{1,3,6,8,11,13\}\bmod15\) and crossing the coarse shift once. The coarse return words, in temporal order, are
\[
   \begin{array}{c|ccccc}
     r & 0 & 1 & 2 & 3 & 4\\ \hline
     \text{return} & P,Q,Q,T & P,Q,T & Q,T,P & Q,T,P & Q,T,P,P .
   \end{array}
\]
The three middle words are cyclic conjugates of \(TQP=1\) when composed right to left. The two outer words give full cycles conjugate to \(Q\) and \(P\), respectively. As \(D\) advances two lanes, \(\eta\) on residue \(r\) has the coarse cycle count of \(\theta\) on \(r+2\).

On an \(R\) sheet the commutator \(\theta\eta^{-1}=UD^{-1}U^{-1}D\) compares consecutive rows of \(\chi\), up to the changes of coarse origin. Its four nonidentity lane restrictions are full \(H\)-cycles, at lanes \(2,5,8,14\), in four distinct residues. This also follows by tracing the four window ends in \(D=U\chi U\). Each affected residue meets exactly one full-cycle coarse return and one identity coarse return on its two sides. Over that residue the link is connected: \(\theta\) moves through its three lanes and the discrepancy is transitive on one lane. In degree \(3H\), the three monodromies have \(1,H,3H-(H-1)\) cycles respectively. The resulting Euler characteristic is two. In the remaining residue the discrepancy is trivial, so the opposite meridians yield spheres on all their orbits. This proves the claimed closed-manifold completion.

Both \(X\) and its based frame in the original regular page are retained in the exterior representation. A simultaneous conjugator between two such actions preserves \(C=A_0F\), hence is a central translation, with calibration distinguishing the left shore. Preserving the nonempty reference strip \(x+y=0\bmod n\) forces its translation to vanish, since \(n\) is odd. The leaf images are forced as well. Thus the four-branch-value inputs remain inequivalent over the fixed graph. A fixed tetrahedral chart of that graph and its sphere lifts at cost \(O(45H)\). These are counts of covers with closed-manifold domains. The argument does not identify those domains as \(S^3\).

For the local vertex statement alone, \(P\) and \(Q\) may have arbitrary cycle types provided \(TQP=1\). The baseline polar return is still identity. Over an affected residue a single discrepancy permutation carries the only other branching away from the outlier pole. Each cycle of length \(e\) in that permutation therefore contributes a spherical orbit, with degree \(3e\) in the right-register chart. Equivalently, first take the three-sheet lane cover of the vertex sphere, branched only at its two poles; the remaining cover is branched at just the outlier pole and the single affected lift of the discrepancy value. On the left the same argument has degree \(e\).

## A check of the global filled homology

In the fixed exterior use five generators \(Z,X,A_0,F,t\), with the three HNN relations \(tjt^{-1}=\beta(j)\) for \(j=Z,A_0,F\). To compute the completed first homology, lift this presentation to the given sheets and kill the powers on every orbit of the four branch meridians, the joining-edge meridian \(tXt^{-1}\beta(X)^{-1}\), and the filled axis meridian \(tD^2\). Conjugating the joining-edge meridian by the based slit frame has no effect on the resulting ranks. The spherical vertex links introduce no additional relations.

The verifier exhausts all full/full factorizations at \(H=3,5,7\), respectively \(1,8,180\) examples, without requiring the dense displacement register in these small tests. In this finite check it selects only the phase-zero reflected strips coinciding with actual matching edges. These are noncrossing and the one-step selective gate is defined. The ungated mod-two Betti numbers are \(H-1\) throughout. At \(H=7\) the gated ranks \(3,4,5,6\) occur \(6,42,78,54\) times respectively. Exactly 54 of the 180 have the two full bank cycles before the axis repair. A further \(H=13\) example uses the entire progression-free reference \(\{1+15d:d=0,1,-2\}\), with \(P=T,Q=T^{-2}\). Its fixed-graph mod-two first Betti number is 11. [Reproducible axis-link and homology verifier](verify_two_window_axis_covers.py)

The integral calculation yields a uniform obstruction on the full sphere-cover stock. A gate at the \(P\)-edge indexed by \(u\) and one at the corresponding \(Q\)-edge indexed by \(P(u)\) can affect only one common cohomology coordinate. In particular passing the phase-zero reflection test leaves \(b_1\ge\lceil H/2\rceil-1\) in the fixed-graph completion. [Integral quotient for the two-window filling](an-integral-quotient-for-the-two-window-axis-filling.md)
