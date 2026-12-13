# The sphere growth rate from the density of a two-tetrahedron ball

Pick a fully flagged one-vertex \(N\)-tetrahedron sphere uniformly. Let \(L_N\) count the copies of the folded two-tetrahedron ball with signature \(\texttt{cHibbaf}\) at a two-face interface. Take its two tetrahedra with their internal pairings and leave the two exits open to recognize it. Flattening such a ball reverses the relative ball insertion. In a one-vertex sphere the complementary wing is connected, by the even dual and its two exits, and the flattened donor is again a one-vertex sphere. Distinct copies are chamber-disjoint. [Recognition and relative-ball proof](counting-all-placements-of-folded-sphere-rings.md)

Let \(a_N\) be the total flagged one-vertex count and \(\lambda_1=\lim a_N^{1/N}\), allowing infinity. Then the following limits exist:
\[
 \frac{\mathbb E L_N}{N} = 6\frac{a_{N-2}}{a_N}
     \longrightarrow \frac{6}{\lambda_1^2},
 \qquad
 \frac{a_N}{a_{N-2}}\longrightarrow\lambda_1^2 .
\]
Use \(1/\infty=0\). For finite \(\lambda_1\), the probability that \(L_N/N\) differs from \(6/\lambda_1^2\) by a fixed positive amount decays exponentially. For infinite \(\lambda_1\), the probability of any fixed positive density decays faster than exponentially. The same concentration and limiting mean density hold under the uniform **unflagged** one-vertex measure. In particular, proving that a uniformly chosen one-vertex sphere has \(o(N)\) such balls in expectation, even on a single unbounded subsequence, suffices for the unrestricted superexponential lower bound. The qualitative one-vertex and unrestricted growth alternatives coincide. [All-size one-vertex growth limit](supermultiplicativity-and-a-renewal-inequality-for-all-child-sizes.md#the-same-rate-holds-at-all-sufficiently-large-sizes) · [Durhuus–Pavelka, one-vertex equivalence](https://arxiv.org/abs/2611.16518)

Write \(\theta_j=\mathbb E L_j/j\) for the two-tetrahedron ball. For any sufficiently large \(b<N\) of the same parity, multiplication of the exact first-moment identities gives
\[
              \log a_N=\log a_b+
              \sum_{j=b+2,b+4,\ldots,N}\log(6/\theta_j).
\]
This also measures a proposed iterated-log gain. For instance, a bound \(\theta_j\le C/\log^*j\) for all large \(j\) would give \(\log a_N\ge\frac12N\log(\log^*N)-O(N)\). A bound \(\theta_j\le C\exp(-c\log^*j)\) would give \(\log a_N\ge\frac c2N\log^*N-O(N)\). In either estimate one may use all terms with \(j\ge\sqrt N\), on which \(\log^*j\ge\log^*N-O(1)\). Forgetting the flag costs at most \(24N\). From the existing exact flagged census the measured densities for \(N=3,4,5,6,7\) are respectively \(0.08054,0.03101,0.03821,0.02960,0.03010\), rounded to five decimal places. These are finite-size values; the argument does not extrapolate their limit. [Flagged census rows](../sphere_census_counts.csv)

The successive ratio \(a_{N+1}/a_N\) also tends to \(\lambda_1\), including when \(\lambda_1=\infty\). In that case the additional step uses the two directions of the native Pachner move.

## An exact identity for all occurrence moments

The argument applies separately to any one admissible family of disjoint unary folded rings of a fixed size \(k\). Let \(\omega\) be the sum of inverse template automorphism orders. For \(k=2\) use \(\omega=1/4\); for \(k=3\) take all three-tetrahedron unary rings, of total weight \(1/2\). Let \(A_t(z)=\sum_{N\ge1} a_N\mathbb E[t^{L_N}]z^N\), using the chosen pattern family, and write \(A=A_1\). The count at the empty size is zero. With \(s=12\omega u z^k\), one has the formal identity
\[
           A_{1+u}(z)=\frac{1+(2k-1)s}{1-s}\,
                      A\!\left(\frac{z}{(1-s)^2}\right).
\]

To derive it, use the marked-occurrence equations for \(V(z,t)\), the inverse-automorphism-weighted unflagged series, and \(G(z,t)\), the flags weighted by occurrences surviving the opening of their face. For the single potential \(\Phi=\omega z^k g\) these equations give
\(A_t=24zV_z=[1-12(2k-1)(1-t)\omega z^k]G\).
The characteristic invariants are \(\sqrt z\,G\) and \(z^{-1/2}(1+12(1-t)\omega z^k)\). Starting the characteristic at \(t=1\) and ending at \(1+u\) gives old size variable \(z/(1-s)^2\) and \(G(z,1+u)=A(z/(1-s)^2)/(1-s)\). Substitution gives the formula coefficientwise, including when \(A\) has radius zero. [Marked-face equations and characteristics](joining-any-number-of-spheres-at-a-tree-of-triangles.md#exact-count-across-arities)

In particular for \(j\ge1\) and \(m=N-kj\ge1\),
\[
  a_N\,\mathbb E\binom{L_N}{j}
   =(12\omega)^j\frac{2N}{2m+j}\binom{2m+j}{j} a_m .
\]
The coefficient is zero if \(m\le0\). For \(j=1\) this gives the exact mean \(24\omega N a_{N-k}/a_N\).

## Finite rate

Suppose \(\rho=1/\lambda_1>0\). For real \(t\) sufficiently close to 1, let \(R(t)\) be the positive solution near \(\rho\) of
\[
                \frac{R(t)}{[1-12\omega(t-1)R(t)^k]^2}=\rho .
\]
This is the radius of \(A_t\). Indeed the argument of \(A\) increases from zero to \(\rho\) on this interval and has nonzero derivative there. The prefactor stays positive and analytic. The coefficients of \(A_t\) are nonnegative, and \(0\le L_N\le N/k\) gives positive radius. Pringsheim's theorem rules out a smaller radius by analytic continuation along the positive interval. Analyticity past \(R(t)\) would continue \(A\) through its positive singularity using the local inverse. The implicit derivative gives
\[
 \left.\frac{d}{d\log t}\log R(t)^{-1}\right|_{t=1}
                = 24\omega\rho^k .
\]
For each \(t\) in this neighbourhood the limsup of \(N^{-1}\log\mathbb E[t^{L_N}]\) is \(\log(\rho/R(t))\), since \(a_N^{1/N}\) has an actual limit. For an upper deviation above \(24\omega\rho^k+\epsilon\), choose \(t>1\) sufficiently close to one and apply Markov's inequality. Differentiability makes the exponent strictly negative. For a lower deviation use \(t<1\) and the same argument. Since \(L_N/N\) is bounded, its mean tends to \(24\omega/\lambda_1^k\). The exact first moment now gives \(a_N/a_{N-k}\to\lambda_1^k\).

In particular both \(k=2\) and \(k=3\) give limits. Dividing \(a_N/a_{N-3}\) by \(a_{N-1}/a_{N-3}\) shows that under the finite-rate hypothesis even the **successive-size ratio** \(a_N/a_{N-1}\) tends to \(\lambda_1\). No polynomial correction or prior ratio asymptotic for the census is assumed.

## Infinite rate

For fixed \(0<\epsilon\le 1/k\) take \(j=\lfloor\epsilon N/2\rfloor\). For all sufficiently large \(N\), the event \(L_N\ge\epsilon N\) implies \(\binom{L_N}{j}\ge1\). The factorial-moment coefficient before \(a_{N-kj}/a_N\) is at most \(C^N\) for fixed \(k,\omega\). By the [two-piece join](supermultiplicativity-and-a-renewal-inequality-for-all-child-sizes.md), \(a_N\ge a_{N-kj}a_{kj-10}\) for these sizes. Since \(kj-10\) is a positive fixed fraction of \(N\) asymptotically and \(a_m^{1/m}\to\infty\), the upper probability bound \(C^N/a_{kj-10}\) has \(N\)-th root tending to zero. This proves concentration at zero and the corresponding two-step and three-step ratio limits in the extended sense.

At each size every unflagged triangulation has between one and \(24N\) flag orbits. Passing from the flagged to the unflagged uniform measure multiplies any event probability by at most \(24N\), which preserves both concentration estimates. The exact finite-size moment identities use the flagged measure.

## The successive-size ratio in the infinite-rate case

Let \(P_n\) count physical faces between distinct tetrahedra and \(Q_n\) count edges at which a \(3\to2\) Pachner move is possible, on a random fully flagged one-vertex sphere of size \(n\). A face counted by \(P_n\) gives an ordinary bipyramid on two **parameter** tetrahedra. Replace this bipyramid with three tetrahedra around the opposite diagonal and retain every outside pairing, including pairings between its other boundary facets. The new edge is internal to the relative replacement. Flattening it recovers precisely the former two tetrahedra and marked face. This changes the size by one and preserves the true vertices and sphere. These inverse relative replacements extend all isomorphisms of the marked pairs in both directions, including a swap of the two sides. Thus they give an identity of inverse-automorphism masses. Since the total mass at size \(n\) is \(a_n/(24n)\),
\[
        \frac{a_n}{24n}\mathbb E P_n
          =\frac{a_{n+1}}{24(n+1)}\mathbb E Q_{n+1}.
\]
The \(n-1\) edges of any dual spanning tree give \(P_n\ge n-1\). [Native Pachner incidence count](counting-native-moves-on-all-one-vertex-spheres.md) · [Parameter bipyramids and identified outer faces](promoting-duals-by-vertex-preserving-pachner-moves.md#what-happens-to-a-two-edge-cut-in-one-flip)

When \(\lambda_1=\infty\), any fixed positive density of these collapsible edges has superexponentially small probability. To see this, a collapsible edge uses three distinct tetrahedra. Its three tetrahedra and all face neighbours occupy at most fifteen tetrahedra. They contain at most ninety physical edges. From \(Q_N\ge\epsilon N\) one can therefore choose \(j=\lfloor\epsilon N/100\rfloor\) collapsible edges whose supports neither meet in a tetrahedron nor are adjacent across a face. Take \(0<\epsilon\le1\), which suffices also for larger thresholds. Apply all the relative \(3\to2\) replacements, producing a one-vertex sphere of size \(m=N-j\). Each move introduces its own marked physical face in two new tetrahedra. The resulting subset of faces identifies all the reverse \(2\to3\) moves. Because the parameter supports are disjoint, these recover the original table with no order to specify. Identifications of outer edges or vertices are carried along by the untouched boundary pairings.

There are at most \(2^{2m}\) subsets of physical faces on any one reduced sphere. Forgetting the original flag for the reduction and restoring it afterwards costs at most \(24N\). Thus the probability is at most \(24N\,2^{2m}a_m/a_N\). As in the preceding section \(a_N\ge a_m a_{j-10}\) for large \(N\). Since \(j-10\) grows linearly in \(N\), the \(N\)-th root of the probability tends to zero. Boundedness \(Q_N\le 6N\) now gives \(\mathbb E Q_N=o(N)\). The incidence identity yields
\[
       \frac{a_{n+1}}{a_n}
         =\frac{n+1}{n}\frac{\mathbb E P_n}{\mathbb E Q_{n+1}}
         \longrightarrow\infty .
\]
Together with the finite-rate argument this proves \(a_{n+1}/a_n\to\lambda_1\) in the extended sense.

[Independent enumeration of all occurrence moments through five tetrahedra](verify_folded_leaf_moments.py)
