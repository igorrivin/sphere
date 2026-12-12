# Two ternary marks for reading knot partners through a linear operator

There are \(m\) ordered red and \(m\) ordered green sites. An original matching is \(v=\pi(i)\). Let \(\Pi\) act on columns by \((\Pi x)_{\pi(i)}=x_i\). Work over \(\mathbb F_3\). A sphere reading supplies a \(2m\)-square matrix \(D\), indexed by the two *separately* known banks. Assume the graph of the hidden bijection,
\[
             W_\pi=\{(x,\Pi x):x\in\mathbb F_3^m\},
\]
is invariant under \(D\). This permits mixing and cancellation between the banks. The decoder can multiply by the public \(D\) without knowing any partner.

Write \(b(D)\) for the number of nonconstant invariant factors of \(D\) over \(\mathbb F_3\). Suppose an \(e^{-Am}\) fraction of the \(m!\) matchings have such readings at size at most \(T\), with \(b(D)\le b\) and at most \(e^{A'T}\) original readings per sphere. Then for absolute constants in the error apart from \(A,A'\),
\[
 \log\sum_{n\le T} S_n\ \ge m\log\!\left(\frac{m^2}{m+C b^2}\right)-O(m+T).
\]
The same bound holds if only the restriction to \(W_\pi\) has at most \(b\) invariant factors. At \(T=O(m)\), any \(b=o(m)\) on that fraction suffices for an unbounded root rate along the resulting sizes. Taking \(b\le m\exp(-c\log^*m)\) suffices for the iterated-log margin. If the restriction is cyclic, **one shared ternary value at each matched pair recovers the whole matching**.

## An operator from the primitive linking comparisons

For the two indexed probe and limb families, let \(A,B,C,D_0\) be the four registered linking blocks. Put \(a=A-A^\mathsf T\), \(f=C-B^\mathsf T\), \(H=D_0-D_0^\mathsf T\), and \(S_{vw}=\operatorname{sgn}(v-w)\), including zero on the diagonal. The primitive comparison identity after antisymmetrizing is
\[
 S_{vw}=a_{ik}+f_{iw}-f_{kv}+H_{vw},
 \qquad v=\pi(i),\ w=\pi(k).
\]
The diagonal identity holds by cancellation. This identity gives the following operator, even if it holds only modulo three:
\[
       D=\begin{pmatrix}a&f\\ f^{\mathsf T}&S-H\end{pmatrix}.
\]
Indeed for \(y=\Pi x\) the red result at \(i\) is \(\sum_k(a_{ik}+f_{i,\pi(k)})x_k\). The green result at \(v\) has coefficients \(f_{kv}+S_{v,\pi(k)}-H_{v,\pi(k)}\), identical at the true partner. The restriction written in red coordinates is \(P=a+f\Pi\). The entire matrix \(D\) is determined by the reading. The sign equality and material registration of the four blocks are geometric inputs. [Original primitive identity and the symmetric-block count](a-symmetric-green-linking-block-bounds-the-unknown-pairings.md) · [Modular surface comparison](surface-genus-and-sparse-failures-in-green-linking-comparisons.md)

Choose a red seed vector \(x\) and give its green partner the same ternary value. For every \(k\), the red and green entries of \(D^k(x,\Pi x)\) agree at matched sites. On the red bank these entries form \(P^k x\). Repeated multiplication uses precisely the same sphere reading. Along the native fixed-knot comb two shared ternary digits fit in the 224 states of a surviving contact if those slots are free and the measured operator is independent of the inscription. More generally, the counting argument can grant both banks their seed vectors as auxiliary guesses. Two seeds cost at most \(3^{4m}\) guesses over both banks, already included in \(O(m)\). This version requires no unused physical slots. Neither version assumes that numerical green ranks become intrinsic to the capped comb merely by unwelding. [Native contact states and recovered target order](keeping-every-matched-edge-in-the-fixed-knot-sphere-cover.md)

In the cyclic case choose a cyclic vector \(x\) for \(P\). Its first \(m\) iterates form a basis, so the \(m\) rows of the matrix with columns \(x,Px,\ldots,P^{m-1}x\) are distinct. Match the identical rows across the two banks. The encoder may choose \(x\) after seeing the input. The reader only needs the matched ternary marks and \(D\).

## Collision count, including repeated invariant factors

For two different red coordinates \(i,j\), put \(v=e_i^\mathsf T-e_j^\mathsf T\) and let \(r\) be the dimension of the span of \(v,vP,\ldots\) on the row space. Equivalently \(r\ge1\) is the degree of the unique monic polynomial of least degree annihilating \(v\). With one uniform seed, the two coordinate signatures agree in all powers exactly when the seed lies in the annihilator of that span. Its probability is \(3^{-r}\). With two independent seeds it is \(3^{-2r}\). Powers from zero to \(m-1\) suffice by Cayley–Hamilton.

If \(P\) has at most \(b\) invariant factors, the row kernel of \(g(P)\) has dimension at most \(b\deg g\) for each nonzero polynomial \(g\). On a cyclic block with invariant factor \(h\), the kernel has dimension \(\deg\gcd(g,h)\), as follows directly by multiplication in \(\mathbb F_3[t]/(h)\). The bound using \(b(D)\) follows even without finding the invariant factors of the restriction: the column kernel on the invariant subspace injects into the column kernel on the full space, and row and column nullities agree.

For fixed monic \(g\) of degree \(r\), declare \(i\sim j\) if \((e_i^\mathsf T-e_j^\mathsf T)g(P)=0\). In a class of size \(c\), the \(c-1\) differences from one representative are independent. Different classes have disjoint coordinate supports. Thus \(\sum(c-1)\le br\), and at most \(\binom{br+1}{2}\) unordered pairs can have this \(g\) as their minimal annihilator. There are \(3^r\) monic polynomials of that degree. The expected total number of colliding unordered pairs is at most
\[
     \sum_{r\ge1} 3^r 3^{-2r}\binom{br+1}{2}
     =\frac{3}{4}b^2+\frac{3}{8}b.
\]
For each successful input choose two seeds at or below this expectation. If the resulting joint signature classes have sizes \(s_1,\ldots,s_k\), then \(\sum s_i^2\le m+3b^2/2+3b/4\). Matching inside these classes allows at most \(\prod s_i!\) assignments. Weighted arithmetic–geometric mean gives
\[
         \prod s_i!\le \prod s_i^{s_i}
              \le \left(\frac{\sum s_i^2}{m}\right)^m .
\]
Count all valid marked readings and divide the number of successful inputs by this bound. The inequality \(m!\ge(m/e)^m\) proves the claimed estimate. The estimates apply to a subsequence of widths as stated. If they hold at all large dyadic widths with linear volume, the sphere-word padding gives the corresponding all-size iterated-log bound. [Padding in the sphere census](marking-budget-for-iterated-log-sphere-growth.md)

## Shared subsets for sparse row differences

There is also a test that only uses one matrix multiplication per chosen subset, and works over any abelian group in the summed comparison identity. It can succeed for operators with many invariant factors. For a true assignment let \(P_{ik}=a_{ik}+f_{i,\pi(k)}\), and let \(d(i,j)\) be the number of positions where these two rows differ. Pick a positive integer \(s\). Independently give each matched coordinate \(k\) a uniform label \((c_k,z_k)\in[s]\times\{0,1\}\) on both banks. For each bucket \(c\) compute the comparison sums for the mask \(c_k=c,\ z_k=1\). The red and green vectors of \(s\) sums agree at every true pair by the comparison identity. If only the primitive link lists are present, their linkings provide these numerical sums.

For two distinct red rows, distribute their \(d\) differing entries among the \(s\) buckets. In each occupied bucket fix all but one of the bits on nonzero differences. At most one setting of that bit gives a zero difference in the group, so conditional on the bucket assignments the collision probability is at most \(2^{-K}\) where \(K\) buckets are occupied. Its expectation is the chance all \(d\) independent bucket draws land in a random half-probability subset of \([s]\), and hence is at most
\[
  2^{-s}\sum_{h=0}^s\binom sh (1-h/s)^d
       \le \big[(1+e^{-d/s})/2\big]^s.
\]
For \(d\ge s\) this is \(\exp(-\kappa s)\) with \(\kappa=\log(2/(1+e^{-1}))>0\). Consequently if the fraction of ordered pairs, including the diagonal, with \(d<s\) is at most \(e^{-\kappa s}\), there is a label choice giving \(\sum s_i^2\le 2m^2 e^{-\kappa s}\) for the signature classes. For any input-independent decoding rule, all possible auxiliary label lists on two banks have at most \((2s)^{2m}\) possibilities. This yields
\[
       \log\sum_{n\le T}S_n\ge m\big[\kappa s-2\log(2s)\big]-O(m+T)
\]
under the same successful-fraction and reading hypotheses. Thus even \(s\) of order \(\log^*m\) separated entries suffice on almost all row pairs, with the exceptional proportion specified above. This trades growing colouring guesses for an estimate that only requires sparse profile separation. The two-ternary-seed result uses a fixed alphabet and a condition on a matrix computed without the matching.

A [positive-fraction rank test](a-positive-fraction-of-distinct-prefix-profiles.md) handles a single long invariant part among many short ones. The [finite-field checks](verify_ternary_partner_orders_and_rank_repairs.py) cover matched seeds and the ranks of differences of order matrices.
