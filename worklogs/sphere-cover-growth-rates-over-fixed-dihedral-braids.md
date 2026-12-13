# A family of fixed branch links with explicitly divergent sphere-cover rates

For each integer \(t\ge1\) fix one braid closure \(K_t\) with \(t+4\) strands and \(52(t+1)+28\) crossings. There is an explicit subfamily of its degree-\(D\) covers \(S^3\to S^3\) whose cardinality \(a_t(D)\) satisfies
\[
 a_t(D)\sim c_t\lambda_t^D\quad(D\to\infty),\qquad
 \lambda_t^4=(1+1/\lambda_t)^t,\qquad
 \lambda_t\sim\frac{t}{4\log t}\quad(t\to\infty).
\]
Here \(c_t>0\). Each cover has full symmetric monodromy, every component of its actual ramification link is an unknot, and its anonymous absolute linking matrix recovers the input. The target link stays fixed throughout the first limit. The rate formula counts the constructed subfamily. It gives a lower bound for all sphere covers of that link. [Linear braid and access charts](dihedral-rotations-join-arbitrary-reflection-pairs-in-sphere-covers.md) · [Two-leaf construction for arbitrary graphs](arbitrary-graphs-from-grouped-dihedral-gates-in-sphere-covers.md)

## One private sheet records two incidences

Start with the alternating path on \(m=2h+1\) central sheets in path order \(0,\dots,2h\), with \(m\ge5\) and \(m>t\). The matching \(A\) pairs \(2j,2j+1\) for \(0\le j<h\). The matching \(B\) pairs \(2j+1,2j+2\). Write \(C=AB\) (apply \(B\) first). Keep one calibration leaf at each central sheet using the meridian \(Z\). Use phases \(0,\ldots,t\), whose based tests see \(r_i=C^iAC^{-i}\). Associate to strip \(j\) the representative \(2j\). An incidence at \((i,j)\) creates a **single** new sheet exchanged with \(u=C^i(2j)\) by \(X_i\). Within a phase the chosen strips are distinct. There is only one selected end of each tested reflection pair. Over a fixed strip the slots for different phases are distinct since \(C\) is an \(m\)-cycle.

Use the eight full turns at \(Z,A\) and \(Z,B\), the eighteen at \(Z,X_i\), and **three** full turns at the conjugated \(A,X_i\) test. The same two packet sweeps as in the original braid use the number of phases in place of the path length. Each test adds two elementary crossings to the previous two-turn test. This gives the stated word depending only on \(t\). On a tested orbit the restricted sheet graph is a three-sheet path with one \(A\) and one \(X_i\) edge. The three turns give one full turn of the two marks in this disk. An untested transposed pair has a two-sheet disk with just its one \(A\) mark. Its odd boundary power induces the deck swap inside the collar and fixes the mark. Both types preserve their based meridians. The lifts fix the exterior of their supporting disks and the outer page boundary. The full sheet graph is a tree, so its connected orientable page has Euler characteristic one and is a disk. Closing the two disk open books with the time meridian fills both to spheres. A page-boundary degree of \(D\) and time degree one give the usual unbranched extension across the binding.

Every ramification point returns individually. Its closure is a winding-one section in the disk mapping torus, trivialized relative to the outer boundary. As a single strand it is isotopic to a constant section, hence unknotted in the filled sphere. The calibration gives a weight-two triangle on \(Z_v,Z_{v+1},P_v\) for each consecutive pair of path vertices. Each incidence adds one component linked with weight six to \(Z_u\) and weight one to \(P_{2j}\). All other weights between distinct components are zero. In the transported comparison chart each local rotation gives exactly its number of full turns to the pair inside it. A loop in its disk has zero winding about any exterior mark. Transport to a chart and back cancels in the linking calculation because both marked points return individually.

The weight-two triangles form a path; its internal articulation vertices give the internal slots. A weight-one entry identifies an \(A\) triangle, fixes the alternation, and orients the path from its \(A\) end. A terminal slot used as a slot is identified by weight six. An unused terminal slot makes the same reading for either residual end choice; the triangle index already specifies any strip used there. The chain length recovers \(m\). Each extra component specifies the slot \(u\) and strip \(j\) through its two different weights. There is a unique phase \(0\le i<m\) with \(u=C^i(2j)\). This inverse uses only the anonymous matrix.

## Exact count over one target

At phase zero use precisely strip zero; require each of the \(t\) other phases to contain at least one incidence. In particular every designated strand is branched and the actual branch locus is the same \(K_t\) at every degree. Put \(h_0=\max(2,\lceil t/2\rceil)\). With \(s\) incidences including the reserved one, \(D=2m+s\), and the generating function is
\[
 \sum_D a_t(D)z^D=\sum_{h\ge h_0}z^{4h+3}\big((1+z)^h-1\big)^t.
\]
At fixed \(h\), the free nonempty subsets of strips at each of the \(t\) phases can be chosen independently. The matrix inverse distinguishes choices even across different \(h\).

The sheet group is transitive by the tree. A block containing a central and an outside sheet is invariant under \(C\) because it meets its image at that fixed outside sheet. It contains the whole centre. Every \(X_i\) fixes some central sheet, so leaves the block invariant and brings in all its private leaves. Now \(Z\) fixes a private leaf and brings in the calibration leaves. Hence any proper block meeting the centre is contained in it. In a nontrivial block system, the block of the reserved central endpoint would contain another central sheet fixed by \(X_0\). The singleton transposition \(X_0\) would have to preserve the block while carrying its endpoint out of the centre. This proves primitivity. The graph of the conjugates of this transposition is connected by primitivity, and edge transpositions of a connected graph generate the symmetric group. Thus these are distinct conjugacy classes of maximal index-\(D\) subgroups of the common exterior group.

For the asymptotic, expand the power in the series. The summand with exponent \(k\) in the binomial expansion gives a signed multiple of
\[
 z^3\frac{P_k(z)^{h_0}}{1-P_k(z)},\qquad P_k(z)=z^4(1+z)^k,\quad 0\le k\le t.
\]
The unique smallest positive pole \(r\) occurs at \(P_t(r)=1\), and is simple. For \(|z|=r\), equality in \(|1+z|\le1+r\) forces \(z=r\). All \(k<t\) terms are analytic on the closed disk. Consequently \(a_t(D)\sim [r^2/P_t'(r)]r^{-D}\), also at nonmultiples of four. With \(\lambda_t=1/r\), the logarithmic equation is \(4\log\lambda_t=t\log(1+1/\lambda_t)\). It first implies \(\lambda_t\to\infty\), then \(\lambda_t\log\lambda_t\sim t/4\), giving the asserted equivalent.

There is a separate diagonal estimate with a common cycle profile at every branch value. Use all \(m\) phases, one fixed incidence at phase zero and exactly \(q=\lfloor\log m\rfloor\) at each other phase. Now \(D=2m+1+(m-1)q\) and the count is \(\binom{h}{q}^{m-1}\). The elementary bounds \((h/q)^q\le\binom hq\le(eh/q)^q\) yield
\[
 \log\#=D\log D-2D\log\log D+O(D).
\]
Within the one-leaf incidence scheme the same diagonal family attains the optimum even through the linear term:
\[
 \log\#=D\big(\log D-2\log\log D-1-\log 2+o(1)\big).
\]
Indeed \(\log\binom{h}{q}=q(\log(h/q)+1)+O(\log(q+1)+q^2/h)\) by Stirling's formula. The fraction of sheets spent on the variable incidences is \(1-2/q+O(q^{-2}+1/m)\), and \(\log D/q\to1\). Conversely, at any given \(m,D\) there are at most \(\binom{mh}{D-2m}\) choices of the incidence subset across all phases. Put \(x=(D-2m)/m>0\). Its log divided by \(D\) is bounded by
\[
 \frac{x}{x+2}\left(1+\log\frac{D}{2x(x+2)}\right).
\]
Differentiation places its maximum at \(x(x+2)e^x=D/2\), where its value is \(x(x+1)/(x+2)\). Here \(x=\log D-2\log\log D-\log2+o(1)\). Summing over at most \(D\) possible path lengths costs only \(O(\log D)\) in the logarithm. The common-profile lower estimate attains this expansion along its specified degrees.

The leading coefficient one is maximal for simple disk-page covers with \(O(D)\) specified downstairs branch values. Indeed their transposition sheet graph is a tree on \(D\) vertices, since its edges count the total ramification deficit \(D-1\). Its edge colours specify the individual based meridians up to simultaneous relabelling of the sheets. With \(b\) values there are at most \(4^D b^{D-1}\) such trees, by choosing a rooted plane tree and colouring its edges. For a fixed braid the possible time permutations form, if nonempty, a coset of the centralizer of the transitive page action. Its size is at most \(D\), since a commuting permutation is determined by the image of one sheet. Filling along the prescribed meridian introduces no additional choices for a fixed exterior cover. This upper estimate concerns the disk-page construction.

[Labelled Artin replay, anonymous decoding and fixed-target degree counts](verify_one_leaf_dihedral_incidence.py) · [Relation to tetrahedron growth](fixed-dihedral-cover-matrices-and-unmarked-sphere-growth.md)
