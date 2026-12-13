# Integrating the ranks of short receiver contacts

Let the variable input be the order \(\pi\) in which \(m\) independently numbered sources are used. The source numbers belong to the sphere's marked numerical register. The position \(p_v\) of source \(v\) in the input is hidden. Suppose a finished sphere with at most \(Cm\) tetrahedra and fixed finite cell roles supplies a graph \(G\) on the source numbers with at most \(Dm\) edges. One example of an edge is a marked triangle whose two opposite tetrahedron corners meet different numbered components after the specified centres are deleted. Repeated edges can be discarded. The inverse knows the candidate graph, with no chronology or correctness flag on any edge. It is enough to allow at most \(\exp(C' m)\) such readings per unmarked sphere, including roots, directions, and the roles used to form its edges.

For \(1\le t\le m\), retain those candidate edges \(vw\) for which \(|p_v-p_w|\le t\), calling the resulting graph \(G_t\). Write \(r(t)=m-c(G_t)\), counting isolated vertices among the connected components. Define
\[
  A(G,\pi)=\int_1^m r(t)\,\frac{dt}{t}.
\]
This integral is assessed on the input-output pair. A reader of the sphere never needs to determine the distances or evaluate the integral.

**Counting theorem.** Suppose a family of \(H\) input orders each has a sphere reading of the stated size with \(A(G,\pi)\ge a\). With \(S_N\) the number of unmarked sphere triangulations with \(N\) tetrahedra,
\[
 \log\!\sum_{N\le Cm} S_N
 \ \ge\ \tfrac12 a-\log(m!/H)-O(m).
\]
The constants are uniform for fixed size and reading bounds. In particular \(H\ge m!\,e^{-O(m)}\) and \(a/m\to\infty\) suffice. Dividing the cumulative count by \(1+\lfloor Cm\rfloor\) then gives unbounded roots along tetrahedron sizes. If the iterated-log hypothesis holds for every sufficiently large \(m\), it gives \(\log S_N=\Omega(N\log^* N)\) for every sufficiently large exact size \(N\) in the unrestricted problem. Here is a direct padding argument. A relative subdivision of one tetrahedron adds three tetrahedra by the interior stellar move. A second template adds seven: subdivide \(ABCD\) at \(P\), then \(ABCP\) at \(Q\), then apply the interior two-to-three move across \(ABP\) between \(QABP\) and \(DABP\). The new edge \(QD\) was absent. Both templates keep all four boundary triangles. Every integer at least twelve is a combination of three and seven. Take \(m=\lfloor N/(2C)\rfloor\), select a size \(n\le Cm\) realizing the cumulative lower bound up to a factor \(1+\lfloor Cm\rfloor\), and pad a single original tetrahedron from \(n\) to \(N\) by these templates. In the final object a finite palette can mark the replacement's tetrahedra, its interior face pairings and its four ordered boundary faces with their corner maps. Replacing this marked parameter ball by one tetrahedron recovers the input even if the original boundary had face identifications. Forgetting all these marks costs at most \(e^{O(N)}\), which preserves the iterated-log rate.

To prove the theorem, give an edge of gap \(d\) the weight \(\log(m/d)\). Run Kruskal's algorithm in increasing gap order, arbitrarily breaking ties. For every \(t\), the chosen edges of gap at most \(t\) form a maximal forest of \(G_t\) and have exactly \(r(t)\) edges. Integrating their indicators gives the identity
\[
 A(G,\pi)=\max_{F\subseteq G\ {\rm forest}}
         \sum_{vw\in F}\log\frac{m}{|p_v-p_w|}.
\]
It also explains why edges closing cycles need no separate charge.

Fix one possible output graph. Give every vertex an independent uniform position \(X_v\) in \(\{1,\ldots,m\}\), allowing ties temporarily. Given a parent at any value \(x\), its child's half-moment satisfies
\[
 \mathbb E\sqrt{\frac m{\max(1,|X_v-x|)}}
 \ \le\ \frac{1+2\sum_{k=1}^{m-1} k^{-1/2}}{\sqrt m}\ \le\ 5 .
\]
Successively remove leaves of a fixed forest and condition on all remaining positions. The expected product of its edge factors is at most \(5^{|F|}\). All the positions are distinct with probability \(m!/m^m\ge e^{-m}\). Conditional on this event their order is a uniform permutation. Markov's inequality and a union bound over at most \(2^{Dm}\) forests give
\[
  \Pr_{\pi}\{A(G,\pi)\ge a\}
       \le e^m 2^{Dm}5^m e^{-a/2}.
\]
This bounds the number of compatible permutations for each candidate graph. Multiplication by the possible readings per sphere proves the result even when the construction selects a different graph for each input. A small set of frequently chosen edges sharing many endpoints is treated by the same leaf calculation.

The leading coefficient can approach one. For \(0<\theta<1\) the same leaf estimate with exponent \(\theta\) is at most \(1+2/(1-\theta)\), by summing \(k^{-\theta}\). If \(a\ge2m\), take \(\theta=1-m/a\). The resulting bound is
\[
 \log\!\sum_{N\le Cm}S_N
 \ \ge\ a-\log(m!/H)-O\!\bigl(m\log(1+a/m)\bigr).
\]
Thus when \(a/m\) diverges and the stock loss is \(O(m)\), the counting estimate retains \((1-o(1))a\).

## A gain with ordinary bounds at every individual scale

Suppose one sphere per input on the stated factorial stock gives, for \(j=1,\ldots,L\),
\[
   r(m e^{-2^j})\ \ge\ c\,m/2^j ,
       \qquad 2^L\le\log m.
\]
Using \(s=\log(m/t)\), integrate on each interval \(2^{j-1}\le s\le2^j\). Monotonicity contributes at least \(cm/2\) per interval. Taking \(L=\lfloor\log^*m\rfloor\) for sufficiently large \(m\) yields \(a=\Omega(m\log^*m)\). The hypothesised rank times \(\log(m/t)\) is only of order \(m\) at each displayed scale. The simultaneous distribution of contacts across the scales supplies the growth. Each sphere may expose different edges and may contain linearly many irrelevant candidate edges. A single fixed window is also covered: \(r(w)\) independent contacts at temporal distance at most \(w\) contribute at least \(r(w)\log(m/w)\).

## Combining relative contacts with known job positions

A receiver can also compare an unknown source to a site whose chronological position is fixed by the protocol. This includes the latest low-to-high receipt when the low sources are processed in prescribed order. Permit edges from source \(v\) to a specified clock position \(a\), with gap \(\max(1,|p_v-a|)\). Conflate all fixed clock sites into one root for the graph rank, retaining the individual \(a\) on each edge when measuring its gap. Parallel edges are allowed. At threshold \(t\), each connected component of sources contributes its size minus one, plus one if it has any edge to a clock position within that threshold. This is precisely the rank in the graph with all clock sites contracted.

Kruskal's identity and both probability estimates hold unchanged with this rank. In a forest, every tree away from the new root has the earlier leaf proof. Orient the tree containing the root outwards and integrate its nonroot positions from the leaves up. When a remaining leaf has parent equal to the root, the clock value on that individual edge is deterministic and the same uniform half-moment bound applies. This permits the terminal absolute contact and an older comparison between two unknown high sources to earn independent credit in the same reading. The input protocol and material marks must specify the clock positions; any extra freedom in assigning them is charged in the number of readings.

## Charging a physical search for a contact

A reading can also assign every unordered source pair a weight \(0\le w_{uv}\le1\), even on a complete graph, provided \(\sum w_{uv}\le Dm\). These weights must come from the marked sphere. For a forest of positive-weight edges set
\[
 B(G,\pi)=\max_F \sum_{uv\in F}\left(\tfrac12\log\frac m{|p_u-p_v|}+\log w_{uv}\right),
\]
where the empty forest is allowed. Inputs for which \(B\ge b\) give
\(\log\sum_{N\le Cm}S_N\ge b-\log(m!/H)-O(m)\).
Indeed the exponential of the maximum is at most the sum of the products over forests. In the independent-position model, the leaf estimate bounds its expectation by
\[
 \sum_{F\ {\rm forest}}5^{|F|}\prod_{e\in F}w_e
 \ \le\ \prod_e(1+5w_e)\le e^{5Dm}.
\]
Condition again on distinct positions. Equivalently, assign a positive-weight edge the effective gap \(|p_u-p_v|/w_{uv}^2\). Half of the same rank integral, now using effective gaps and omitting gaps greater than \(m\), equals \(B\).

For example, form the graph of surviving material components joined by opposite corners of a triangular face. At each numbered component start a simple random walk, continuing at each step with probability one half and stopping otherwise. At an isolated vertex stop immediately. Give the unordered pair of distinct numbers \(u,v\) the smaller of one and the sum of the two probabilities of finishing at the other numbered component. The total weight is at most \(m\). Any path of length \(l\) between these components through nonisolated vertices gives weight at least \(2^{-l-1}\prod_{i=0}^{l-1}\deg(v_i)^{-1}\). Thus indirect contacts may contribute at every scale, paying the log of the search cost along the path. An inverse may use the whole weighted graph without choosing the right material routes. The component labels, the graph rule and any colours used to form it are all charged in the reading bound.

## Restricted permutation families and group actions

The same counting argument works with a smaller inventory than the full permutation stock. Suppose source \(v\) has a fixed allowed set \(B_v\) of positions, of size \(b_v\). For a directed material comparison \(u\to v\), let the reading give a probability law \(K_{uv}(y\mid x)\) on \(B_v\) for each possible position \(x\) of \(u\). For example, a material comparison may specify that the destination is one of \(q\) distinct images of the parent's position under known group elements. Give those images in \(B_v\) equal probabilities. All allowed sets and transition rules must be fixed by the input family or recoverable within the same reading budget.

Take any directed forest whose edges run from parents to children, with at most one parent per vertex. For an input, its score is the sum of \(\log(b_v K_{uv}(p_v\mid p_u))\) on its edges. A component can also start from one fixed clock site. With a linear-size graph of possible comparisons, a uniform lower bound \(b\) on the best forest score over \(H\) feasible orders gives
\[
  \log\!\sum_{N\le Cm}S_N
      \ \ge\ b-\log\!\left(\frac{\prod_v b_v}{H}\right)-O(m).
\]
In fact draw positions independently and uniformly from their individual sets, allowing repeated values. For a fixed parent location, averaging \(b_v K_{uv}(X_v\mid X_u)\) over its child gives exactly one. Integrating all the leaves shows that the exponential of a fixed forest's score has expectation one. The maximum over the possible directed forests has exponential moment at most their number, which is \(e^{O(m)}\). Every feasible permutation has product probability exactly \((\prod_v b_v)^{-1}\); no estimate of the probability that independent draws are distinct is needed. The same proof handles the weighted candidate graph by adding \(\log w_e\) per selected edge. Thus a genuine group comparison with \(q\) surviving alternatives earns \(\log(b_v/q)\) even when the correct group element is completely ambiguous. This version gives no credit for selecting a sparse input stock unless its allowed sets reduce the displayed inventory loss.

## What the sphere construction supplies

The padded receiver operation produces a physical face whose opposite corners read two earlier high sources. In the completed three-job constructions the same reading survives the next crossing on two different permutations of one input stock. Such a face supplies one candidate edge even if its position in the original job list and its orientation are forgotten. A single edge contributes at most \(\log m\). The all-size numbered guard supplies a linear-size set of intrinsic endpoint names. Obtaining the simultaneous rank profile on a sufficiently large inventory is the remaining geometric requirement. [Numbered guard](unequal-cyclic-sphere-books-and-a-numbered-guard.md) · [Padded crossing](padded-transverse-bridge-for-crossing-receiver-pairs.md) · [Related partial-chord criterion](genus-of-a-partially-retained-chord-matching.md)
