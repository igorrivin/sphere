# The sphere-growth question persists in every superlinear linking range

Let \(S_n\) count unlabelled generalized \(n\)-tetrahedron triangulations of \(S^3\). Let \(L_d(T,H)\) count distinct **sets** of \(d\) positive integers at most \(H\) that occur as the absolute linking numbers of a single unknot with the components of a \(d\)-component unlink in a triangulated \(S^3\) of size at most \(T\). Both the probe and the data circles must be edge subcomplexes. The unlink disks need not be retained in the triangulation. Component order, orientations, the embedding of the link, the branching map and the mesh are all forgotten in the numerical count.

There is an absolute \(C\) with the following property. Fix **any** function \(f(d)\to\infty\). The constant \(C\) is independent of \(f\). Then

\[
 \limsup_n S_n^{1/n}=\infty
 \quad\Longleftrightarrow\quad
 \lim_{d\to\infty} L_d(Cd,\lfloor d f(d)\rfloor)^{1/d}=\infty .
\]

If the sphere rate is finite, these linking sets have an exponential bound at every fixed linear volume budget. For a bounded multiplier \(f\le A\), there is an unconditional exponential bound regardless of volume, since there are at most \(\binom{\lfloor Ad\rfloor}{d}\) possible sets. Thus one may take, for example, \(f(d)=\max(1,\log^*d)\). At that range even the full numerical alphabet has logarithmic count per receiver at most \(1+\log f(d)\). The theorem transfers divergence without assigning it any particular speed. Establishing either growth alternative in this range would settle the unrestricted sphere problem.

## Independent permutation blocks share a single probe

Suppose \(h\) independently chosen permutations on \(k\) letters are each supplied by a ball with two ordered boundary banks and \(k\) proper strands, of sizes \(t_1,\ldots,t_h\). Their internal knot types can be arbitrary. Put \(d=hk+r\), \(0\le r<k\), with \(h\ge1\), and append an identity block of length \(r\) if \(r>0\). There is a sphere of size

\[
                       O\!\left(d+\sum_{b=1}^h t_b\right)
\]

whose linking set has one element per global output slot \(j\in[1,d]\). Its value is

\[
                        (k+1)j+i_j,\qquad 1\le i_j\le k,
\]

where \(i_j\) is the local input rank matched to \(j\) in its block. All values are distinct and positive. Division by \(k+1\) recovers \(j\) and \(i_j\) from the unlabelled set. The range is at most \((k+1)d+k\). The big-\(O\) constant is absolute.

Use one sorted register with rim weights \(1,\ldots,k\) on the input of each full block, and one of length \(r\) on the partial block. Use only **one** sorted register on the output side, with the full list \(1,\ldots,d\). Its axis is replaced by a zero-framed cable of longitudinal winding \(k+1\) and meridional winding one. Its new axis is an unknot linking rim \(j\) by \((k+1)j\). The linear-size register, conversion from the visible surface framing to the zero framing in \(O(d)\) cells, and winding cable in \(O(k+1)\) additional cells are the same as in the [quadratic single-block construction](quadratic-unordered-linking-numbers-for-permutation-ports.md). In particular the framing cost is paid once on the global register.

Here are details of the simultaneous placement. Boundary-connect-sum the input selector balls end to end in the block order, using ports away from all rims and their front access strips. Reserve a left and right escape to a short return arc of each local probe. Connect-sum the successive local probes in their separate summands, leaving one outward escape for the global probe. The extra return sections and connecting necks cost a constant times the sum of the register sizes. Each summing sphere meets the joining band in one cross-section. With the final sum to the global probe this produces one unknot. The bank strips at the fronts concatenate to a single ordered bank with \(d\) ports. Another description of these sums is to open a small arc on each escaped probe and concatenate the resulting one-strand summands along an exterior strip.

Place the \(h\) tangle balls and the possible identity tangle side by side, joining along boundary disks disjoint from the banks. Their ordered input and output banks concatenate. One boundary connection per seam and a linear-size boundary collar suffice. Equivalently, each individual bank can first be exchanged for the standard disk with the specified ordered diameter. Cut the bank along its diameter and interpolate each half-disk chart by coning the boundary of a disk prism, matching sides. The cost is linear in the supplied boundary plus its number of terminals. This prevents any charge for a permutation of different blocks. Join the combined bank to the two selector banks as in the single-block construction. All extra collars and escape arcs can use the outside of these balls.

Connect a source rim to its assigned output rim by an oriented band along its tangle strand and the two private access arcs. Disjoint relative tubes of the supplied arcs have total size linear in their mesh. Each receiver has homology class equal to the sum of the two old rim classes in the complement of the probe. In each selector the nested rim circles have disjoint spanning disks pushed behind their access intervals. All connecting bands leave on the other side, and disks in different selector balls are disjoint. For each pair the union of its two disks and band is an embedded disk. These disks are mutually disjoint, even for knotted tangle strands. They can intersect the probe. This proves the asserted unlink condition. [Disk and band construction](permutation-ports-in-one-alexander-polynomial.md)

## Counts at every sufficiently large arity

The [injective two-bank encoding](free-permutation-tangles-with-three-crossings-per-strand.md) sends the \(S_n\) input spheres to different permutations at exactly \(k=29n+1\), each with an actual tangle of size at most \(C_0 n\). Insert any such input at each of the \(h=\lfloor d/k\rfloor\) full blocks. For a single absolute \(C\), all \(d\ge k\) satisfy

\[
 L_d(Cd,(k+1)d+k)\ \ge\ S_n^{\lfloor d/k\rfloor}.
\]

Fix \(n\) before taking \(d\) large. Eventually \(f(d)\ge k+2\), including along all nonmultiples of \(k\). This proves

\[
 \liminf_{d\to\infty}L_d(Cd,\lfloor df(d)\rfloor)^{1/d}
       \ \ge\ S_n^{1/(29n+1)} .
\]

Taking an unbounded sequence of input rates proves the forward implication, with a genuine limit to infinity for the output. No growth estimate on how soon \(f(d)\) passes a prescribed value is used.

Conversely every such reading on a given \(t\)-tetrahedron sphere can be specified by assigning three roles to its at most \(6t\) edges, for the probe, the receiver union, and the unused edges. An embedded union of circles determines its components and its absolute linking numbers. Consequently

\[
 L_d(T,H)\le \sum_{t\le T} 3^{6t}S_t
\]

for every range and budget. A finite exponential sphere bound therefore gives a finite exponential bound at \(T=Cd\). This last implication also shows that an arbitrarily small divergence in the logarithmic count per receiver at linear volume is sufficient for the sphere lower bound.

There is also an injective comparison at enlarged volume. Mark the link edges with their two roles. The [recoverable role encoding](two-letter-linking-comparators-for-words-on-parallel-heegaard-levels.md#a-lower-inventory-for-unmarked-spheres) produces an unlabelled sphere of size at most \(C'T\) from which the entire marked graph is recovered. Choosing one realization per numerical set gives \(L_d(T,H)\le\sum_{t\le C'T}S_t\), uniformly in \(d,H\).

## Reading the same inputs from cyclic subgroup homology

With another absolute linear volume constant one can replace the entire link by a single edge knot, and observe only the rational first Betti numbers of the characteristic cyclic-cover subgroups of its exterior group. For **every** \(f(d)\to\infty\), indices through \(\lfloor df(d)\rfloor\) suffice for the same divergence equivalence. Here \(d\) is the size parameter of the construction; the output sphere carries just one knot.

In the block construction the preferred longitude of each receiver is visible in its disk boundary collar, using the two sorted rim collars and the sides of its connecting band. All such collars together have linear cost in the supplied meshes. Replace each receiver tube by a fixed trefoil exterior with meridian and preferred longitude exchanged. The simultaneous unlink property preserves the ambient sphere. The former observer becomes the edge knot. For a receiver weight \(a\), its contribution to \(b_1(X_\ell)-1\) is \(2g\,\mathbf1_{\{6\mid \ell/g\}}\), with \(g=\gcd(a,\ell)\) and \(X_\ell\) the cyclic cover of the knot exterior. Divisor inversion and descending subtraction recover every weight at most \(H\) from the Betti numbers for \(\ell\le6H\). These local replacement, cost and inversion statements are proved in the [trefoil construction](permutation-ports-in-one-alexander-polynomial.md). They apply equally to the present multiple source banks because their disk collars remain disjoint.

Use the block inequality with the diverging multiplier \(f(d)/6\). Distinct block choices now give different Betti profiles at the claimed index horizon. In the reverse direction a single marked edge knot determines its whole profile, and specifying the subset of edges costs at most \(2^{6t}\) on a fixed \(t\)-tetrahedron sphere. The unconditional linear-range counting bound for *sets of distinct linking integers* above concerns that numerical invariant specifically.
