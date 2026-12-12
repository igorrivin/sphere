# Sparse equality witnesses for repeated birth-stage rows

A fixed pairing schedule allows the birth-stage construction to use an unidentified forest of true residue equalities. Each true edge can connect any two occurrences of the same class. A single material relation between two row windows can stand for many independent token equalities. There is an explicit sphere recording two complete window partitions at once in \(24q^2+8P\) tetrahedra for \(P\) rows and \(q\) possible words in each window.

## Retain one of two identical rows

Take \(P\) pairs and use the **same** two rows at every one of \(a\) stages. They start empty. Within a pair the [cut, exchange and insertion at a common gap](anonymous-sister-edges-read-growing-lists-without-initial-stocks.md) preserves equality of their two ordered lists of birth stages. It inserts the new stage at any prescribed ordinal, so the list after stage \(a-1\) is an arbitrary permutation of \(0,\ldots,a-1\). The two copies can be replaced in the count by a single row. Different pairs supply independent permutations. This changes the pairing schedule; the least-differing-bit rule for anonymous sister pointers from the butterfly is no longer asserted.

Write \(n=Pa\). Read residues modulo \(d\), where \(2\le d\le a\), and denote their multiplicities in a row by \(b_j\in\{\lfloor a/d\rfloor,\lceil a/d\rceil\}\). Every row has exactly \(a!/\prod b_j!\) distinct balanced residue words with equal-size fibres from the original permutations. Since \(a!\ge (a/e)^a\) and \(\prod b_j!\le\lceil a/d\rceil^a\), the \(P\) independent words form a stock of at least \((d/(2e))^n\). The material list that forgets every residue has no such entropy.

In the original butterfly calculation as well, the names of the \(d\) classes may be omitted **independently in each terminal row**. Guessing the names costs at most \(\log(d!)\) per row. More locally, class names in each consecutive block of \(b\) tokens can be supplied at total cost at most \(K\lceil a/b\rceil\log(d!)\) nats. Thus a globally shared hub for each residue is a stronger geometric target than the row-local equality partition, especially for \(b/d\to\infty\).

## A sparse relation with false positive pairs

Suppose that the output determines the positions in the \(P\) rows and a candidate graph on these \(n\) positions with at most \(D n\) edges. Assume that some unknown forest of \(\ell\) of its edges connects equal *actual* residues. For a fixed output with named positions, the number of compatible words is at most

\[
                            2^{Dn}d^{n-\ell}.
\]

Indeed, supply the forest as an edge subset and choose a symbol for each of its \(n-\ell\) components, including the isolated vertices. This overcounts because the words have specified multiplicities. Correct pairs may lie in different rows if the equality is in their actual common residue system. A forest confined to individual rows can also be interpreted with completely independent class names in the different rows.

If a fraction \(f\) of the balanced words has a sphere of size at most \(N\) with such a marked readout, then

\[
 \log\sum_{v\le N} S_v\ \ge\ \ell\log d+\log f-O_D(n+N)-\log(P!).
\]

Here row names are allowed to be unknown, orientations can be guessed in \(P\) bits, and finite simplex roles have \(O(N)\) bits. If equalities are implied by a short description rather than an explicit sparse graph, the same bound uses the log number of possible witness forests given that description in place of \(Dn\log 2\). For \(\log P=O(a)\), the row-name term is \(O(n)\). At linear volume, a mean achievable \(\ell\) with \(\ell\log d/n\to\infty\) on the full uniform population suffices: a fraction at least \(\mathbb E[\ell]/(2n)\) has at least half the mean. The correct edges and both endpoint colours can remain unknown to the sphere reader.

## A graph on rows can witness equal windows

Fix \(h\) disjoint windows of \(L\) positions in each row, at publicly known locations. For each window group the rows according to their entire word on that window. There are at most \(q=d^L\) classes. Within every nonempty class choose any path on its members. The union over the windows is a multigraph on the \(P\) anonymous rows. It has at most \(Ph\) edges and degree at most \(2h\). All edges of a given window form a forest with at least \(P-q\) edges. Expanding a window edge into the \(L\) comparisons of corresponding token positions supplies \(L\) *independent* equality constraints. Copies of one window forest lie on different ordinals; different windows have disjoint positions. Thus together they give at least

\[
                              h(P-q)L
\]

forest edges on the tokens. Any spanning trees can replace these paths if a degree bound is unnecessary. No exact partner or order inside an equal-window class is prescribed.

A sphere carrying just such a row graph as a marked minor suffices. Contract the marked connected branch sets and read the edge ports. The encoder may guess a window index on each edge at a cost of \(O(Ph\log(2+h))\) nats, even if the material graph has no edge colours. A bounded multiple of \(Ph\) possible edges, of which the indicated forests form an unknown subset, has the same order of hint cost. The positions inside the windows need no separate simplices in this decoding: once assigned to window \(j\), an edge yields all the corresponding comparisons. Other parts of the length-\(a\) words remain completely unobserved.

For example set \(P=2^a\), take \(d\to\infty\), and put \(L=\lfloor\log_d(P/a)\rfloor\), with \(\log d=o(a)\). Then \(q\le P/a\), \(L\log d=(1-o(1))a\log2\), and \(h\to\infty\) may grow arbitrarily slowly subject to \(hL\le a\) and \(h\log(2+h)=O(a)\). A host of size \(O(Pa)\) on a fraction \(\exp(-O(Pa))\) of the words would yield \(\Omega(hPa)\) in the logarithm of the sphere count. The bound follows by the preceding forest calculation with the explicit edge-window hint size. Only \(O(Ph)\) macro relations need material support. They can be chosen after seeing the words. For one window a path forest itself gives an unconditional genuine sphere host at size \(O(P)\): draw the disjoint paths in a disk, triangulate it with a bounded number of additional triangles per vertex, double to a two-sphere, and cone both sides. That one forest pays at most the order of the row-name loss.

## Two complete window partitions in a single sphere

For any two disjoint windows, let their two alphabets have the same number \(q\ge3\) of possible words. A row specifies some ordered pair \((i,j)\); let \(m_{ij}\) be its multiplicity. Start with the join of two simplicial \(q\)-cycles, with axis vertex names \(u_i,v_j\). The join is a PL three-sphere of \(q^2\) tetrahedra. Take its first barycentric subdivision. On the half of the edge \(u_i v_j\) from \(u_i\) to its barycentre place exactly \(m_{ij}\) new vertices. In each incident tetrahedron replace the old edge by this subdivided interval, taking the join with the opposite edge. Do this for every pair.

Each such half-edge has degree eight. The original edge is in four join tetrahedra; in each, the first two entries of a maximal barycentric flag are the specified row vertex and its cross-edge, followed by either of the two incident triangular faces. Further, every derived tetrahedron contains at most one such designated half-edge, since its flag has a unique original edge. The local substitutions therefore agree on shared faces and no two different pairs multiply each other's costs. They are ordinary edge subdivisions of the sphere. The exact final size is \(24q^2+8\sum_{ij}m_{ij}=24q^2+8P\).

Mark the two axis classes, the cross-edge paths between them and the inserted station vertices using fixed roles. Each station gives one anonymous row, with an actual path to its two axis vertices. Rows with the same first or second window are precisely those with the same corresponding vertex. Repeated ordered pairs give distinct stations; their temporary order along that one path may be forgotten. Here even the two complete window equivalence relations survive, with no prescribed ordering of the rows among their classes. For \(q\le\sqrt P\) the size is linear in the number of rows. At this scale the two windows together account for at most \(P\log P\) of the bit content in natural-log units. A third independent relation carried through these same row stations has a different geometry. For the related case in which each pair of values has one occurrence, the [Latin triple construction](latin-squares-as-triangles-in-spheres.md) gives the known three-shore comparison.

The [native verifier](verify_two_window_partitions.py) constructs arbitrary multiplicity tables with both empty and repeated entries, checks the exact size and the physical edge paths to both axes, and recognizes the resulting closed three-spheres.
