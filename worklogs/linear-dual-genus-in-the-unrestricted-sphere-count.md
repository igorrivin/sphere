# The sphere-counting problem on bipartite duals of linear graph genus

Write \(S_n\) for the unlabelled generalized triangulations of \(S^3\) with \(n\) tetrahedra. Write \(B(M,g)\) for the number of such triangulations with \(M\) tetrahedra whose dual is loop-free, bipartite, and of orientable graph genus at least \(g\). For every \(n,k\ge1\) and \(M=24n+8k\),
\[
                 S_n \ \le\ C M^3\, B(M,k)
\]
with an absolute constant \(C\). In particular \(M=32n\) suffices for genus at least \(n\). For every fixed \(0<c<1/8\), an exponential upper bound on the bipartite subclass of genus at least \(cM\) is equivalent to an exponential upper bound on all \(S_n\).

## The eight-tetrahedron block

Use the [nonplanar bipartite sphere on pairing 1625](pinched-cut-plugs-asymptotic-cut-density-and-nonplanar-bipartite-spheres.md). In the representative with Regina isomorphism signature \(\mathtt{iLvAQPcbeffgghhhaaaaaaaaa}\), all facet maps are the identity on vertex colours. The four entries in a row of its neighbour table give the opposite tetrahedron at colours \(0,1,2,3\), with rows numbered from zero:
\[
 \begin{pmatrix}
 1&2&1&3\\0&4&0&5\\4&0&5&6\\5&6&6&0\\
 2&1&7&7\\3&7&2&1\\7&3&3&2\\6&5&4&4
 \end{pmatrix}.
\]
Omitting any one colour leaves a connected graph. Consequently there is one vertex of each colour and every tetrahedron has four distinct true corners. The physical edge of a fixed colour pair is the orbit under the other two facet matchings. From the displayed neighbour table the 16 triangles have the following unordered triples of edge IDs, in one common labelling of the 12 edge orbits:
\[
\begin{gathered}
013,\ 024,\ 125,\ 345,\ 036,\ 256,\ 017,\ 028,\\
578,\ 089,\ (1,9,10),\ (3,8,10),\ (6,7,11),\
(2,8,11),\ (2,6,10),\ (7,8,10).
\end{gathered}
\]
Here three digits denote three single-digit edge IDs. In particular every triangular disk is embedded and its physical rim is different from the other fifteen. The face vector is \((4,12,16,8)\). The dual has 13 distinct adjacent pairs, three of multiplicity two. Its underlying simple bipartite graph is nonplanar because it exceeds the planar bound \(2\cdot8-4=12\).

Choose distinct doubled pairs for the input and output ports of a block and use one face on each as needed. After sacrificing either or both ports, the eight block tetrahedra still support all 13 adjacencies. Chaining \(k\) blocks in this fashion therefore retains \(k\) vertex-disjoint connected nonplanar subgraphs. In an orientable surface each of their disjoint regular neighborhoods has genus at least one. A meridian with a dual longitude inside the first such neighborhood is nonseparating in the whole surface, so one may cut and cap there and continue with the remaining neighborhoods. The host genus is at least \(k\).

In fact the chain by itself has graph genus exactly \(k\). Each simple block is contained in \(K_{4,4}\), which has a torus embedding: label both shores modulo four, give the neighbors the numerical cyclic order at every even vertex and its reverse at every odd vertex. Each face walk has length four, giving Euler characteristic zero. Parallel copies of the three doubled edges fit in their own strips. For an edge splice between two different embedded graphs remove a disk meeting just the interior of each chosen edge in a diameter. Glue the two boundary circles to pair the two exposed strands in the specified way. This realizes the new graph on the connected sum of the surfaces.

## Inserting the original sphere

Barycentrically subdivide the original face table, using one chamber for each of the 24 full flags of each tetrahedron. The flag ranks colour the four corners distinctly in each chamber. In an orientable sphere a top tetrahedron can be signed by comparing its induced orientation with the order of its four ranks, so adjacent chambers have opposite signs. The dual is therefore bipartite and loop-free. Every chamber triangle has distinct corner ranks and is an embedded disk, including when the starting table had identified vertices.

Splice one chamber triangle to the input port of the first block, then attach the remaining blocks at their reserved ports. On each side slit an embedded triangle. Its two banks form a two-triangle boundary sphere, and the slit has the topology of removing an open ball. Match the two banks across the pieces in opposite shore order; choose mutually compatible corner maps on their common rim. This is a connected sum of two spheres and preserves the bipartition of the dual. The three distinct corners of the incoming disk are identified with three distinct corners on the other side, so embedded triangles reserved in the new block remain embedded. No tetrahedron is added or deleted by the slit itself. The only new dual edges at each seam join different pieces. The \(24n+8k\) tetrahedra have the required genus because all the specified nonplanar block subgraphs remain.

## Counting the inverse

Specify the unordered pair of dual edges at the **first** splice. Cutting them gives the original chamber block and the appended chain, in two connected components. On either original side one deleted dual edge could not have been a bridge: a finite graph of entirely even degrees has an even number of edges in every cut. The same holds for the connected assembled chain before the first splice, viewed in the reverse order of attachment. There are at most two choices of the component and six bijections of the two exposed triangular faces to restore the original chamber gluing. This costs at most \(12\binom{2M}{2}\) possibilities.

A flagged tetrahedron of the restored component determines at most one input face table. Identify it with a specified small chamber of the standard flag-subdivided tetrahedron. Following the three internal chamber-face types reconstructs its 24 flags. Across each of its four old boundary facets a subface and its rank assignment determine the corresponding next chamber. Its three face ranks identify an ordered vertex, nested edge and triangle, and hence the original facet bijection up to naming the corners of the next abstract tetrahedron. A consistent naming can be fixed upon the first visit to each new tetrahedron. Continue through the connected original dual, checking identifications on later visits. Equivalently the three internal adjacent-transposition generators recover each old 24-chamber orbit and the remaining gluing generator recovers its facet mate on all six flags of each facet. This reads self-adjacencies as well. The genuine flag recovers the input. Allowing all \(24M\) flags and the preceding seam choices proves the polynomial bound, independently of how the initial triangle was chosen.

Take \(k=\ell n\) with any fixed positive integer \(\ell\). Then \(M=(24+8\ell)n\) and \(k/M=\ell/(24+8\ell)\). This exceeds any prescribed \(c<1/8\) for a suitable fixed \(\ell\). An exponential bound for \(B(M,\lceil cM\rceil)\) consequently bounds \(S_n\) exponentially; the converse follows by inclusion. Any superexponential input lower bound likewise transfers to this linear-genus subclass on those sizes after only a polynomial loss. The transfer gives no superexponential supply by itself.
