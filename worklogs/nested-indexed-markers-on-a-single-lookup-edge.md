# Nested indexed markers on one lookup edge

For any \(q\ge 1\) and \(w\ge 2\), a sphere of \(10q+4w+22\) tetrahedra has a numbered row of \(q\) markers, an independent numerical arc of \(w\) stations, and the following four-face write. Choose any marker \(D_p\) and any station \(B\). It costs eight tetrahedra to add a centre \(Z\) joined to both. The two daughters of the lookup edge have these registered marker sets:
\[
 \{D_0,D_1,\ldots,D_q,Z\},\qquad
 \{D_p,D_{p+1},\ldots,D_q,Z\}.
\]
The two wings at \(D_p\) allow the choice of which side of \(B\) gets the full set. This holds for actual four-face charts on the two true edges. In particular two arbitrary choices of marker can be made in succession by continuing on the full side. An interior \(B\) can also send separate subsequent queries into both subarcs.

Use the [four-rail port](four-common-rim-edges-for-every-station.md) with the order \(YDH,XHD,XDU,XUT\). The distinct parameter corners \(Y,X\) map to the same material vertex. The two true \(HX\) sides distinguish them. A marker for a true lookup edge \(e=XU\) consists of the first three faces of this port with that actual side in the last face. The two \(XHD,YDH\) triangles share \(HD\) and use different true \(XD\) directions.

## The two daughter circles

The cut on \(e\) uses its marker face \(XDU\) and its target face \(XUT\). In cyclic order these two face positions divide the old edge link into two arcs. Each daughter keeps one of the arcs with both endpoints and closes it by a new face \(XZU\), where \(Z\) is the cone centre. This follows by following consecutive old tetrahedra around \(e\): only the two indicated pairings on \(e\) are opened, and the cone fills each resulting gap with two sectors.

Every unchosen older marker face stays with its arc. Its associated prefix uses only internal edges \(HD_j,XD_j\), with material endpoint \(D_j\) distinct from the selected marker, hence these edges and prefix faces survive. The selected marker has its own bank prefix on both daughters. The new centre also supplies a complete marker on both daughters. Indeed the two parameter \(X\) corners give distinct true directions \(XZ,YZ\), the single \(H\) corner gives one \(HZ\), and each daughter has a triangle \(XZU\) on its own lookup edge. The ray with endpoint \(T\) at the primary \(X\)-corner stays distinct from the secondary corner directions in these constructions.

Already without any added stock, training with the preceding centre and following the shore containing the older markers puts their registered occurrences in chronological order on one edge circle. Its order rooted at the target is the old seed arc followed by \(D_1,\ldots,D_q\). A write with \(D_p\), \(p\ge1\), then sends the registered prefix \(D_0,\ldots,D_p\) to one daughter and the suffix \(D_p,\ldots,D_q\) to the other, with the new centre available on both. The following stock makes the entire set survive one such choice.

## Two wings per marker

Begin with the 20-tetrahedron four-rail seed. At stage \(j\), write with \(D_{j-1}\) on the training station inside the innermost pair; call the new centre \(D_j\). Thus the consecutive training centres are physically joined. On its first use the seed has a single designated training sector. On each later use cut at one of the innermost wings. The long arc between that wing and the station contains the other wing and both wings of every earlier numbered marker. Choose its daughter. At the end of that long arc a face \(XD_jU\) lies between the chosen wing and the station. It is inside every old pair.

Double this new face by a one-face sum with a small sphere. At an intermediate stage use the double of a tetrahedron along its entire boundary; attach at its face \(XUD_j\). The face sum gives two copies of that face on the same lookup edge and inserts a fresh training station between them. The two copies share the \(XD_j,UD_j\) directions, so at this stage the same \(XHD_j,YD_jH\) prefix works on either. At the last stage insert \(C_4*C_{w+1}\) instead, matching one polygon vertex to \(D_q\). Its other \(w\) polygon vertices are the numerical stations in this innermost arc.

Up to reversal and omission of other sectors, the final cyclic order, cut open inside the numerical arc, is
\[
 D_q^-,D_{q-1}^-,\ldots,D_1^-,
 \quad\text{seed sectors},\quad
 D_1^+,D_2^+,\ldots,D_q^+.
\]
Both signed occurrences have a compatible prefix at the same lookup edge. This does not require the two \(XD_j\) directions of a trained pair to coincide: when \(D_j\) is used to prepare its successor, its selected prefix splits along \(XD_j\) and the long daughter retains a bank copy. Every older marker remains untouched. This proves the nesting by induction.

There are \(q\) cone writes of eight tetrahedra, \(q-1\) two-tetrahedron donor spheres and one donor of \(4(w+1)\) tetrahedra. The first four-face seed costs 20. The consecutive material edges \(D_{j-1}D_j\) and the target polygon edges survive. In the prepared sphere two numbered markers are adjacent exactly when consecutive: the only fresh connection between centres during training is from the current marker to the new centre. The donor spheres introduce fresh stations rather than edges between earlier markers. The intended ridge and a choice of the origin and orientation specify the indices in this prepared chart.

For the query, cutting at \(B\) and \(D_p^-\) keeps one wing of every numbered marker on the long side. The short side contains one wing of each \(D_j\) with \(j>p\), in addition to the duplicated \(D_p\). The initial chart \(D_0\) belongs to the long side. The cut at \(D_p^+\) reverses this assignment. The ordinary untouched target faces inside either numerical subarc are carried by its daughter, so their registered owners can be used directly at those stations.

The [native verifier](verify_nested_four_rail_owners.py) builds the donor sums, checks the true edges of each pinched port, and tests both flanks of every owner at every numerical station. For \(q=8,w=5\) it checks all 80 writes from the 122-tetrahedron prepared sphere. The retention statement concerns a single spend from the prepared bank. Its \(2q\) occurrences have been divided between the daughters after the query; a recurrence maintaining the same two-wing bank through many arbitrary queries would need an additional transfer.

For this stock even a finite lifetime can suffice. Suppose a version with the same $O(q+w)$ preparation serves $r=r(q)$ specified numerical stations with arbitrary independent choices from the $q$ markers, using $O(1)$ additional tetrahedra per write on average and retaining the two index paths and their assignments. Take $w=\max(2,r)$. A fixed number of vertex and edge colours can mark the two oriented paths with origins and the incidence edges at each query centre. A triangulation with $N$ tetrahedra has at most $\exp(O(N))$ such markings. The $q^r$ different words therefore give a logarithmic count at least $r\log q-O(q+r)$ over sizes $O(q+r)$; choosing an exact size costs another $O(\log(q+r))$. It would suffice to reach
$$
                        r(q)\gg q/\log q .
$$
For example $r(q)=\lceil q\log^*q/\log q\rceil$ would give an iterated-log factor in the logarithm per tetrahedron. The two-wing construction above proves the retention statement for the first split. This lifetime estimate is the remaining hypothesis.
