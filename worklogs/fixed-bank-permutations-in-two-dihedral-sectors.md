# A factorial sphere-cover family in two disjoint rectangular sectors

In the [calibrated dihedral covers](dihedral-rotations-join-arbitrary-reflection-pairs-in-sphere-covers.md), we can fix the phases at which gates fire, the original inner strips used, and the sets of slots used on both sides of the outer bank simultaneously. There remain at least
\[
                         k^k 2^{-15k}
\]
different anonymous ramification linking matrices with \(k\) gates. The two accesses for each gate lie in two disjoint fixed *rectangular* angular sectors. Either sector's endpoint permutation alone distinguishes all these matrices. This gives a single ordinary permutation to realize if only the sphere count is wanted.

## Choosing the four fixed sets

Take any odd \(m\ge80k+1\). In the cycle coordinates based at the unique fixed point of \(A\) and oriented by \(C=AB\), we have \(A(x)=-x\), \(C(x)=x+1\) in \(\mathbb Z/m\). Label the chosen ends of the original inner \(A\)-strips by
\[
                    b_j=15k+j,\qquad 0\le j<k.
\]
These are distinct strips with end pairs \(\{b_j,-b_j\}\). Choose an integer \(u_j\in[20k,24k)\). Put
\[
                  i_j=u_j-b_j,\qquad v_j=u_j-2b_j.
\]
The reflected pair at phase \(i_j\) is \(\{u_j,v_j\}\), since the two original ends have both been translated by \(i_j\). For each earlier row disallow equality of the new \(u\), the new \(v\), or the new \(i\) with that earlier row's corresponding entry. Each condition forbids one candidate. There are at least \(4k-3j\ge k\) choices in row \(j\). These uses of inner strips and external sites have multiplicity one, since the two external ranges are disjoint. All computations can be made with the following integer ranges.
\[
 20k\le u<24k,\qquad -12k<v<-6k,\qquad 4k<i<9k.
\]

Fix the three sets \(U=\{u_j\}\), \(V=\{v_j\}\) and \(I=\{i_j\}\) by pigeonholing. There are at most \(2^{(4+6+5)k}\) triples of sets, even allowing arbitrary cardinalities. The fourth set \(B=\{b_j\}\) was fixed in advance. Thus one choice of all four retains the asserted count. Order the tests by increasing phase in the common \(I\). Use one private two-leaf colour per test. The source and target are spheres by the disk-cover and boundary-filling argument of the calibrated construction, at degree \(2m+2k\). The base braid is common within this stock. The packet sweep visits the \(k\) occupied phases, the intervening conjugation powers telescope, and the total number of twists implementing advances and returns is \(O(\max I)=O(k)\). The remaining calibrations and packet passes take \(O(k)\) elementary crossings as well.

The anonymous matrix recovers the unordered pairs in the oriented calibrated path coordinates by the cited inverse, which supplies the above canonical cycle coordinates. The endpoint in \(U\) can be told from the endpoint in \(V\) by their disjoint ranges. From that pair recover \(b=(u-v)/2\) modulo \(m\), taking its representative in \(B\). Conversely the positive bank pairing \(b\mapsto u\) gives \(i=u-b\), \(v=u-2b\). The negative one \(-b\mapsto v\) gives \(u=v+2b\). Thus each of these maps has a distinct order permutation for every retained input, because all four bank sets are fixed. No ordered sequence of phase labels is needed in either permutation. Knowing only the relative ranks suffices once the common sets are given.

## Two separate balls and what a mesh must carry

Measure angular displacement in slot units. In a gate at time \(i\), represent the two lifted accesses by linearly interpolating from \(b\) to \(u=b+i\) and from \(-b\) to \(v=-b+i\) across the annulus. These are the prescribed lifts in the universal cover. The two paths stay disjoint. All positive accesses stay in \([15k,24k]\), all negative accesses in \([-16k,-6k]\), in every time slice. The sector intervals are disjoint even modulo \(m\), and there is room to thicken them slightly. Taking each sector times the radial interval and a time interval containing all gates gives two disjoint 3-balls. The remaining nonannular patch cost is \(O(m)\) by the single-occupancy estimate in the calibrated construction. The native gates still include inner two-terminal strips and exterior leaf patches.

For sphere counting alone one may use a different construction. Given a triangulated ball with two ordered banks and disjoint marked proper arcs carrying the positive permutation on these \(k\) terminals, double the ball. The doubled sphere with finite marks on the selected half, bank paths, their roots and directions, and arcs recovers the permutation. The same holds with the negative permutation. Knots in the arcs do not affect that inverse. If each ball has size at most \(T\) *including its bank and arc charts*, then each sphere supports \(\exp(O(T))\) such markings. This is the [two-bank doubling argument](free-permutation-tangles-with-three-crossings-per-strand.md). The common numerical sets add at most \(O(k)\) bits if explicitly stored. They are fixed when counting the permutation stock. A hypothetical small ball realizing this numerical matching would give a lower bound for ordinary spheres without having to extend its particular strand isotopy to the original ramification link. Bare terminal points without an ordered-bank chart do not give that inverse.

Take \(m=80k+1\). A ball cost \(o(k\log k)\) on \(\exp(\Omega(k\log k))\) of the retained permutations would give a superexponential sphere lower bound. Alternatively take \(k=\lfloor m\log^*m/\log m\rfloor\), with natural logarithm. Then \(80k+1\le m\) eventually, and
\[
                k\log k-O(k)=(1+o(1))m\log^*m.
\]
All the variable routing now lies in two angular windows of width \(O(k)\). The long remaining rim contains no gate access. A linear-in-\(m\) ordered-bank ball cost on stock of this logarithmic size would keep that iterated-log factor. The previous individual-access funnel estimate can use funnels in these two windows, giving \(O(m+k\log(2+k))\) tetrahedra. Give each window two bounded-valence halving funnels with a constant-width centre. The remaining parts of the annulus, attached along their \(O(\log(2+k))\) end sides, can be filled with triangulated disks of total size \(O(m)\). This bound still spends order \(k\log k\) for \(k\) individual gates.

For a quantitative restriction on a simple shortcut, suppose the positive bank permutation can be partitioned into \(h\) increasing subsequences. Colour the two ordered banks by the subsequence of each endpoint. For any fixed two colour words the pairing is forced, by equal-colour ordinal position. At most \(h^{2k}\) permutations admit this description. Since the bank sets are fixed, retaining the full stock above would require \(h\ge2^{-15/2}\sqrt{k}\). Decreasing tracks with one direction bit each give a further factor at most \(2^h\). This counts ordered-track descriptions only. A general triangulated 3-ball has no such prescribed track decomposition.

## Every positive-bank permutation over a single actual branch link

Allow several tests in one phase using the [grouped gate construction](arbitrary-graphs-from-grouped-dihedral-gates-in-sphere-covers.md). For this variation set \(m=80k+1\), keep \(b_j=15k+j\) and use \(u_j=20k+\pi(j)\) for an arbitrary permutation of \(0,\ldots,k-1\). Every real test occurs in the fixed interval of phases \(4k+1\le i\le6k-1\). The set of real tests is a simple graph. Its positive ends are all distinct, and within a phase its original strips are distinct, so the grouped meridian is a product of disjoint transpositions.

At each of those \(2k-1\) phases add a compulsory test with the original end \(b_*=14k\). Its positive end \(14k+i\) lies strictly below \(20k\), and its negative end lies below zero. Thus none of the dummy edges is incident to the real positive bank \([20k,21k)\). At any given phase the dummy and real edges are disjoint because they arise from different original reflection pairs. There are exactly \(3k-1\) edges in total. Keep a branch value for each phase in this interval and omit the other phase values. The phase gaps are handled by powers of the same conjugating twist. Every retained phase has nonidentity meridian, so for every permutation the actual downstairs branch locus is the same closed braid. Its diagram has \(O(k)\) crossings. The degree is the same \(2m+6k-2\) throughout. The two routing sectors can be taken to be \([14k,24k]\) and \([-16k,-6k]\).

The anonymous matrix identifies the edges, and keeping those incident to \([20k,21k)\) discards exactly the dummies. The positive bank permutation on these real edges is precisely \(\pi\). Unlike the fixed-four-sets stock, this variation allows repeated negative sites and phases among the real tests.

Consequently the number of different positive-bank permutations of this universal family that admit a marked tangle ball of size at most \(T\) is **exactly** the number of arbitrary width-\(k\) permutations admitting such a ball. This statement measures the numerical permutation after the projection. The [sphere-to-port injection](free-permutation-tangles-with-three-crossings-per-strand.md) puts every \(N\)-tetrahedron sphere into a distinct such permutation with \(k=29N+1\) and \(T=O(N)\). Conversely the marked doubling argument above turns any sufficiently numerous cheap permutation stock into the ordinary sphere lower bound. These two implications involve no geometric realization of the second bank or of the full ramification link.

The [sector verifier](verify_fixed_bank_dihedral_sectors.py) checks the greedy exclusions, pigeonhole fibres, two one-bank inverses and winding intervals, and also compares small samples against the anonymous Artin braid replay. These tests concern the family and its decoder. The subentropy ball realization remains the geometric requirement.

The verifier exhausts 4, 43, 790 and 20,862 admissible placements at \(k=1,2,3,4\). At \(k=8\) it also constructs two explicit different placements on identical \(B,U,V,I\). Take the even and odd subset sums of \((2,0),(0,11),(1,1),(4,8)\) in the \((b,u)\)-plane and translate by \((120,160)\). Toggling the corresponding summand preserves one of the four projections. Each parity has eight distinct values of each projection. In increasing \(b\)-order the two positive banks read
\[
   (160,172,171,161,179,169,168,180),\qquad
   (171,161,160,172,168,180,179,169).
\]
The universal projection decoder passed all permutations through width seven. The full braid replay checked 4,078 and 8,078 crossings at \(k=1,2\), respectively, with the unused phase colours included as idle strands and three anonymous renumberings per result.
