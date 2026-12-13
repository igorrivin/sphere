# Counting enrichments of a rotated three-partition seed

Fix a native three-partition seed on \(s\ge1\) sites with connected, compatibly rotated planar marginal maps. Give its sites names for this proof. An extension consists of \(k\) additional unnamed sites and compatible rotations on the enlarged triple, restricting to the specified seed. Each old block may grow and genuinely new blocks may appear. For \(X\in\{A,B,C\}\), let \(u_{X,d}\) count the blocks of \(X\) having size \(d\) and containing no seed site. These counts describe the final block sizes. [Native planar rotations, two tetrahedra per site, and bounded multiplicity](native-sphere-tables-from-three-set-partitions.md)

**Theorem.** The number of extensions with given new-block profiles is at most
$$
 \left[24^k {2s+2k\choose 2k}\right]^2
 \min_{X\in\{A,B,C\}}\prod_{d\ge1}d^{u_{X,d}}u_{X,d}!.                  \tag{1}
$$
Even if the profiles vary, the same bound holds with the maximum of the product term over the admitted profiles and an extra factor \(8^k\). In particular, if some colour has all its blocks anchored by seed sites throughout each extension, then the logarithm of the number of extensions is
$$
                    O\big(k[1+\log(1+s/k)]\big)                           \tag{2}
$$
for \(k\ge1\). This also bounds extensions built by any number of intermediate enrichments on the same blocks, counted by their final output.

## Counting the extension of one map

Fix one of the seed's connected oriented plane marginal maps. Each new edge endpoint at an old vertex appears in one of the \(2s\) old corner slots. The multiplicities, with total at most \(2k\), have \(\binom{2s+2k}{2k}\) choices. Read the new darts in each slot in their cyclic order starting after the old dart. The slots belonging to each old face form its boundary walk, including repeated vertices with their distinct corner occurrences.

The interior of each old face is a disk. All components drawn inside it contact its boundary, since the full map is connected. The occupied faces therefore follow from the recorded corner counts. Fix a starting corner for each old boundary walk and read its attached darts in order. In an occupied face, collapse its boundary to one auxiliary vertex, with first attached dart as root. This gives a connected rooted oriented sphere map on the \(e\) additional edges of that face, allowing loops and repeated edges. Cutting the root vertex open recovers the disk filling, with its ordered attachments placed at the specified corners. Tutte's rooted-map count \(2\cdot3^e(2e)!/[e!(e+2)!]\) is at most \(12^e\) for \(e\ge1\). The occupied faces' positive edge counts sum to \(k\), with at most \(2^k\) ordered compositions. Thus the extension count for one marginal is at most \(24^k\binom{2s+2k}{2k}\). Bipartite vertex types require no extra marks because the full map is connected and contains an old coloured edge. [Tutte's map formula](https://www.normalesup.org/~bouttier/ipht_pisp_files/2017-07-11-Tutte100.pdf#page=55)

If all vertices of that marginal are old, the bound improves to \(4^k\binom{2s+2k-1}{2k}\). There are exactly \(2k\) new endpoints, and the pairs in each seed face are noncrossing chords of a disk. The product of the face Catalan numbers is at most \(4^k\).

## Sewing two maps determines the three rotations

Read the \(AB\) and \(AC\) extended maps independently. An old \(A\)-block appears in both maps and the identity of any one of its seed darts fixes the cyclic correspondence at that block. For new \(A\)-blocks of size \(d\), the \(u_{A,d}\) vertices on the two maps can be paired in \(u_{A,d}!\) ways and the opposite cyclic orders aligned in \(d\) ways per pair. Once these choices are made, each edge of the first map has a unique corresponding edge of the second through its \(A\)-dart. The two maps now have a common set of sites. They give all three block permutations, and hence determine the entire triangular table up to simultaneous site renaming. The remaining \(BC\) planarity test can only reduce the count. Taking either other common colour gives (1).

The new blocks in any one colour have total size at most \(k\). A profile for that colour is an integer partition of some \(m\le k\); the total number of profiles is at most \(2^k\) by counting ordered compositions of all such \(m\), including the empty composition. Also \(\sum_d u_{X,d}\log d\le k\). These observations give (2) and, with \(N=s+k\), the more general bound
$$
 \log\#\mathrm{extensions}
 \ \le\ O\big(k[1+\log(1+s/k)]\big)
       +\max_{\mathrm{profiles}}\min_X\sum_d\log(u_{X,d}!).               \tag{3}
$$

## Unmarked spheres attain the anchored entropy scale

Use two identical long cycles as the \(A,C\) rotations and \(s\) singleton blocks for \(B\) in the seed. In the length \(s+k\) extended cycle keep \(s\) nonempty consecutive intervals as the \(B\)-blocks, cycling each in its ambient order. Each interval contains one old site. The \(AC\) pair consists of parallel edges between two vertices with opposite endpoint rotations. For \(AB,BC\) the intervals give a planar fan of parallel edges to successive block vertices. All three pairs are connected and synchronized. The native triangle relations kill all \(B\)-generators since the \(A,C\) sides are the reference generators. Hence every output is \(S^3\). The seed is also certified by the weighted spectral test because all three centered marginal norms vanish. [Spectral certificate](weighted-link-expansion-for-finite-native-fillings.md)

The only data needed are the interval lengths. A common cycle with its interval partition determines these lengths up to cyclic shift; the native face pairing has at most \(48\) readings of the colour and shore choices. Thus the unmarked sphere family contains at least
$$
                  \frac{1}{48(s+k)}{s+k-1\choose k}                       \tag{4}
$$
different triangulations with \(2(s+k)\) tetrahedra. For \(k=s\), (2) and (4) put the logarithm between positive multiples of \(s\). For \(k\to\infty\) with \(k=o(s)\), the logarithm is of order \(k\log(s/k)\). The polynomial divisor in (4) is negligible since \(\log(s+k)=o(k\log(s/k))\) in this range.

For an exponentially bounded stock of seed rotations, (3) locates the entire possible superexponential contribution in the factorials of genuinely new, equal-size blocks. To achieve logarithm \(\Omega(N\log^*N)\), some successful profile must contribute \(\Omega(N\log^*N)\) to the sum of the log-factorials in **each** colour. In particular each colour needs \(\Omega(N\log^*N/\log N)\) new blocks. Weights on spare sites have no effect on this permutation count. The part of the spectral construction still available for a superexponential lower bound is the simultaneous sewing of those new blocks with all three marginals planar.
