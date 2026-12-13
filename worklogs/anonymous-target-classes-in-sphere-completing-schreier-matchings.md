# Reading equal target classes in sphere-completing Schreier matchings

A sphere can certify the coincidence of several target classes even when it supplies no target name. The counting gain is one factor per independent equality. There are four-strand sphere-completing subgroup actions for which the entire resulting partition still has logarithmic count of order $n\log b$, for an arbitrarily slowly growing class parameter $b$. Those partitions have actual sphere models of size $O(n(1+\log b))$. The models carry the coarser record only.

## An inverse for any recovered groups of sources

Take a stock of $H$ bijections on $q$ numbered sources and targets. Fix a partition of the targets into $b$ classes of size at most $m$. Given an input, suppose an unlabelled triangulated sphere of at most $V$ tetrahedra with finite cell roles reports disjoint nonempty sets of sources. Within each reported set all the partners belong to a common class. Sets need not have different classes. The sets and the $k$ source indices in them must be readable from the marked output. They may depend on the input. Neither the class names nor unused positions have to be reported.

For a fixed such reading with $r$ sets the number of possible inputs is at most

$$
                      (q-k)!\,m^k b^r.
$$

Assign a class to each set, choose a partner for each reported source in that class, and complete the remaining bijection. Ignoring collisions in the choices of partners only increases this count. At most $D^V$ readings occur per unmarked output for a uniform $D$, if all roles use a fixed palette and any roots and orientations cost at most exponentially many choices. Thus the logarithm of the count of spheres of size at most $V$ is at least $\log H-\log((q-k)!m^k b^r)-O(V)$ for uniform parameters. For varying $k,r$, take the largest completion bound over the allowed readings. No choices of subsets need to be supplied to the inverse.

For $H\ge q!e^{-O(q)}$, $m\le\lceil q/b\rceil$, $1\le b\le q$, this gives

$$
         \log\sum_{N\le V} S_N\ \ge\ (k-r)\log b-O(q+V).
$$

Indeed $m\le2q/b$ and $q!/(q-k)!\ge q^k e^{-q}$. At $V=O(q)$, even just disjoint pairs suffice if their number times $\log b$ dominates $q$. A constant density of anonymous pairs with $\log b\asymp\log^*q$ would give the proposed iterated-log gain. Even polylogarithmic $b$ permits a vanishing density of pairs. This complements the [cut-sphere inverse for exact numerical positions](signed-forest-surgeries-with-the-rim-order-retained.md).

## Applying the count to a cyclic Schreier graph

Use the single-block [four-strand construction](induced-matchings-in-a-five-strand-sphere-cover-clock.md). Write $n=ab$ for coprime odd integers. Under $\mathbb Z/n\simeq\mathbb Z/a\times\mathbb Z/b$, take the set of allowed differences $S=A\times B$, where $A,B$ are nonempty sets with no nonconstant three-term progression in their respective cyclic groups. A nonconstant progression in the product would project to a nonconstant progression in at least one coordinate, so this is an allowed clock. A target has class its residue modulo $b$. Write $d=|A|$, $u=|B|$.

The difference graph is $du$-regular. At each source there are $u$ available target classes and exactly $d$ neighbours in each. The regular bipartite permanent bound gives at least $(du)^n n!/n^n\ge(du)^n\exp(-n)$ numbered perfect matchings. Each produces an actual sphere cover with full symmetric monodromy. The background clock fixes the rooted numerical cycle. Allowing a different origin costs at most $2n$, absorbed in the linear error. [Sphere identification, permanent bound and conjugacies](induced-matchings-in-a-five-strand-sphere-cover-clock.md) · [Full symmetric group](full-symmetric-monodromy-in-four-strand-sphere-covers.md)

Suppose a small sphere reports $k$ positions in $r$ nonempty sets as above for every member of this stock. There are at most

$$
                      b^r d^k(du)^{n-k}
$$

completions of a fixed reading, by counting allowed graph neighbours at each position. The inequality still holds if some targets have already been used. Hence for a common budget $V$,

$$
          \log\sum_{N\le V}S_N\ \ge\ k\log u-r\log b-O(n+V).
$$

A restriction of the stock costs the logarithm of the inverse retained fraction. In particular, if $B$ is a progression-free set with $u\ge b\exp(-O(\sqrt{\log b}))$, then recovering $p$ disjoint pairs of sources gives at least $p(\log b-O(\sqrt{\log b}))-O(n+V)$. One may take $a=2bt+1$ coprime to a chosen odd prime $b$, as large as desired, and even $A=\{0\}$ is allowed. The class scale can thus grow independently of the number of sources. The existence estimate for $B$ follows by putting the usual integer progression-free set inside an interval of length less than $b/3$, as in the four-strand construction.

There is an unconditional count for the full anonymous partition. Each class occurs exactly $a$ times since the matching is bijective. A fixed partition into the $b$ nonempty source sets has at most $b!d^n$ matching completions. There are consequently at least

$$
                \frac{u^n\exp(-n)}{b!}
$$

different partitions on the ordered sources, with $u=|B|$. For $b=o(n)$ and the dense choices of $B$, their logarithmic count is $(1-o(1))n\log b$ as $b\to\infty$. This price for forgetting the class names is paid only once across all $n$ source positions.

## Sphere volume for the coarse record

For *every* class word of length $n$ over $b$ symbols there is a sphere of $O(n(1+\log b))$ tetrahedra with the ordered sources and their anonymous partition readable using fixed cell roles. Give the classes distinct binary strings of length $\lceil\log_2 b\rceil$. For a packet of $s$ consecutive strands, one stable binary partition has a ball model of size $O(s+1)$. Put the input sites and the reverse of their intended output order on two sides of a rectangular rim. Two pages in the ball span this rim, with disjoint interiors. On one page connect the zero sites to their destinations, and on the other do this for the ones. The connections on each page are noncrossing because the partition is stable. Their complementary polygons have total perimeter $O(s+1)$ and can be triangulated at that cost. The two pages divide the ball into balls. Cone their triangulated boundaries, retaining standard subdivided input and output disk panels with the site rows in their given orders. For instance the pages can be the middle rectangle displaced in opposite directions away from its boundary in a rectangular box. Its two end segments lie across the two end panels. Boundary-only subdivisions needed on an end panel cost $O(s+1)$.

Use separate side-by-side boxes for the current packets at one bit level. The output subrow for each next packet is consecutive. Subdivide the end disk into corresponding strips, with one site per narrow strip if needed, and use the same disk on the incoming boxes of the next level. The whole end panel has $O(n)$ cells. There are at most $n$ nonempty packets and their sizes sum to $n$, so each level costs $O(n)$. At the final end put one cone vertex in a private half-ball for each nonempty class, joining all its row sites to it as a star. At the first end mark the ordered source path, its root, and its station teeth. Cap the outside boundary by a ball. Following the marked strand edges and the terminal stars recovers exactly the partition. The number of possible markings per triangulation is exponential in its size.

The full partition count also holds for distinct uncoloured simplicial spheres at this tetrahedron budget. Take a simplicial subdivision preserving the source path, vertices and strand and star edges, at bounded cost per cell of the triangulated model. On the flag subdivision record the role of each member of a maximal flag in one facet colour. Mark one flag and distinguish its four neighbouring flags by the rank missing from their common walls. This recovers the ranks first on the marked flag and then across every wall, and hence recovers all the required roles. There are a fixed number of facet colours independent of $b$. The injective encoding of these colours by bounded facet subdivisions gives one uncoloured sphere isomorphism class per partition, at a further uniform constant factor in size. In particular, for some $N\le Cn(1+\log b)$ the ordinary uncoloured count has $\log S_N\ge (1-o(1))n\log b$ for the dense choices above, since pigeonholing costs at most $\log(Cn(1+\log b)+1)$. [Adiprasito–Lackenby–Souto–Yashfe, Theorem 33](https://arxiv.org/pdf/2509.06275#page=23) · [Flag colouring for marked edge paths](expanding-matchings-and-recoverable-sphere-surgery.md#recovering-the-action-after-surgery)

For dense $B$, size $o(n\log b)$ for a subfamily of partitions of log count $\Omega(n\log b)$ would already suffice. At linear size, the sparse-pair estimate above suffices even if the other source positions lose all their target information.
