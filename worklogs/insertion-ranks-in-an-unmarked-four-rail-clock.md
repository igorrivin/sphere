# Insertion ranks read from an unmarked sphere at linear size

Use the [four common rim edges](four-common-rim-edges-for-every-station.md) on the join of a square and a polygon with $m+1$ vertices. Fix the material marker $D$ and the two preparation pillows of that construction. The first write uses the four-face disk. At every later write to a fresh numerical station, use a valid four-face disk together with a fifth face across one of its four distinguished rim edges to the **immediately preceding** centre. The chosen true edge can vary at every write. Only sequences with a valid such chart at every step are counted below.

Let $W_{m,t}$ be the number of different ordered words of $t$ distinct numerical stations achievable this way. Chart choices for the same word count once. For $m\ge5$ and $t\ge2$,
$$
 S_{4m+10t+6}\ \ge\ W_{m,t}/8.
$$
Every word in this formula has the same volume. The first write adds eight tetrahedra to the prepared $4m+8$. Each subsequent write adds ten. The only remaining counting question for this inequality is how the number of **different station words** grows.

## Recovering the word

The only fresh vertex in each write is its cone centre $z_i$. Its old neighbours, as distinct material vertices, are precisely the four fixed vertices $X,H,U,D$, the selected station $T_i$, and $z_{i-1}$ when $i>1$. This follows directly from the vertex set of the two bank disks. Slitting adds no new adjacency between distinct old material vertices and preserves existing ones. Hence the subgraph on all the $z_i$ is exactly a path, and $z_i$ sees exactly one numerical station. The first preparation pillow adds at most the adjacency between $D$ and its original numerical neighbour. The second can add the diagonal $HU$ of the square. Neither changes the induced numerical polygon in the simple graph.

Let $V$ be the square vertex opposite $X$. In the final simple graph $X,H,U$ each have degree at least $m+3+t$. The degrees of $V,D$ are $m+3,t+6$ respectively. Each ordinary station has degree at most seven, as does each $z_i$. Therefore the three highest degrees identify the set $\{X,H,U\}$. The only two other vertices of degree greater than seven are $V,D$. Try both possibilities for $V$. Its neighbours outside these five fixed vertices form the full numerical path obtained by removing $D$ from the polygon. The remaining vertices form the chronological path. Read the unique numerical neighbour of each chronological vertex. At most two choices for $V$, two numerical orientations and two chronological orientations produce words. This proves the uniform factor eight. The [simple-graph decoder](read_four_rail_clock.py) takes just a triangulation. The [native verifier](verify_chronology_on_four_rims.py) reconstructs an actual walk from its isomorphism signature, and also checks the parent tree when older centres are used.

## Growing the numerical order one position at a time

Reserve the station $B$ of the first pillow as a permanent guard. Order the free numerical arc from $B$ to $D$. Maintain one unused representative in each open gap of the previously written stations in this arc, including its two end gaps. Start with one representative. At a write choose an accessible gap, subdivide the two consecutive original numerical edges on the sides of its representative, and write the old representative. The two new stations represent the two daughter gaps.

Each subdivision adds four tetrahedra, independently of the history. The star of the actual numerical edge consists of its four original join sectors, or the four corresponding sectors from an earlier subdivision. No port face contains that edge. Every face used by an earlier operation meets it in at most an endpoint. When a tetrahedron on the edge is split, a boundary face containing just one endpoint reappears on its original side. Thus all earlier bank gluings, and the selected chart at the old representative, survive. Both new stations have their original $XUT$ faces on the pre-write interval's actual $XU$ edge. In the pending write they go to the two daughters: they flank the chosen $XUT$ face in the true edge circle, in its two neighbouring numerical tetrahedra, while the other cut face at $XU$ has numerical vertex $D$. The two banks carry the corresponding copies of the four-face prefix and the new centre has a face on each bank's rim edge. In particular both daughter gaps can be written immediately, even after a five-face write. Which other gaps are accessible depends on the history and on the choice of charts.

After $t$ steps the numerical arc contains $t$ written stations alternating with $t+1$ unused representatives. Together with the guard this gives $m=2t+2$. Different successive choices of gap ranks produce different permutations of the written stations. Conversely, reading the final vertices in chronological order gives each rank by comparing it with the previously visited vertices on the numerical path. The initial guard fixes the working orientation during construction; the decoder above already allows both path orientations.

In this particular stock $V$ is also distinguishable from $D$ by degree for $t\ge2$. Their degrees are $2t+5$ and $t+6$. The guard end of the recovered numerical path begins with two consecutive vertices with no centre neighbour. At the other end the first unused representative is followed by a written station. This identifies the numerical orientation from the unmarked output.

For any deterministic rule fixing a valid chart for each allowed gap at each history, let $G_t$ be the number of allowed gap-rank words of length $t$. Then
$$
                   S_{18t+14}\ \ge\ G_t/2 .
$$
For example, choose uniformly among the $g_j$ allowed gaps after $j$ writes, always retaining at least the daughter choices when they exist. Each realization's probability is the product of the reciprocal branching counts. The entropy chain rule yields
$$
 \log S_{18t+14}\ \ge\ \sum_{j=0}^{t-1}\mathbb E[\log g_j]-\log 2 .
$$
The expectation is over the whole branching process. A single long history with many options does not estimate it with a rigorous lower bound. Divergence, however slow, of the average on the right divided by $t$ would prove a superexponential lower bound along these exact sizes.

## Letting an earlier centre serve as the marker

For the growth criterion one may also use an earlier centre in the role of $D$ whenever its actual four-face chart exists. Keep $X,H,U$ fixed. Require the preceding centre to occur either as that marker itself or on the extra clock face. The new centre still has exactly one ordinary numerical neighbour. Among earlier centres it is joined to at most two, namely the marker and its chronological predecessor. Mark the five original fixed vertices with their roles. This takes at most $(4N)^5$ choices on an output of $N$ tetrahedra. The neighbours of $V$ still identify all numerical stations and their path. There are at most $2t$ edges between the remaining $t$ centres. Specifying a subset forming the chronological path takes at most $2^{2t}$ choices and reading the two path orientations costs a factor of at most four. Subdivisions can again be confined to the genuine numerical edges. Thus the logarithmic loss in reading this wider class is $O(t+\log N)$. The possible sizes for $t$ symbolic writes lie between $4(2t+2)+8+8t$ and $18t+14$, so picking one exact size costs another $O(\log t)$ in the logarithm. An arbitrarily slowly diverging average gap entropy would suffice for this variant as well.

## A summable prefix code permits arbitrarily old parents

There is another way to relax chronology while keeping the exact size $18t+14$. Keep $D$ fixed, and in the fifth face use **any** earlier centre accessible to the new target. Each noninitial centre now sees exactly one earlier centre, its chosen parent. The graph on the centres is a tree. Each centre has its own numerical neighbour, so the final tree is indexed by its stations even if the order of its construction is forgotten. For $m\ge t+2$ the five fixed vertices are still the five highest-degree vertices in the simple graph. A centre can acquire at most $t-1$ earlier or later centre neighbours and has exactly five other neighbours, giving degree at most $t+4$. Both $V$ of degree $m+3$ and $D$ of degree $t+6$ exceed this cutoff, while $X,H,U$ still rank strictly above both. Thus at most four indexed trees arise from one unmarked sphere, allowing two possibilities for $V$ and two orientations of the numerical path. For a prescribed birth order of the stations, an indexed tree then gives every parent. Two reserved numerical stations suffice for this bound even when all the others are used.

For free insertion ranks one can account for the extra order information at its actual cost. Fix a positive sequence $w(d)$ on the positive integers with sum one. At a history of length $j\ge1$, let $g_{j,d}$ count the different gaps reachable by using the centre born at time $j+1-d$ as parent. Fix one valid chart for each permitted gap-parent pair. Define
$$
 A_j=\sum_{d=1}^j w(d)g_{j,d}.
$$
Choose a gap-parent pair with probability $w(d)/A_j$. The initial write has one gap. Retaining the two daughter choices with the immediately preceding parent guarantees continuation. Then
$$
 \log S_{18t+14}\ \ge\
 \sum_{j=1}^{t-1}\mathbb E[\log A_j] -
 \log t.
$$

To prove this, give a history weight $\prod_j w(d_j)$. An unmarked output has a unique numerically oriented indexed tree on the symbolic stock and at most $t$ possible root centres. With these fixed, recover the tree and orient it from its root. Put a positive integer on each oriented edge, the birth time of the child minus that of its parent. This vector recovers all birth times by sums along root paths from time one. The chronological station list then gives each insertion rank, and the rooted tree gives the parents. Thus two histories of the deterministic chart rule mapping to the same marked output have different vectors. The total product weight of *all* vectors on its $t-1$ edges is one, including those that do not give valid time orders. This bounds the total history weight by $t S_N$. On the other hand the choice probabilities give its exact value as $\mathbb E[\prod_j A_j]$. Taking logarithms and applying Jensen's inequality proves the claim.

One explicit choice with a long tail is
$$
 w(d)=\frac{1}{\log_2(d+1)}-\frac{1}{\log_2(d+2)}.
$$
The sum telescopes to one. An attachment to a parent $d$ writes back therefore costs $-\log_2 w(d)=\log_2 d+2\log_2\!\log_2 d+O(1)$ bits at large $d$. This charge is only for recovering birth order; every attachment still uses the same ten tetrahedra. A sparse set of returns to old parents can be used whenever the extra accessible gaps compensate for their prefix lengths. No divergence estimate for this weighted branching process is assumed.

### Two accessible gaps for every older parent

There is a simultaneous guarantee at every age under the following choice of charts. Give each gap its canonical four-face prefix inherited from the bank where that gap was born. Use that prefix when choosing among its allowed parent caps. Different live prefixes have disjoint triples of interior edges. Fix a named rim side $e$ of a prefix and its incident prefix face $F$.

If a centre $Z$ is born in a write, the cone puts an actual tetrahedron $Z*F$ on each bank. On either bank this tetrahedron witnesses both the daughter's face $F$ and the face $eZ$ on the very same true rim edge. If the side itself was capped in this write, use the daughter copy of that side on the indicated bank. A write in another gap preserves this tetrahedron and its incident canonical prefix face. Even if it cuts through the $eZ$ face or splits $e$, the two faces of the old tetrahedron still use the same true edge. When the gap itself is refined, the old tetrahedron remains attached on one of the two banks of $F$. The canonical prefix of that bank's daughter therefore still admits $Z$ as a parent. Starting independently in the two gap subtrees born with $Z$ gives two distinct surviving gaps after every later step. This argument uses one inherited prefix per gap.

In particular $g_{j,d}\ge2$ simultaneously for every $1\le d\le j$ in this family. Thus $A_j\ge2\sum_{d\le j}w(d)$, whose limit is two for every probability law above. Obtaining an unbounded geometric mean requires controlling additional accessible gaps beyond these two guaranteed descendants.
