# Insertion ranks read from an unmarked sphere at linear size

Use the [four common rim edges](four-common-rim-edges-for-every-station.md) on the join of a square and a polygon with $m+1$ vertices. Fix the material marker $D$ and the two preparation pillows of that construction. The first write uses the four-face disk. At every later write to a fresh numerical station, use a valid four-face disk together with a fifth face across one of its four distinguished rim edges to the **immediately preceding** centre. The chosen true edge can vary at every write. Only sequences with a valid such chart at every step are counted below.

Let $W_{m,t}$ be the number of different ordered words of $t$ distinct numerical stations achievable this way. Chart choices for the same word count once. For $m\ge5$ and $t\ge2$,
$$
 S_{4m+10t+6}\ \ge\ W_{m,t}/8.
$$
Every word in this formula has the same volume. The first write adds eight tetrahedra to the prepared $4m+8$. Each subsequent write adds ten. The only remaining counting question for this inequality is how the number of **different station words** grows.

## Recovering the word

The only fresh vertex in each write is its cone centre $z_i$. Its old neighbours, as distinct material vertices, are precisely the four fixed vertices $X,H,U,D$, the selected station $T_i$, and $z_{i-1}$ when $i>1$. This follows directly from the vertex set of the two bank disks. Slitting adds no new adjacency between distinct old material vertices and preserves existing ones. Hence the subgraph on all the $z_i$ is exactly a path, and $z_i$ sees exactly one numerical station. The first preparation pillow adds at most the adjacency between $D$ and its original numerical neighbour. The second can add the diagonal $HU$ of the square. Neither changes the induced numerical polygon in the simple graph.

Let $V$ be the square vertex opposite $X$. In the final simple graph $X,H,U$ each have degree at least $m+3+t$. The degrees of $V,D$ are $m+3,t+6$ respectively. Each ordinary station has degree at most seven, as does each $z_i$. Therefore the three highest degrees identify the set $\{X,H,U\}$. The only two other vertices of degree greater than seven are $V,D$. Try both possibilities for $V$. Its neighbours outside these five fixed vertices form the full numerical path obtained by removing $D$ from the polygon. The remaining vertices form the chronological path. Read the unique numerical neighbour of each chronological vertex. At most two choices for $V$, two numerical orientations and two chronological orientations produce words. This proves the uniform factor eight. The [simple-graph decoder](read_four_rail_clock.py) takes just a triangulation. It also works after reconstruction from an isomorphism signature.

## Growing the numerical order one position at a time

Reserve the station $B$ of the first pillow as a permanent guard. Order the free numerical arc from $B$ to $D$. Maintain one unused representative in each open gap of the previously written stations in this arc, including its two end gaps. Start with one representative. At a write choose an accessible gap, subdivide the two consecutive original numerical edges on the sides of its representative, and write the old representative. The two new stations represent the two daughter gaps.

Each subdivision adds four tetrahedra, independently of the history. The star of the actual numerical edge consists of its four original join sectors, or the four corresponding sectors from an earlier subdivision. No port face contains that edge. Every face used by an earlier operation meets it in at most an endpoint. When a tetrahedron on the edge is split, a boundary face containing just one endpoint reappears on its original side. Thus all earlier bank gluings, and the selected chart at the old representative, survive. Both new stations have their original $XUT$ faces on the pre-write interval's actual $XU$ edge. In the pending write they go to the two daughters: they flank the chosen $XUT$ face in the true edge circle, in its two neighbouring numerical tetrahedra, while the other cut face at $XU$ has numerical vertex $D$. The two banks carry the corresponding copies of the four-face prefix and the new centre has a face on each bank's rim edge. In particular both daughter gaps can be written immediately, even after a five-face write. Which other gaps are accessible depends on the history and on the choice of charts.

After $t$ steps the numerical arc contains $t$ written stations alternating with $t+1$ unused representatives. Together with the guard this gives $m=2t+2$. Different successive choices of gap ranks produce different permutations of the written stations. Conversely, reading the final vertices in chronological order gives each rank by comparing it with the previously visited vertices on the numerical path. The initial guard fixes the working orientation during construction; the decoder above already allows both path orientations.

For any deterministic rule fixing a valid chart for each allowed gap at each history, let $G_t$ be the number of allowed gap-rank words of length $t$. Then
$$
                   S_{18t+14}\ \ge\ G_t/8 .
$$
For example, choose uniformly among the $g_j$ allowed gaps after $j$ writes, always retaining at least the daughter choices when they exist. Each realization's probability is the product of the reciprocal branching counts. The entropy chain rule yields
$$
 \log S_{18t+14}\ \ge\ \sum_{j=0}^{t-1}\mathbb E[\log g_j]-\log 8 .
$$
The expectation is over the whole branching process. A single long history with many options does not estimate it with a rigorous lower bound. Divergence, however slow, of the average on the right divided by $t$ would prove a superexponential lower bound along these exact sizes.

## Letting an earlier centre serve as the marker

For the growth criterion one may also use an earlier centre in the role of $D$ whenever its actual four-face chart exists. Keep $X,H,U$ fixed. Require the preceding centre to occur either as that marker itself or on the extra clock face. The new centre still has exactly one ordinary numerical neighbour. Among earlier centres it is joined to at most two, namely the marker and its chronological predecessor. Mark the five original fixed vertices with their roles. This takes at most $(4N)^5$ choices on an output of $N$ tetrahedra. The neighbours of $V$ still identify all numerical stations and their path. There are at most $2t$ edges between the remaining $t$ centres. Specifying a subset forming the chronological path takes at most $2^{2t}$ choices and reading the two path orientations costs a factor of at most four. Subdivisions can again be confined to the genuine numerical edges. Thus the logarithmic loss in reading this wider class is $O(t+\log N)$. The possible sizes for $t$ symbolic writes lie between $4(2t+2)+8+8t$ and $18t+14$, so picking one exact size costs another $O(\log t)$ in the logarithm. An arbitrarily slowly diverging average gap entropy would suffice for this variant as well.
