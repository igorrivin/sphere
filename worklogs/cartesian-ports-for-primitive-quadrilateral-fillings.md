# Recombining triangle panels after a primitive filling

A twelve-face annulus in the two-rail construction admits a 24-tetrahedron filling. Its two quadrilateral disks can use either cyclic ordering of the two printing rails. More importantly, the other type of disk can be assembled **after** the cut, from panels belonging to different pre-cut disks. In the chart below all four pairings of the two daughter rails become available after the first filling. Six successive fillings then remove six units of first Betti number, preserve six numbered target pairs throughout, and return their connected component to a recognized three-sphere. [Earlier primitive filling and its geometric dual](primitive-quadrilateral-fillings-that-keep-both-target-marks.md)

## A local product of choices

Draw the planar graph $K_4$ with outer triangle $OWX$ and interior vertex $Y$. Divide each triangular region into three triangles using its own private centre. Write $F_0=OWY$, $F_1=WXY$, and $F_2=XOY$ for the resulting three-face panels. The two opposite printing rails are $OW$ and $XY$.

| Disk | Panels | Shared interior diagonal | Boundary, in order |
| --- | --- | --- | --- |
| $+$ | $F_0,F_1$ | $WY$ | $O,W,X,Y$ |
| $-$ | $F_0,F_2$ | $OY$ | $O,W,Y,X$ |

Take two embedded six-face disks of the same type, with the same ordered corner vertices, which meet exactly in their two true opposite rail edges. Their union is an embedded twelve-face annulus. Fold each two-edge rim into a single edge on each bank and cone the resulting sphere. This adds twelve tetrahedra per bank. For a cap and the target region joined by two separate necks, the annulus rim traverses both necks and meets the retained reducing sphere once. Its integral filling removes the corresponding $S^1\times S^2$ summand, as in the earlier primitive-filling argument. Distinct rail copies, or disks sharing an extra edge or centre, do not meet the stated incidence hypotheses. [Annular filling and slope](folding-two-rail-pairs-on-a-framed-annulus.md)

In a $+$ filling the two old $OY$ edges are the sides of one boundary bigon. The bank folding makes them the same true edge. A new bank copy of $F_0$ can now be attached to an old $F_2$ from **either** participant along that $OY$. More generally, take a collection of $F_0$ panels and a collection of $F_2$ panels incident to this one true edge. Any pair meeting precisely in that edge, with matched endpoints and six distinct material vertices in the union, is an embedded $-$ disk. Its $OW$ occurrence is chosen by its $F_0$ panel and its $XY$ occurrence by its $F_2$ panel. Thus when both families use two distinct daughter rails and all four pairs have the stated intersections, the four disks realize their Cartesian product. Exchanging $OY,F_2$ with $WY,F_1$ gives the other sign. The sets of available daughter rails must be checked at subsequent fillings.

## A six-pair sphere with an inverse

Use thirteen source pages, one real and one spare page per target, and the two opposite gaps of the disk-book construction. Every source prints to a different real target. Sacrifice both target spheres of the first source, then alternate the sacrificed rail. On each resulting doubly tagged cap take the panels from the negative bank of its right source. Target-side surgery panels come only from spare pages. The two target orders have independent physical registrations.

- The $OW$ receiving tip lies outside the outer $OWX$ triangle. A one-edge material path connects it to a station in the angular order about the disk-book binding.
- The $XY$ receiving tip is the centre of $F_1$ on its real target page. It occurs as a third vertex of a triangle on the true target edge $WX$. The cyclic order of these occurrences numbers the second alphabet. Each clock has a marked origin and direction.

Use the same finite roles for all target stations, all print edges, all bank flags and all angular cap vertices. Each marked surviving print reaches one numbered receiving tip. At its source endpoint, the marked bank edge reaches a cone apex with a unique angular cap neighbour. Group the labels by that neighbour. The verifier reads the two numbers from the final edge rotations. The original target permutation is used to construct the test and check the decoded answer. [Native verifier, explicit six-step program and recognition](verify_cartesian_quadrilateral_ports.py)

The target permutation in source order is $(7,6,2,9,12,5,11,8,3,4,0,1,10)$. The initial component has first Betti number six. The program uses signs $+,-,+,-,-,+$. Five steps after the first use a disk with panels from different origins. Every step checks the embedded annulus directly in the current face pairings and adds 24 tetrahedra. The ordered Betti numbers are $6,5,4,3,2,1,0$. Before the first filling and after each of the six fillings the inverse gives
$$
\{0,4\},\quad\{1,10\},\quad\{2,6\},\quad\{3,8\},\quad\{5,11\},\quad\{9,12\}.
$$
The final component has 6,874 tetrahedra. Sphere recognition is performed on a copy after decoding. Run the verifier with `--recognise` in a Python environment with Regina.

The construction uses a linear number of pages and at most one constant-area filling per retained pair. For $2r$ numbered targets, even a fraction $\exp(-O(r))$ of all perfect matchings would give $\log S_N=\Omega(N\log N)$ along a subsequence after forgetting all finite-colour marks. The Cartesian product proved here is local. A bound on the number of matchings for which the required panel intersections persist at *every* step would turn it into a counting result.

For a thinner gain the construction can discard a much larger fraction. Let $p_r$ be the fraction of unordered perfect matchings of the $2r$ numbered stations that admit a complete, readable filling in at most $Cr$ tetrahedra. Count each matching once, regardless of how many filling orders witness it. The inverse above and the finite marking palette give
$$
 \log\max_{N\leq Cr} S_N \ \geq\ \log( (2r-1)!! ) + \log p_r-O(r)
   \ =\ r\log r +\log p_r-O(r).
$$
Indeed the possible sizes cost at most $\log(Cr+1)$ and the markings cost $O(r)$. Thus even $p_r\geq r^{-r}\exp(r\log^*r)$ along an unbounded sequence suffices for an iterated-log gain. The six-pair certificate does not estimate $p_r$.

An alternative for constructions that add one readable pair at a time is to count *distinct endpoint pairs* across all available locations. Suppose $2r$ stations are numbered at the outset, every history preserves its previous pairs, and with $2s$ stations left each history offers at least $s f(s)$ distinct unordered pairs. Choose one legal continuation per pair. A completed matching has at most $r!$ pair orders, so the number of completed matchings is at least $\prod_{s=1}^r f(s)$. For example, $f(s)$ of order $\log(s+1)$ would already yield $r\log\log r-O(r)$ nats before the marking cost. This criterion allows different source locations to cover different target subsets.
