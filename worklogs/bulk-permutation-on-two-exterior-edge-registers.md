# One bulk weld registers a permutation outside its ideal vertex

For every permutation on $p\ge3$ letters there is an $8p$-tetrahedron ideal face table with a single vertex of link genus $p-1$. Two edge rotations, both disjoint from that vertex, read the permutation by comparing the identities of $p$ true edges. Compressing the singular link along a two-edge loop can cost four tetrahedra and preserve every registered edge. This gives a bulk completion problem in which neither of the original page bindings needs to survive.

## The two exterior readings

Use two joins $C_4*C_p$. In the first choose the short edge $QH$ and number the long-circle vertices $b_1,\ldots,b_p$. In the second choose the short edge $Q'D$ and number the long-circle vertices $h_1,\ldots,h_p$. Open all the indicated book faces and pair the opposite ambient banks using
$$
                      Q\,H\,b_i\ \longleftrightarrow\ Q'\,h_{\pi(i)}\,D .
$$
The [transverse book](coidentifying-cohort-tips-on-one-edge.md) accepts every bijection in this formula. At each gap of the host $QH$ the corresponding donor edge $Q'h_{\pi(i)}$ was cut only once. Its link interval connects the two ends of that same gap. Thus $QH$ is still one true edge with its old sectors in their old cyclic order. Interchanging the roles gives the same assertion at $QD$. All $b_i$ become $D$ and all $h_i$ become $H$, with $p$ distinct true $HD$ edges $e_i$ from the $p$ separate pairs of page tips. The sole ideal vertex is $Q=Q'$. Its link has genus $p-1$.

Let $R$ be the other short-circle neighbour of $H$ in the first join, and $U$ the other short-circle neighbour of $D$ in the second. Every tetrahedron on $HR$ and on $DU$ survives. The true triangle through $HR$ in sector $i$ contains $e_i$; the true triangle through $DU$ in donor sector $\pi(i)$ contains that very same edge. Hence the two exterior rotations read $\pi$ even after both page bindings cease to be single edges. This reading uses ordinary edge flags, with at most $(24N)^2$ choices on $N$ tetrahedra. In particular the ideal tables realize at least $p!/(192p)^2$ unmarked types. Paths to the exterior orders and labels on individual letters are unnecessary.

## The compact core and the compressing words

Truncate $Q$. In every incident frustum project away from its $Q$ corner onto the opposite face. These projections agree under the face pairings and provide a deformation retraction of the compact core. The image is the quotient of the two original no-$Q$ balls by identifying their corresponding marked radial edges $Hb_i$ and $h_{\pi(i)}D$. Indeed, the no-$Q$ part of either join is the join of a two-edge path and $C_p$, a ball. The opposite faces of the cut panels are precisely the marked radial edges. All other identifications are those of the original no-$Q$ balls.

In each ball the radial edges form an embedded star in a boundary disk. That ball retracts onto the star relative to the star itself. One explicit collapse first takes the ball to the boundary cone disk on the corresponding end of the short path. The disk then collapses onto its radial edges by deleting its rim edges with their incident triangles. Alternatively the star inclusion is a cofibration and a homotopy equivalence between contractible spaces. These retractions descend through the edge identifications. The compact core therefore has the homotopy type of the theta graph with vertices $H,D$ and edges $e_1,\ldots,e_p$.

Write $h,d$ for the two directions of $QH,QD$ in the singular vertex link. The two banks at position $i$ give two link edges from $h$ to $d$. Each projects to the oriented $e_i$ under the radial retraction. For distinct $i,j$ the loop using one bank of $i$ and one bank of $j$ thus represents the primitive generator $e_i e_j^{-1}$, based at $H$. Its two link edges give a simple closed curve. The abelianization of this class is nonzero, so the curve is nonseparating on the orientable vertex link.

## Four tetrahedra for a two-edge compression

Take the two corresponding $QHD$ faces. They share the true sides $QH,QD$, while their true $HD$ sides $e_i,e_j$ are distinct. The faces make a two-triangle disk with interior vertex $Q$ and boundary the two-edge circle $e_i\cup e_j$. Slit along its faces and insert the cone on its double. This is four tetrahedra: two for each bank, with one fresh apex. The two rim edges stay distinct. All tetrahedra on $HR$ and $DU$ stay in place with their original registered $HD$ sides. The link of $Q$ is cut along the specified loop and each new boundary circle receives a cone disk. Since the loop is nonseparating, $Q$ stays one vertex and its link genus decreases by exactly one.

In the truncated space this is a two-handle attachment. To see the attachment, restrict the inserted ball to small neighbourhoods of the two copies of the interior point of the parameter disk, one on each bank. The two cap disks there replace an annular neighbourhood of the link curve. The part across the annulus is the product of its filling disk and an interval. The rest is an enlargement of the old boundary collar. Van Kampen therefore kills $e_i e_j^{-1}$ and preserves the remaining free group of rank $p-2$. The operation needs neither a fold identifying $e_i,e_j$ nor a recorded matching of surgery caps. For a pair on a long circle, the same construction through the opposite source pole kills the lone generator and produces a genuine sphere with the two original stations coidentified.

## The rotation update on registered arcs

Keep the bipartite graph in the oriented vertex link whose vertices are the actual $QH$ and $QD$ directions and whose edges are the registered $QHD$ faces, coloured by their actual $HD$ edge. Pick two arcs $a,b$ with different labels in one cell, meaning that both join the same $h$ to the same $d$. Their counterclockwise rotations at these two vertices have the form
$$
                    h=(a,U,b,V),\qquad d=(b,W,a,Z).
$$
Use the oriented loop which goes out along $a$ and returns along $b$. Its left side follows the interval from outgoing $a$ to incoming $b$ at $h$, and from outgoing $b$ to incoming $a$ at $d$. On the registered arcs alone, the four new cyclic rotations are consequently
$$
\begin{array}{ll}
h_+=(a^+,U,b^+), & d_+=(b^+,W,a^+),\\
h_-=(b^-,V,a^-), & d_-=(a^-,Z,b^-).
\end{array}
$$
Both $a$ and $b$ now have one copy in each of $(h_+,d_+)$ and $(h_-,d_-)$. Each uncut arc retains the pair of sectors containing its ends. The two new cap centres in the link contribute unregistered spokes and do not alter these cyclic orders. At later stages a two-edge loop joining different previously merged generator classes still kills their free-basis difference and lowers the genus by one. A loop between labels in one class has no such guarantee.

At the initial cell each label has two adjacent bank arcs at each end in the registers' cyclic orders. The sector between its mates is occupied by donor sectors at $h$ and host sectors at $d$. Orient one mate from $h$ to $d$ with the donor on the left. The donor side is counterclockwise from this ray at $h$, and the host side is counterclockwise from the reversed ray at $d$. Thus the same mate immediately follows the first at both ends, among the registered arcs. For the first cut, choose this first mate for both $i$ and $j$. The uncut mate of $i$ then lands in $(h_+,d_-)$ and that of $j$ in $(h_-,d_+)$. Together with the two copies on each diagonal the merged generator class is represented in all four new cells. This statement concerns the first split; later uncut mates need not remain adjacent.

## A single reference edge with many reusable faces

For each side instead take $p$ copies of $C_4*C_3$, all slit at the corresponding triangular face $QHT$. Cyclically join their two banks at this face. This is a sphere: equivalently it is an iteration of one-face disk sums. The resulting $p$ seam faces share the same three true edges $QH,QT,HT$. In each bead take as its data tip the numerical vertex next to $T$ in a fixed direction. Denote its position by $i$. Make the analogous stock on the donor, with names $Q',D,T'$ and data tips $h_j$. Use all $p$ data pages and exactly one seam face per stock in the transverse weld: the extra page matches $QHT$ to $Q'T'D$. All $T,b_i$ then have material value $D$, and $T',h_j$ have material value $H$. The extra reference edge $e_0=HT=DT'$ remains distinct from the data edges. There are $2p$ actual $QHD$ faces on it, namely the two banks of the matched seam and the $p-1$ uncut guard faces on each side. Initially they all use the same true $QH$ and $QD$.

The cost is exactly $24p$ tetrahedra. The polar link has genus $p$, with all other vertices regular. In the radial retraction the no-$Q$ bead balls of each initial stock join along their shared marked interval. Each ball retracts onto that interval and its private data interval, fixing both. Gluing the retractions gives the theta graph on the $p+1$ true edges, including the reference.

One ordered edge flag suffices for the two readings. Walk around the true $e_0$. Whenever the third vertex of a triangle on it is another material $D$, read the other $HD$ edge of that triangle. This finds each host datum once, at its original $HTb_i$ face. Whenever the third vertex is another $H$, the corresponding edge reads the donor datum, at $DT'h_j$. The two subsequences give the two cyclic orders. A two-panel compression against $e_0$ cuts its edge link at only one position and inserts an interval there. The fresh faces at $e_0$ have third vertex $Q$ or the fresh cone apex. Thus the order and identity of every reader face survive.

There is also a zero-tetrahedron change which restores both lookup directions after one compression. Cross-pair the opposite banks of the two copies of its cut reference face. The $QH$ daughters coalesce, as do the $QD$ daughters. The reference edge splits in two. The new interval containing the cap tetrahedra closes into a degree-two reference fragment containing no reader, while the other reference fragment has the full old circular reading. The material vertices $Q,H,D$ stay single. On the truncated core the cap disk now equates the chosen data edge to the **degree-two** fragment. Thus this particular switch restores the original free rank and lookup directions. It supplies no net compression. For a different seam switch the two reference fragments inherit the two actual intervals between the switched faces. The relation follows whichever interval contains the cap triangle.

A sequence of link compressions giving a sphere link and whose projected words normally generate the initial theta group gives $S^3$ by van Kampen and the Poincaré theorem. If such completions for $p!\exp(-O(p))$ distinct permutations take a uniform $o(p\log p)$ tetrahedra while preserving the two exterior readings, the completed family has superexponential growth. The first compression is always available. Further two-edge loops require the right actual directions after the preceding cuts. No bound on the total lengths of a complete system is established here. [Native verifier](verify_bulk_permutation_edge_registers.py)
