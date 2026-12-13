# A permutation register on one source rim and the disks at its receivers

Place all donors before all receivers in the two-direction book. In donor order choose a bijection to the receivers. The two recorded stations of write $i$ are the donor's adjacent anchor $d_i$ and the actual receiving station $b_i$. This experiment uses one numerical $Gu$ for both station lists. An opening, by itself, performs the following operations.

1. Start its cap with the ordinary head and the first visit to the common sensor. Refan these five steps with $W_i$ if a suffix remains. Carry the payload across the first sensor on the shore containing the next donor. On the other shore pillow the $Gv d_i$ and $Gv W_i$ faces, printing $d_iW_i$. Then carry its other payload end across that shore's reversed three-step head $v,A_i,q,v$.
2. At the receiver, the two physical faces $qvW_i$ and $qvb_i$ use the same numerical $qv$. A 0-to-2 pillow there makes $W_ib_i$. Its two copies of $qvW_i$ offer two choices for the corresponding triangle of the short cap equator. Choose the copy for which the $d_iW_i$ and $W_ib_i$ directions agree in the cut link of $W_i$.
3. Use the actual cap equators, private payload and sensor disks, and lower transport triangles as a two-dimensional support $C$. Keep all equatorial triangles in this finite test, including every occurrence in a long fan. The checks take place before any common-run replacements. Write $F_i$ for the two copies of $qvb_i$. They share their true $qb_i$ and $vb_i$ edges and have the two daughter $qv$ rails as boundary. Thus $F_i$ is a two-triangle disk with interior point $b_i$. The $F_i$ have disjoint interiors. Their boundaries can meet and can share a daughter edge.

The [native verifier](verify_target_pillow_receiver_duals.py) builds the physical tables and checks the following separately. Each $d_i,b_i$ has an incident triangle on the original numerical $Gu$. The directions from $W_i$ to both station marks belong to the same component of its link cut along $C$. At either station its direction to $W_i$ agrees with its direction to $u$. Binary boundary-matrix reduction calculates the first Betti numbers before and after adjoining all $F_i$. This construction keeps the actual donor-to-receiver edges; no estimate for their cost after shortening follows from the matrix calculation.

For the four writes with successive target ranks $(2,0,3,1)$, the final raw sphere has 786 tetrahedra. Regina recognises it as $S^3$. The two Betti numbers are 4 and 0. Direct calculations for $(0,1,2,3,4)$, $(4,3,2,1,0)$, $(2,0,4,1,3)$, $(2,3,0,4,1)$, $(3,1,4,0,5,2)$ and $(0,3,2,5,1,4)$ give $m$ and 0 for $m$ writes. The checks do not assert the two ranks or admissibility for arbitrary permutations.

## A private return past a spanning disk

In the link of $b_i$ cut by $F_i$, the $W_i$ and $G$ directions lie on opposite sides. A prospective dual curve travels along $W_ib_i$, crosses $F_i$ there, and goes back to the same $W_i$ bank near $q$ or $v$. The return must avoid the complete carrier and all the $F_j$. The verifier searches the link of each of the two poles. It starts only in tetrahedra incident to the two numerical $qvW_i$ faces on the chosen $W_i$ side. It ends in a tetrahedron of the physical $Gqb_i$ or $Gvb_i$ face. Allowed tetrahedra belong to this job's own new cells and its three neighbouring receiver slots. Consecutive tetrahedra must share a face at the chosen pole outside the complete forbidden set. A positive gallery gives a return germ with a specified side at both ends. Simultaneous regular-neighbourhood charts and disjoint return tracks are further conditions for surgery on a doubled retained piece.

For $(2,0,3,1)$ exactly the last two rows have such a return. They each use four tetrahedra at $v$. Their bridges are never used later; the first two bridges have one and two later traversals respectively. In the other listed permutations the same private test accepts exactly the right-to-left maxima, again in four tetrahedra at $v$. In the increasing example it accepts the last row alone. In the decreasing example it accepts all rows. This is an observed criterion for this particular test.

There is an exact entropy limitation if this criterion holds. Let $c(m,r)$ count permutations with precisely $r$ right-to-left maxima. Their generating function is $x(x+1)\cdots(x+m-1)$, from insertion of the new smallest letter. Exactly the last insertion position creates a record. Evaluation at $x=m$ gives

$$
 c(m,r)\,m^r \le m(m+1)\cdots(2m-1) \le (2m)^m.
$$

Put $d=m-r$. Since $(2d-1)!!\ge d!\ge(d/e)^d$, with the empty product interpreted as one,

$$
 \log c(m,r)-\log((2d-1)!!) \le O(m)+d\log(m/d)=O(m).
$$

Thus restricting to a prescribed record count cannot give a superlinear logarithmic gain by cancelling those handles and charging arbitrary pairings for the others. A remedy would need further returns, a more economical inverse for the residual cuts, or more incidences printed per independent cut.

## Immediate-successor guards

There is an all-size calculation for an abstract two-ended slit in the ribbon tree. Put the fresh sources in increasing order before all the targets. Let $P$ be the boundary interval running from the current source to its target $x$, in that order. Consider the reconnection that projects the new end of a crossed band on the $P$ shore to $x$, and its other new end to the current source. The band crossing nearest the source is the designated sensor and has its own short local transport. For an ordinary payload colour the indicated reconnection gives the following interval rule. This geometric hypothesis on the projections is part of the rule. The calculation does not prove it for every sequence of native moves.

A mixed band from an old source to target $a$ is visited at ranks in $(a,\infty)$. A band with two target ends $a<b$ is visited at ranks in $(a,b)$. Two old source ends can be discarded. At a write $x$ inside one of these intervals, its lesser target end projects to $x$ on the $P$ shore. Its greater end, when finite, projects to the new source on the other shore. Consequently each crossed interval $(a,b)$ is replaced by $(a,x)$ and, for finite $b$, $(b,\infty)$. The fresh payload starts at $(x,\infty)$. One must keep multiplicities; a job can traverse the same colour several times.

A colour born at $x$ is visited exactly once if and only if a larger future target exists and the first such target $y$ is the smallest of the larger future targets. Immediately after that visit its only interval is $(x,y)$. For a uniform permutation, conditional on having $k>0$ larger targets in the suffix, the event has probability $1/k$. With $m$ positions the expected number of once-visited colours is $\sum_{j=1}^m H_{j-1}/j$, where $H_0=0$ and $H_j=\sum_{k=1}^j 1/k$.

Replace each data target $x$ by consecutive writes $2x,2x+1$ and omit the receiving pillow on the second write. In the interval model each data colour is visited exactly once, by that guard. Every older interval crossed at $2x$ splits into intervals missing $2x+1$. Every older interval missing $2x$ also misses $2x+1$ because neither target was previously used and they are consecutive. Thus the guard visits only its data colour among the existing payloads. The intervening data alphabet still has $m!$ assignments.

Run the native verifier with the option `--successor-guards` and data ranks `2 0 3 1`. All four guard returns have just the sensor and the designated data colour. There are 1,450 tetrahedra and the repaired ranks are 4 and 0, exactly half the corresponding ranks before filling when the four guard pillows are also printed. The guard introduces no extra receiver disk in this measured stock. The verifier also permits full three-dimensional paths between the two local sides of each data receiver disk using cells of its own write, its guard, and the adjacent source and receiver slots, avoiding the carrier and every disk. The four shortest gallery lengths in these private regions are respectively unavailable, unavailable, 20, and 20. Thus a unique later data visit does not suffice for a return confined to those two jobs.
