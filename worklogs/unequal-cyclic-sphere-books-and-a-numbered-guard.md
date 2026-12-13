# A long guard register in a ring of unequal sphere books

A single sheet with $m$ numbered slots can share its two working edges $OW,xW$ with arbitrarily many ordinary receiver sheets. Increasing the size of the guard by one slot adds 288 tetrahedra. Each guard slot has a private vertex visible on a separate numerical edge. Its attachment to a receiver is readable from one side of the material receipt after all the two-write operations below. This gives a linear-size supply of permanent slot-to-receiver attachments. The old indices of the used receivers are separate data. [Native verifier](verify_mixed_cyclic_guard.py)

## Joining different sheets

In sheet $s$, take the two sphere books with row lengths $p_s,q_s\ge1$. The original book has $284(p_s+q_s)+6$ tetrahedra. Prepare each of its $p_s+q_s$ station ears by the four-tetrahedron construction. There is a separate triangular face $P_s=OxW$ on the spare numerical $Ox$ edge $k_s$, of degree two. The three vertices of the face are distinct. Cut the sphere at this disk and keep both banks. The cut piece is a ball with a boundary formed by the two triangles joined along their rim. Glue the positive bank of piece $s$ to the negative bank of piece $s+1$ cyclically, respecting $O,x,W$. This gives $S^3$. Identify each cut ball, relative to the marked boundary hemispheres, with one angular sector between disks having a common unknotted rim in the ordinary sphere. The identifications of the boundary spheres extend to the balls. The links around the three rim edges are the cyclic concatenations of the individual link intervals. Thus $OW,xW,k$ each become one true edge. The registered long numerical axes and station ears are disjoint from the cut interiors. Subdividing $k$ at $u$ costs its degree $2d$, where $d$ is the number of sheets. The prepared volume is exactly

$$
288\sum_{s=1}^d(p_s+q_s)+8d .
$$

This also gives the $OuW,uWZ_s,xWZ_s$ facets of the usual six-face reset in every ordinary sheet. Their numerical incidences inside that sheet are the same as in the equal-sheet construction. At the two pooled edge circles, joining another sheet inserts its entire interval between the previous two cut ends. [Two-list spheres](two-private-pole-streams-with-a-common-link-vertex.md) · [Local reset and its bank intervals](two-writes-in-a-cyclic-receiver.md)

## Reading the long guard

Use a $(1,m)$ guard and its second numerical rail $g$. Number the $m$ private ears in its second row. Write $D_i$ for the fourth vertex on the registered side of the $i$-th $OxW$ face. Each $D_i$ occurs among the link vertices of the true edge $g$. These vertex occurrences use the faces $gD_i$, so they also identify the actual fourth corner when the opposite side of the gate changes. Marking $g$, the registered vertex colour, a starting sector, and an orientation recovers the linear slot order.

Here is the finite block check for this registration. Before the one-row books are joined, each fixed block has one incoming and one outgoing port tetrahedron. They are incident on opposite sides of the *same* $OxW$ triangle, as in the construction of `fixed_pair`. Removing their two adjacent intervals in the link of the block's long $Ox$ edge leaves one interval, which carries the interior of that block's numerical register into the concatenated edge link. The first and last blocks have only one chain neighbour. Preparing the ear moves the selected gate onto a degree-five edge and takes one sector out of the long circle. The remainder is unchanged outside the two numerical flanks of that gate. The following check on the head, middle and tail of three blocks gives the surviving registrations. Numbering the link positions cyclically in the verifier's native orientation, the degree is 119 and the three sets of occurrences are

| guard slot | sectors at the true edge |
|---|---|
| 0 | 1, 6, 10, 15, 19, 108, 112, 116 |
| 1 | 28, 32, 36, 40, 45, 49, 54, 58 |
| 2 | 67, 71, 75, 79, 84, 88, 93, 97 |

A repeated interior block has the same two port gluings and ear flanks. Its remaining link interval has length 39, with eight registrations of its private vertex. The end ports are fixed, including the spare used to join the two rows. Thus $g$ has degree $39m+2$, and erasing all directions other than the registered ones gives one run of eight copies of $D_i$ per slot in circular order. The one-block and two-block end cases give degrees 41 and 80 with the same multiplicity. The two sides of an ear may have different fourth vertices. Only the indicated side is used for the numerical registration. [Fixed block and port definitions](verify_private_poles_at_a_common_link_vertex.py) · [Ear construction](verify_renewable_midpoint_spares.py)

Take $r$ distinct ordinary $(1,2)$ receivers and $r$ different guard slots. In each fresh receiver $j$, write the chosen guard slot to $B^1_j$, perform the three local resets there, then write $A_j$ to its own $B^2_j$. Immediately before the first write every guard slot still available is outside the receiver's interval at both working edges. The two-write bank calculation therefore applies. Its second cut encloses only the two local receiver stations. All remaining guard slots and all remaining fresh receivers stay on the working edges, including when the next slot is in the same guard sheet. The first receipt's numerical edge and the fourth vertices of its incident tetrahedra lie outside all later moves. Consequently a marked first-receipt face joins the chosen registered fourth vertex $D_i$ to a vertex of the same anonymous receiver that contains the second receipt. Every use adds 16 tetrahedra. The verifier executes three reversed guard slots at three fresh receivers and independently recognizes the resulting 3,824-tetrahedron sphere.

The verified attachment provides the guard index for a receiver. To count arbitrary permutations through those receivers one must also recover an independent label for each of them. The original $ux$ rank keeps the exterior sectors of the spent sheets, and the two-write calculation detaches their receiver bodies from those sectors. The guard-to-receiver matching by itself therefore supplies no factorial lower bound.
