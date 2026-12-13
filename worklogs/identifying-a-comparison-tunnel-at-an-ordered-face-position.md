# Identifying a comparison tunnel at an ordered face position

A drilled comparison can put its meridian at a specified position on the same physical \(PF\) edge as the even numerical and permuted registers. The verifier gives three explicit face tables. Each retains the selected odd site through every later native black-edge restoration. [Executable galleries and class checks](verify_comparison_drill_with_an_ordered_y_port.py) · [Even-register inverse](reading-the-even-packet-after-the-black-edge-restorations.md)

On one side of the old \(Y_1\) face, a tetrahedron \(P,F,u,n_1\) has boundary face \(F,u,n_1\). Subdivide that boundary face at a new vertex \(q\) and cone its three triangles from \(P\). This adds a true \(P,F,q\) triangle on the original edge \(PF\). Its position is next to the old \(Y_1\) occurrence. Neither \(q\) nor the new triangle belongs to the four-edge boundary path of the comparison.

Attach the comparison of \(x_1,x_2\). Starting at the private midpoint \(m_1^-\) of its cap, perform the listed sequence of 2–3 moves. Each move crosses a triangle whose incident tetrahedron has \(m_1^-\) opposite that triangle, so it introduces a true edge from \(m_1^-\) to the other opposite corner. The final move makes \(m_1^-q\) an internal edge with boundary endpoints. Pinch this edge and truncate the resulting annular-link vertex. This local operation drills the proper arc. The class readout below checks which old comparison this tunnel records. [The unmoved comparison co-core](drilling-the-private-co-core-before-restoring-the-black-edge.md)

Truncation turns the old \(PFq\) triangle into a quadrilateral. If \(g\) is the centre of its face fan, the triangle \(PFg\) sits on the same physical \(PF\) edge. Two spokes from \(g\) end on the truncation annulus, at the cuts on \(qP\) and \(qF\). Their triangles and annulus are material incidences. A finite palette can mark the annulus, the registered triangle and its spokes. Its two end circles give the same meridian. In the examples, both end circles represent the nonzero class \([o_1]+[e_1]\) over \(\mathbb F_2\); every other odd-even pair has difference zero. The meridian and the even spot classes are independent. All these equalities are read after the final comparison and checked against the actual triangular boundary chains.

| Starting order | 2–3 moves | Final tetrahedra | Boundary genus | Marked \(Y\) positions around \(PF\), up to cyclic order and reversal |
| --- | ---: | ---: | ---: | --- |
| \((2,4,1,3)\) | 13 | 689 | 3 | \((2,4,1)\) |
| \((1,5,3,6,2,4)\) | 10 | 661 | 4 | \((1,6,2,4)\) |
| \((3,5,1,4,6,2)\) | 18 | 853 | 4 | \((1,4,6,2)\) |

The executable separately checks that the very same \(PF\) edge carries the numerical and prescribed even lists, with both positions linked to the correct private centre. Regina recognised these three outputs as handlebodies of genera 3, 4 and 4 after simplicial simplification. The option `--recognise` repeats these homeomorphism-type checks alongside the boundary and integral homology tests.

For the first input the gallery passes through the two old cap sectors at the first odd spot and through the expendable \(Y_3\) sector adjacent to \(Y_1\). Its other main passage is through the original root. Using this construction in a growing count requires a stock with many registered odd positions and total routing and disk size below the retained logarithmic count. [Counting with sparse ordered odd registrations](disk-cuts-and-repeated-homology-classes-in-matching-fillings.md)

## From the marked tunnel to a closed sphere

For the first row, two disjoint old normal disks of 203 and 28 pieces survive the gallery and miss the entire 50-triangle tube annulus. Fill this annulus with 56 tetrahedra, extending the two normal coordinate vectors by zero. Deleting the marked filling tetrahedra recovers exactly the original 689-tetrahedron drilled exterior, as checked by its unmarked isomorphism signature. Cutting along the two disks produces a ball of 13,651 tetrahedra in Regina's subdivision. Coning its boundary gives a closed 14,791-tetrahedron triangulation recognised as \(S^3\). These are the sizes of this explicit implementation. In the general theorem the subdivision and capping costs are linear in the input and total normal disk size.

The filling can be performed before or after the cut in this case since the disks miss the annulus. With transverse intersections the general construction cuts punctured disks and fills the resulting tube segments. Its inverse counts only the two original disk pairs in this example. [Closed-sphere verifier](verify_sphere_after_refilling_an_ordered_comparison_tunnel.py) · [Old normal disks after the gallery](verify_meridians_after_a_moved_comparison_drill.py) · [Refilling and the counted inverse](disk-cuts-and-repeated-homology-classes-in-matching-fillings.md#refilling-the-marked-tunnels-after-cutting-the-old-disks)
