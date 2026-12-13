# Delaying the axis fusion in the two-pool filling

Delaying a local edge identification gives 42 distinct triangulated balls from the 120 two-pool orders at genus five. The fully immediate version identified every one of those orders. The counts here are an exhaustive computation for the move rule below. [Immediate filling and its material inverse](native-primitive-fillings-and-the-lost-two-hub-registration.md)

Use the coned cut handlebody with its original single \(PW\) edge and single guard triangle over each hub edge \(WF_{x_j}\), where \(x_0\) denotes the fixed site. Process \(j=1,\ldots,g\). The two old facets \(PBF_{y_j}\) and \(PFm_j\) in the primitive annulus specify two occurrences of an edge between the vertices \(P,F\). When they already specify one physical edge, attach the primitive handle immediately. When they give two physical edges, search for two triangles \(PFZ\), one incident to each, with the *same physical* \(PZ\) and \(FZ\). Split the vertex \(Z\) along the two triangle sides in its link and flatten the resulting degree-two bridge. The triangles used in every accepted fusion are checked by the native move and valid-manifold predicates.

The five-face annulus now takes the original eleven-tetrahedron handle. Use surviving occurrences of the original \(WF_{x_{j-1}},WF_{x_j}\) rays at the same boundary vertex. Take the shortest available white boundary rim, break ties by the stored tetrahedron corners, shorten it by boundary layerings and close its last book. End the step there. The two physical \(PF\) edges after the fold can remain separate until a later handle actually needs them joined. If an eligible pair for an obligatory fusion is absent, the run stops. All tests retain the old tetrahedron-corner names through the moves.

The census branches over **all** direct fusions at the prescribed step, keeping the deterministic rule for the boundary rim. Every positive branch multiplicity through genus five was one. Regina recognized a ball for each distinct endpoint isomorphism signature. The final column counts unmarked signatures grouped by number of actual fusions, starting at zero.

| Genus | Input orders | Completed orders | Unmarked balls | Numbers by fusion count |
| ---: | ---: | ---: | ---: | :--- |
| 1 | 1 | 1 | 1 | 1 |
| 2 | 2 | 2 | 2 | 1, 1 |
| 3 | 6 | 6 | 5 | 1, 3, 1 |
| 4 | 24 | 24 | 14 | 1, 6, 6, 1 |
| 5 | 120 | 119 | 42 | 1, 10, 20, 10, 1 |

The exceptional order is \((3,1,5,2,4)\). Steps one, two and four used the existing physical axis. Step three used a unique direct fusion whose faces were eight slots apart on the shared-edge link. Step five had separate required axes and no triangle pair with both remaining directions in common. None of these observations rules out an indirect route. The table agrees with Catalan totals and Narayana rows over the tested range. A proof that the move realizes a particular noncrossing partition, or that this enumerates all outputs in larger genus, would require a separate argument.

The verifier also records each terminal axis degree and the witness faces on that axis. \(X_j^a,X_j^b\) name the two old tetrahedral occurrences on the \(PFm_j\) triangle, while \(Y_j\) names the old conical face at the white midpoint of \(y_j\). For \((2,4,1,3)\) the terminal ball has 132 tetrahedra. Its three \(PF\) edges have degrees \(10,34,14\). Their respective cyclic witness lists are \((X_2^a,Y_2)\), \((X_1^a,Y_1,X_4^b,X_3^b,X_3^a,Y_3,X_1^b)\), and \((X_4^a,Y_4,X_2^b)\). Every fusion has zero net tetrahedron cost. A completed run has \(20g+2+11g+\sum_j(d_j-2)\) tetrahedra, with \(d_j\) the length of its chosen boundary rim.

With Regina available to Python, run the census and read an individual terminal axis inventory as follows. [Verifier](verify_delayed_two_pool_axis_fusions.py)

```
python3 worklogs/verify_delayed_two_pool_axis_fusions.py --all-joins --census 5
python3 worklogs/verify_delayed_two_pool_axis_fusions.py 2 4 1 3
```
