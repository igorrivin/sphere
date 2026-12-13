# A bounded-cost exchange of two blocks of active meridians

A 28-triangle annular fold merges two disjoint blocks of numerical sites into one true meridian class. The two blocks can grow independently without lengthening the annulus. A marked numerical circle and two assignments survive the operation.

The starting stock is $C_4*C_{51}$ with numerical stations $H_i$ at long slots $3i+2$, for $0\leq i<16$. A source is the preceding four-cell gap. For an unchanged numerical site, track its actual source and target flags on each equatorial side, designated 0 and 1 in the original stock. Two such flags are in the same class when they specify the same material pole $P$, true $PU$ edge, and true $PG$ edge. For a target the two faces must also share the same true $PH_i$ edge. Equality of material endpoints alone would give a different count.

Use the [backed print](verify_readable_pair_on_slit_stock.py) to join $7$ to $3$, then its neighboring source $8$ to target $2$ from the other side. The first print costs 54 tetrahedra and the second costs 54. Subdivide the second backup at its private midpoint for another two tetrahedra. Let

$$A=\{4,5,6\},\qquad B=\{0,1,9,10,11,12,13,14,15\}.$$

Write $A_0,A_1$ for the original flags of sites in $A$ on their two sides, and use $B_0,B_1$ in the same way. Each symbol includes both the source and the target flags. The table reports the partition of the **same surviving flags** at three stages.

| Stage | Classes of surviving flags |
| --- | --- |
| After $7$ to $3$ | $A_0\cup B_0$, $A_1$, $B_1$ |
| After preparing $8$ to $2$ | $A_0$, $B_0$, $A_1$, $B_1$ |
| After the annular fold | $A_0\cup B_1$, $A_1$, $B_0$ |

In the middle row the classes $A_0$ and $B_1$ have the same pole and the same actual $PG$ edge. Their two respective $PU$ edges are exactly the two outer rims of the annulus. The fold identifies these rims and retains the common $PG$ edge as a single lookup direction for both blocks. The surviving full class changes which original sheet it uses on $B$. This proves a merger that can be missed by counting either only active labels or only material poles.

The [native certificate](verify_meridian_class_exchange.py) specifies all 28 face occurrences of the annulus, checks its two rims, tests the three partitions, and verifies the resulting manifold with `--recognise`. The bank replacement costs 76 tetrahedra, giving a sphere with 390 tetrahedra. Its marked circle has 58 edges and contains the original 51 station vertices in order. The independently marked assignments from $7$ to $3$ and from $8$ to $2$ have lengths three and two. Their interiors miss the clock and each other. These marks require a fixed palette. They permit reading the two unordered pairs using only the marked triangulation.

The two block sizes can increase independently. Inside block $A$ choose the ordinary long edge at slot $3\cdot5+2$, and inside $B$ choose the one at $3\cdot12+2$. The four original tetrahedral sectors at each of these edges remain present throughout both prints and the fold. No panel of the annulus contains either edge. On each equatorial side the two sector rays at that edge represent the source and target class of its own block, as verified in all three rows of the table. Replacing a long edge by a path of four edges adds three ordinary stations, for 12 tetrahedra, and one further numerical site with the same two side signatures. This subdivision commutes with all the local face gluings in the two assignments. The ambient sphere stays fixed, and the numerical circle follows the subdivided edge. Thus the same 28-face certificate exchanges blocks of sizes $3+r$ and $9+s$ for all $r,s\geq0$, inside a sphere of size $390+12(r+s)$.

The first and last rows each have one full class and two partial classes. Repeating the exchange for independently chosen intersecting pairs requires the two classes at the next fold to share the same surviving $PG$ edge again. The table proves this incidence at one exchange of arbitrarily large blocks. An iteration would need this condition, together with disjoint surviving assignments, at further exchanges.
