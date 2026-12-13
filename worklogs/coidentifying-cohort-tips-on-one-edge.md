# Coidentifying selected stations on one true edge

Let $QH$ be an edge of the short circle in $C_4*C_m$. The numerical circle has one triangular page $QHB_i$ per vertex. Two native welds turn an arbitrary set of $t\ge 2$ distinct $B_i$ into one material vertex. In the spherical weld the original edge has $t$ daughters. In the transverse weld it stays a single edge, and one vertex link acquires $t-1$ handles.

## A spherical donor with one material tip

Give the short circle of $C_5*C_{2t}$ the cyclic labels $0,1,2,3,4$. Set $Q=0,H=1$. Use the $t$ even sites of the long circle for the donor's pages. First weld the two embedded books with their sector orders matched. Each slit sphere is a ball, so their sum is a sphere. Each selected old station now equals its corresponding even site.

Contract the $t$ edges from pole 3 to the even sites. Each has four incident tetrahedra. Its link is the square with opposite pairs $2,4$ and the two neighbouring odd sites. These four vertices and the two current endpoints are all distinct, including after earlier contractions. No tetrahedron is incident with two of the contracted edges. Flattening one edge removes its four tetrahedra and pairs the two cone disks on its square. The next edge still has the same embedded square and embedded four-tetrahedron ball. The book weld affects no facet of these balls since pole 3 is adjacent to neither 0 nor 1. These are ordinary PL edge contractions preserving the sphere. This also permits performing the contractions in the donor first.

Exactly $6t$ donor tetrahedra survive. Its $t$ pages share the same material tip $D$. The $QD$ spokes are distinct true edges, as are the $HD$ spokes. The old numerical edges survive, including any that become loops. The common $QH$ of the original embedded book splits into $t$ sector edges.

## A renewable edge with one ideal vertex

Again take a host book with binding $QH$ and distinct, previously unused tips $B_i$. In $C_4*C_{2t}$, take a donor book bound on the short edge $Q'D$, with even numerical sites $H_i$. Match each $QHB_i$ to $Q'H_iD$ and join opposite oriented banks. This identifies all selected tips with $D$ and all $H_i$ with $H$.

The host $QH$ edge link is cut into $t$ intervals. At each cut the true edge $Q'H_i$ of the donor was cut only once. Its link interval joins the two old ends at that same cut. Thus all $QH$ sectors return to one true edge with the remaining sites in their former cyclic order. Exchanging sides gives the identical conclusion for $QD$.

At $H$, the cuts in its link form a star. Each star edge receives its own donor sphere slit along one arc, because the donor $H_i$ were distinct. These disk insertions preserve the link sphere, also at their common endpoint. The argument at $D$ is the same with sides reversed. All other old links away from $Q$ are unchanged. The link of $Q$ is a closed connected orientable surface. Every incident edge direction has a circular link, and opposite ambient banks were matched consistently.

Relative to the disjoint union, the vertex count drops by $2t+1$. The families $QH,QD,HD$ each lose $t$ true edges. No other edge changes equivalence class. The face and tetrahedron totals agree with the disjoint union. Its Euler characteristic therefore increases by $t-1$. For an orientable closed three-dimensional face table smooth away from $Q$, its Euler characteristic is $1-\chi(\operatorname{lk}Q)/2$, as follows by removing a vertex neighbourhood and doubling the compact complement. Thus the link genus increases by exactly $t-1$. The argument repeats over disjoint batches on the same true $QH$.

## A fixed-interface filling target

For even $m$, apply the transverse operation to the pairs of an arbitrary perfect matching on the numerical circle. This costs exactly $12m$ tetrahedra in all and leaves one ideal vertex of genus $m/2$. The original numerical edges persist. They form a four-valent multigraph with its original Euler circuit, and that circuit visits each merged vertex at exactly its two matched positions.

Consequently this explicit family contains at least $(m-1)!!/\exp(O(m))$ distinct unmarked face tables. To reconstruct a matching it suffices to select the original numerical edges, one of three passage pairings per degree-four vertex, and a start and direction for the circuit. Subset markings of a linear number of edges, the passage pairings and the cyclic start together have at most $\exp(O(m))$ possibilities. The same argument applies after a bounded subdivision and truncation of $Q$, retaining the numerical multigraph away from the truncated star.

A sphere completion of these compact tables using a uniform $o(m\log m)$ tetrahedra and retaining the numerical multigraph would prove the desired superexponential lower bound. The checker recognizes the compact examples of batch sizes $(2),(3),(2,2),(3,3)$ as handlebodies of genera $1,2,2,4$. Those checks do not provide such a complementary filling. [Native verifier](verify_coidentifying_cohort_tips.py)
