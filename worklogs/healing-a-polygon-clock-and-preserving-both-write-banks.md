# Healing the polygon clock while retaining a spatial receipt

A modification of the [two-pole sweep](a-two-pole-sweep-with-factorial-programs.md) restores the complete material clock through a processed gap. A five-write sphere certificate has one simple oriented clock and five pairwise disjoint seven-edge paths from the clocked pivots to their respective target slots. Every remaining requested target stays accessible after every one of these writes. The initial four-cycle is joined to a 29-gon. Each write adds 84 tetrahedra, and the final sphere has 536. This certificate retains the original pivot numbering in a finite-colour spatial record.

## The local operations

Let $st$ be the next gap in the polygon and $H$ its next pivot after $t$. The gap tetrahedra have short cycle $P,U,Q,G$. Choose the sector $P$ for the pivot and $Q$ for the other target. The symmetric choice is allowed. The following operations are on **true edge occurrences**, even when their material ends coincide.

1. On the $PU$ edge, open the two boundary triangles $PUs$ and $PUt$ of the gap's $PUst$ tetrahedron using a two-tetrahedron pillow. This adds a second true $st$ outside the four-tetrahedron gap and splits $PU$ into a large old direction and a private gap direction. Subdivide one new pillow tetrahedron by a $1\to4$ move, and make a $2\to3$ move across the pillow $Ust$ interface. The opposite tips of that interface are the subdivision vertex and $P$. This removes the $Ust$ triangle of the parallel $st$. The original gap still has its four original cells.
2. Exchange the original $st$ for the other octahedron diagonal and perform the two-pole write. In $\operatorname{lk}(P)$ the pivot path now goes from the actual private $U$ direction through $t$ and $H$ to the actual $G$ direction. At $Q$ use its available two-edge meridian via the chosen target. The longer first path costs two additional tetrahedra. It leaves the usual material paths joining the two selected stations. The surviving parallel $st$ is disjoint from both numerical poles as an edge.
3. Subdivide this remaining $st$ at its new private midpoint $V$. For the eight-triangle correction, denote by $P_*$ the current pole having the two required $P_*U$ edges. In the displayed triangle names below write $P=P_*$. The required triangles are
   $$
   PUs_a,\ PUs_b,\ GPs,\ HPt,\ HGt,\ HGP,\ PVs,\ PVt .
   $$
   The first two triangles share the true $Us$. Their $PU$ edges are distinct, and their $Ps$ edges are distinct. The $Ps$ in $GPs$ is that of the first face, and the $Ps$ in $PVs$ is that of the second. Other repeated edge names must identify identical true edges. The outer rim consists of the two $PU$ edges. The inner rim is $G-s-V-t-G$. These incidences, on seven distinct material vertices, give an embedded annulus. The $H$ fan is its one interior vertex.
4. Apply the [annular fold](folding-two-rail-pairs-on-a-framed-annulus.md), fixing $P,U,G,V$. It makes one $PU$ edge from the two prescribed ones, identifies $s=t$, and brings together $Gs,Gt$. Thus the previous polygon edge ending at $s$ and the next one leaving $t$ can meet at the healed gap. The transition banks have separate cone apices, and **each apex has an edge to the same private $V$**. A path can therefore cross between banks at bounded cost without entering a global pole. It can use the two copies of the interior pivot $H$, which the slit may separate, to reach the copy attached to the clock.

The verifier checks the exact surface incidences, closedness and orientation. Sphere recognition checks the surgery for each displayed prefix. An arbitrary annulus satisfying the same local face incidence table still requires its ambient surgery type to be determined. In these examples the size increment is $6+40+2+36=84$: the prepared backup, the longer two-pole write, its degree-two edge subdivision, and the eight-face fold.

## What the spatial record certifies

For an unprocessed polygon edge, its four original stock tetrahedra give up to four distinct possible pairs of actual long vertex IDs following subsequent slits. The verifier follows these edge choices all the way around the polygon and requires one closed **simple** cycle, skipping the collapsed edge at every processed gap. With that chosen clock it finds paths between the prescribed pairs of slots. Their interior vertices avoid the clock, all four global poles, and all previously selected paths. The clock and paths can consequently be retained with a fixed palette: distinguish the clock, its origin and direction, and the interconnecting edges. In such a marked triangulation the two clock ends of every connected interconnecting path give its two slots. The historical stock flags are used to verify that the constructed chart admits these markings. Reading the marked paths does not require those flags.

| Successive target slot | Tetrahedra | Number of disjoint seven-edge connections | Remaining requested targets accessible |
|---:|---:|---:|---:|
| 26 | 200 | 1 | 4 |
| 27 | 284 | 2 | 3 |
| 23 | 368 | 3 | 2 |
| 25 | 452 | 4 | 1 |
| 24 | 536 | 5 | 0 |

The other active edge is the unresolved part of a count. The annulus contains $PG$ as an **interior** edge, appearing in $GPs,HGP$. Its two old sectors can pass to distinct true $PG$ directions. A target meridian needs the specific true $PU,PG$ pair of a future gap. Pooling $PU$ alone does not guarantee this. A lower bound therefore needs a supply of accessible choices across arbitrarily many writes, together with control of the marked records across those writes. For example, completely recoverable numbered partners at $r$ fixed pivot slots would suffice if they gave $(m)_r$ distinct marked outcomes in $O(m)$ tetrahedra, with $r\log m/m\to\infty$ and $r=o(m)$. The five-write certificate proves no such branching statement. [Native construction, complete clock and disjoint-path verification](verify_healed_clock_writes.py)
