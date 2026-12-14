# The six-face closure of the capped beads

In the common-reference construction, opening the guard after a local two-panel compression gives a 28-tetrahedron ball with six boundary triangles. Suppose each matched pair occupies one such ball. Give their host and donor slots arbitrary cyclic block orders and pair all spare cap faces in any order. The genus at the common lookup vertex is at least the genus of the ribbon graph specified by the two block orders. This lower bound is sharp. One choice of the spare pairings gives the suspension of the ribbon surface itself.

## The ball and its six boundary faces

A finite model comes from the width-three identity instance of the [common-reference book](bulk-permutation-on-two-exterior-edge-registers.md). Compress the first data face against the guard face adjacent to this bead, then open every face on the reference edge whose third vertex is the lookup vertex. The capped component is the ball in the [native verification](verify_six_face_capped_beads.py). Equivalently, all the following gluing conclusions begin with any PL ball carrying the six-face boundary below.

Its five boundary vertices are \(Q,H,D,X,Y\). The two source faces \(A^+,A^-\) both have vertices \(QDX\). They share their true sides \(QX,DX\) and have distinct sides \(QD^+,QD^-\), respectively. The two donor faces \(B^+,B^-\) both have vertices \(QHY\), share sides \(QY,HY\), and have distinct sides \(QH^-,QH^+\), respectively. The two cap faces \(C^+,C^-\) both have vertices \(QHD\) and share their true side \(HD\). Face \(C^+\) has sides \(QD^+,QH^+\) and \(C^-\) has sides \(QD^-,QH^-\).

Take \(p\) separate balls. For permutations \(a,b,c\) of their indices, glue \(A_i^+\) to \(A_{a(i)}^-\), \(B_i^+\) to \(B_{b(i)}^-\), and \(C_i^+\) to \(C_{c(i)}^-\). All three maps match corners by their displayed material names. Assume \(\langle a,b\rangle\) is transitive. Thus the cycles of \(a\) and \(b\) are the vertices of the connected bipartite block graph, and every ball gives one edge. The cycles also prescribe the rotations of the incident edges.

## A sharp genus formula

Write \(k(x)\) for the number of cycles of a permutation, including fixed points. The link at the single material vertex \(Q\) has Euler characteristic
\[
  \chi_Q=k(a)+k(b)+k(a^{-1}c)+k(bc)-2p.
\]
Each ball contributes one link disk, and the face pairings give three link edges per ball. The vertices of the link are the true directions \(QX,QY,QD,QH\). The first two types have \(k(a)\) and \(k(b)\) classes. The two matchings of the \(QD\) side occurrences across an \(A\) face and across a \(C\) face induce \(k(a^{-1}c)\) classes. The opposite assignment of signs on the \(B\) faces gives \(k(bc)\) for \(QH\). The orientations of the six facets on each ball pair oppositely, so the link is an orientable surface. It is connected because the balls are connected under \(a,b\).

The transposition distance is \(d(r,s)=p-k(r^{-1}s)\). Its triangle inequality through \(c\) gives
\[
  k(a^{-1}c)+k(bc)\le p+k(ab).
\]
Accordingly \(\chi_Q\le k(a)+k(b)+k(ab)-p\). The right-hand side is exactly the Euler characteristic of the closed orientable ribbon surface of the two block orders. In particular a spherical \(Q\) link requires this ribbon surface to be a sphere, for every possible third permutation. For two single-cycle block orders it requires \(c=a=b^{-1}\).

Set \(c=a\). The inequality becomes equality. In this case there is also a complete description of the 3-dimensional quotient. Merge \(A^+\) with \(C^+\) along their common \(QD^+\) side and merge \(A^-\) with \(C^-\) along \(QD^-\). These are compatible coarsenings on both sides of each pairing. The resulting boundary of each ball consists of four disks in cyclic order, separated by four paths between \(Q\) and \(H\). Two paths are the two distinct \(QH\) edges, one is \(Q-X-D-H\) and one is \(Q-Y-H\). Regard each intervening disk as the suspension of an interval, with poles \(Q,H\). Choose the parametrizations of the meridians coherently by their named vertices, and choose the parametrization on one face of each glued pair and transport it across the gluing. Their union gives a parametrization of the boundary as the suspension of a four-cycle. It extends over each ball by the PL Alexander trick, identifying that ball with the suspension of a quadrilateral disk. The pairings respect this suspension structure. The base quadrilaterals have \(p\) faces, \(2p\) edges, and \(k(a)+k(b)+k(ab)\) vertices. Their quotient is the block ribbon surface. Thus the whole quotient is its suspension. For a planar ribbon graph this closure is an actual \(S^3\). For positive genus the complement of open neighbourhoods of the two poles is exactly the ribbon surface times an interval.

The restriction to the six-face boundary matters. Another compression which passes through an old cap or which changes the material-corner matching need not induce these three permutations on separate capped balls.
